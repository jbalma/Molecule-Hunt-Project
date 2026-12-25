"""Molecule Hunt v2: rank glowing molecules as laser-cooling candidates.

Follows the Molecule Hunt project slides (Project_Molecule_Hunt.pptx):
  data    FPbase fluorescent proteins and dyes, plus dyes you enter by hand in
          dyes_by_hand.csv; every row keeps the source of its numbers.
          PDB structures come from FPbase, or from an RCSB sequence search
          for proteins in the corner or that might cool, if FPbase lists none
  tests   1 quantum yield, 2 Stokes shift and pump absorption,
          3 re-absorption, 4 photostability (where measured)
  score   Lesson 2 cooling efficiency = QY x (E_glow / E_pump) - 1, using the
          true average glow from FPbase spectra when they exist
  output  a table, two plots and a top-5 list with one entry per family

Run from this folder:  python3 mhunt_v2.py      (options: --help)
README.md explains every column and assumption.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import math
import statistics
import sys
from bisect import bisect_left
from collections import Counter
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote
from urllib.request import Request, urlopen

HC = 1239.84193  # photon energy (eV) = HC / wavelength (nm)
K_B = 8.617333e-5  # Boltzmann constant (eV per kelvin)
FPBASE = "https://www.fpbase.org"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query?json="
RCSB_PAGE = "https://www.rcsb.org/structure/"
MAX_RCSB_SEARCHES = 100  # keeps a run with a very wide corner from taking many minutes
# Largest absolute QY increase reported in the cited engineered-FP example.
MAX_DEMONSTRATED_QY_GAIN = 0.24
HERE = Path(__file__).resolve().parent
OLIGOMERS = {"m": "monomer", "d": "dimer", "td": "tandem dimer", "wd": "weak dimer", "t": "tetramer"}
FAMOUS = ("EGFP", "mCherry", "mTurquoise2", "mNeonGreen", "avGFP")
DYE_QUERY = (
    "{ dyes { name exMax emMax extCoeff qy"
    " dye { url primaryReference { doi } } spectra { id subtype solvent } } }"
)
# Table columns and the decimals kept for each (None = text).
COLUMNS = {
    "rank": None, "name": None, "type": None, "family": None, "in_corner": None,
    "verdict": None, "could_be_modified_to_cool": None,
    "qy": 3, "qy_uncertainty": 6, "qy_needed": 4, "qy_margin": 4,
    "efficiency_pct": 2, "abs_peak_nm": 1, "em_peak_nm": 1, "shift_meV": 1,
    "shift_kT": 2, "glow_nm": 1, "glow_from": None, "pump_nm": 1,
    "pump_absorption": 4, "pump_ext_coeff": 0, "self_absorption": 4,
    "reabsorption_ratio": 2, "ext_coeff": 0, "bleach_half_time_s": 1,
    "oligomer": None, "environment": None, "pdb_ids": None, "rcsb_link": None,
    "pdb_match": None, "pubchem_link": None, "source": None, "source_url": None,
    "reference": None, "notes": None,
}


def number(value):
    """A finite float, or None for missing or invalid values."""
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def valid_measurement(qy, ex, em):
    return qy is not None and 0 < qy <= 1 and ex is not None and ex > 0 and em is not None and em > 0


class Spectrum:
    """A spectrum scaled to 1 at its main band.

    The main band is the highest point within 20 nm of the listed peak, so a
    stronger UV band does not distort the red-edge values that matter here.
    """

    def __init__(self, points, peak_nm):
        pairs = sorted(
            (x, max(y, 0.0))
            for x, y in ((number(p[0]), number(p[1])) for p in points or [])
            if x is not None and x > 0 and y is not None
        )
        band = [y for x, y in pairs if abs(x - peak_nm) <= 20]
        if len(pairs) < 2 or not band or max(band) <= 0:
            raise ValueError("spectrum has no data near the listed peak")
        self.x = [x for x, _ in pairs]
        self.y = [y / max(band) for _, y in pairs]

    def at(self, nm):
        """Relative value at nm (linear interpolation); None outside the data."""
        if nm < self.x[0] or nm > self.x[-1]:
            return None
        i = bisect_left(self.x, nm)
        if self.x[i] == nm:
            return self.y[i]
        x0, x1, y0, y1 = self.x[i - 1], self.x[i], self.y[i - 1], self.y[i]
        return y0 + (y1 - y0) * (nm - x0) / (x1 - x0)

    def weights(self):
        """Each point's share of the area under the curve."""
        x, last = self.x, len(self.x) - 1
        return [y * (x[min(i + 1, last)] - x[max(i - 1, 0)]) / 2 for i, y in enumerate(self.y)]

    def mean_photon_energy(self):
        """Average photon energy (eV), treating values as photon counts like the slides."""
        weights = self.weights()
        total = sum(weights)
        return sum(HC / x * w for x, w in zip(self.x, weights)) / total if total > 0 else None


def to_spectrum(points, peak_nm):
    try:
        return Spectrum(points, peak_nm) if points else None
    except ValueError:
        return None


def self_absorption(absorption, emission):
    """Average absorption (relative to the peak) that the molecule's own glow meets."""
    weights = emission.weights()
    met = sum((absorption.at(x) or 0.0) * w for x, w in zip(emission.x, weights))
    return met / sum(weights)


def could_be_modified_to_cool(row):
    """A rough yes/no based on the largest QY gain reported for one engineered FP."""
    needed, qy = row["qy_needed"], row["qy"]
    required_gain = max(0.0, needed - qy)
    possible = needed < 1 and required_gain <= MAX_DEMONSTRATED_QY_GAIN + 1e-12
    return "Yes" if possible else "No"


class Downloader:
    """Fetches JSON once and keeps a dated copy, so reruns are fast and reproducible."""

    def __init__(self, folder, refresh):
        self.folder = folder
        self.refresh = refresh
        self.dates = set()

    def get(self, url, graphql=None):
        body = None if graphql is None else json.dumps({"query": graphql}).encode()
        path = self.folder / (hashlib.sha1(url.encode() + (body or b"")).hexdigest()[:16] + ".json")
        if self.refresh or not path.exists():
            headers = {"User-Agent": "Molecule-Hunt-Project/2.0", "Content-Type": "application/json"}
            try:
                with urlopen(Request(url, data=body, headers=headers), timeout=120) as response:
                    raw = response.read()
                result = json.loads(raw) if raw.strip() else None  # RCSB sends no body when nothing matches
            except HTTPError as error:
                detail = error.read()[:300].decode(errors="replace")
                raise ValueError(f"{url} answered HTTP {error.code}: {detail}") from None
            if isinstance(result, dict) and result.get("errors"):
                raise ValueError("FPbase query failed: " + str(result["errors"][0].get("message")))
            self.folder.mkdir(parents=True, exist_ok=True)
            partial = path.with_suffix(".part")  # a cut-off download never looks finished
            partial.write_text(json.dumps(result), encoding="utf-8")
            partial.replace(path)
        else:
            result = json.loads(path.read_text(encoding="utf-8"))
        self.dates.add(datetime.date.fromtimestamp(path.stat().st_mtime).isoformat())
        return result


def new_row(name, kind, origin, ex, em, qy, **extra):
    row = {
        "name": name, "type": kind, "origin": origin, "abs_peak_nm": ex, "em_peak_nm": em,
        "qy": qy, "qy_uncertainty": None, "ext_coeff": None, "bleach_half_time_s": None,
        "oligomer": "", "environment": "not stated", "pdb_ids": "", "rcsb_link": "",
        "pdb_match": "", "pubchem_link": "", "source": "", "source_url": "", "reference": "",
        "sequence": "", "absorption": None, "emission": None, "notes": [],
    }
    row.update(extra)
    return row


def pubchem(name):
    return "https://pubchem.ncbi.nlm.nih.gov/#query=" + quote(name)


def structure_columns(ids, match):
    """The pdb_ids, rcsb_link and pdb_match columns; the link goes to the first id."""
    ids = [pdb_id.upper() for pdb_id in ids]
    return {"pdb_ids": "; ".join(ids), "rcsb_link": RCSB_PAGE + ids[0] if ids else "", "pdb_match": match}


def rcsb_search_url(sequence):
    """RCSB search for structures at least 90% identical to a protein sequence."""
    query = {
        "query": {"type": "terminal", "service": "sequence", "parameters": {
            "evalue_cutoff": 1e-10, "identity_cutoff": 0.9, "sequence_type": "protein", "value": sequence}},
        "request_options": {"scoring_strategy": "sequence", "results_verbosity": "verbose",
                            "paginate": {"start": 0, "rows": 25}},
        "return_type": "polymer_entity",  # unlike "entry", this says how well each one matches
    }
    return RCSB_SEARCH + quote(json.dumps(query, separators=(",", ":")))


def percent(fraction):
    return f"{100 * fraction:.1f}".removesuffix(".0") + "%"


def closest_structures(found, length, most=5):
    """The best-matching PDB ids from an RCSB sequence search, and how well they match."""
    hits = []
    for result in (found or {}).get("result_set", []):
        for service in result.get("services", []):
            for node in service.get("nodes", []):
                for match in node.get("match_context", []):
                    identity = match.get("sequence_identity", 0)
                    aligned, other = match.get("alignment_length", 0), match.get("subject_length", 0)
                    # Keep structures that contain most of this protein, or that this protein contains
                    # most of (such as one half of a tandem dimer; tags can make up the rest).
                    if identity >= 0.9 and (aligned >= 0.9 * length or aligned >= 0.8 * other):
                        same = round(identity * min(1.0, aligned / length), 3)
                        entry = result["identifier"].split("_")[0]
                        # Ties go to the structure with the fewest extra amino acids, such as tags.
                        hits.append((-same, other - aligned, entry, identity, aligned))
    if not hits:
        return [], "RCSB: no structure at least 90% identical"
    hits.sort()
    best, _, _, identity, aligned = hits[0]
    ids = list(dict.fromkeys(hit[2] for hit in hits if hit[0] == best))[:most]
    if identity >= 0.9995 and aligned >= length:
        return ids, "RCSB: identical sequence"
    if aligned >= 0.9 * length:
        return ids, f"RCSB: {percent(-best)} identical"
    return ids, f"RCSB: {percent(identity)} identical over {aligned} of its {length} amino acids"


def find_structures(rows, fetch):
    """Search RCSB for proteins in the corner or that might cool, if FPbase lists no structure.

    Returns why rcsb.org could not be searched, or None if it could."""
    problem, searches = None, 0
    for row in rows:
        if row["origin"] != "FPbase protein" or row["pdb_ids"]:
            continue
        if not row["in_corner"] and row["verdict"] == "heats":
            reason = "outside corner and heats"
        elif not row["sequence"]:
            reason = "no sequence"
        elif problem:
            reason = "rcsb.org failed"
        elif searches >= MAX_RCSB_SEARCHES:
            reason = f"over the {MAX_RCSB_SEARCHES}-search limit"
        else:
            searches += 1
            try:
                found = fetch(rcsb_search_url(row["sequence"]))
            except (OSError, ValueError) as error:  # network or server trouble: keep FPbase's list
                problem, reason = str(error), "rcsb.org failed"
            else:
                row.update(structure_columns(*closest_structures(found, len(row["sequence"]))))
                continue
        row["pdb_match"] = f"not searched ({reason})"
    return problem


def protein_spectra(entries, ex_max, em_max):
    """Excitation and emission spectra of the default state (or the best match)."""
    states = {}
    for entry in entries:
        state, _, kind = entry.get("state", "").rpartition("_")
        states.setdefault(state, {})[kind] = entry
    if not states:
        return None, None

    def distance(state):
        peak = number((state.get("em") or {}).get("max"))
        return abs(peak - em_max) if peak else math.inf

    chosen = states.get("default") or min(states.values(), key=distance)
    return (
        to_spectrum((chosen.get("ex") or {}).get("data"), ex_max),
        to_spectrum((chosen.get("em") or {}).get("data"), em_max),
    )


def load_proteins(fetch):
    """FPbase basic (non-switching) proteins with a QY and both peaks."""
    basic = fetch(FPBASE + "/api/proteins/basic/?format=json")
    details = {p["slug"]: p for p in fetch(FPBASE + "/api/proteins/?format=json&fields=slug,seq,doi,pdb")}
    spectra, offset = {}, 0
    while True:  # FPbase sends spectra in pages of at most 200 proteins
        page = fetch(f"{FPBASE}/api/proteins/spectra/?format=json&limit=200&offset={offset}")
        spectra.update((p["slug"], p["spectra"]) for p in page)
        if len(page) < 200:
            break
        offset += 200

    rows = []
    for record in basic:
        qy, ex, em = (number(record.get(key)) for key in ("qy", "ex_max", "em_max"))
        if not valid_measurement(qy, ex, em):
            continue
        detail = details.get(record["slug"], {})
        pdb = detail.get("pdb") or []
        absorption, emission = protein_spectra(spectra.get(record["slug"], []), ex, em)
        rows.append(new_row(
            record["name"], "protein", "FPbase protein", ex, em, qy,
            environment="protein in buffer",
            ext_coeff=number(record.get("ext_coeff")),
            bleach_half_time_s=number(record.get("bleach")),
            oligomer=OLIGOMERS.get(record.get("agg"), record.get("agg") or ""),
            source="FPbase",
            source_url=FPBASE + record["url"],
            reference=f"https://doi.org/{detail['doi']}" if detail.get("doi") else "",
            **structure_columns(pdb, "listed on FPbase" if pdb else ""),
            sequence=detail.get("seq") or "",
            absorption=absorption,
            emission=emission,
        ))
    return rows


def load_dyes(fetch):
    """FPbase dyes with a QY and both peaks, with absorption and emission spectra."""
    usable = []
    for state in fetch(FPBASE + "/graphql/", DYE_QUERY)["data"]["dyes"]:
        qy, ex, em = (number(state.get(key)) for key in ("qy", "exMax", "emMax"))
        if valid_measurement(qy, ex, em):
            usable.append((state, qy, ex, em))

    ids = [str(s["id"]) for state, *_ in usable for s in state["spectra"] if str(s["id"]).isdigit()]
    points = {}
    for start in range(0, len(ids), 40):
        batch = ids[start:start + 40]
        query = "{ " + " ".join(f"s{i}: spectrum(id: {i}) {{ data }}" for i in batch) + " }"
        found = fetch(FPBASE + "/graphql/", query)["data"]
        points.update((i, (found.get("s" + i) or {}).get("data")) for i in batch)

    rows = []
    for state, qy, ex, em in usable:
        spectra = {s["subtype"]: s for s in state["spectra"]}
        absorbing = spectra.get("AB") or spectra.get("EX")  # true absorption when available
        dye = state.get("dye") or {}
        doi = (dye.get("primaryReference") or {}).get("doi")
        ids = [str(s["id"]) for s in state["spectra"]]
        rows.append(new_row(
            state["name"], "dye", "FPbase dye", ex, em, qy,
            environment=", ".join(sorted({s["solvent"] for s in state["spectra"] if s["solvent"]})) or "not stated",
            ext_coeff=number(state.get("extCoeff")),
            source="FPbase",
            source_url=f"{FPBASE}/spectra/?s={','.join(ids)}" if ids else FPBASE + "/graphql/",
            reference=f"https://doi.org/{doi}" if doi else dye.get("url") or "",
            pubchem_link=pubchem(state["name"]),
            absorption=to_spectrum(points.get(str(absorbing["id"])) if absorbing else None, ex),
            emission=to_spectrum(points.get(str(spectra["EM"]["id"])) if "EM" in spectra else None, em),
        ))
    return rows


def read_number(text, where):
    """Read numbers like '530', '~530' or '95%' (= 0.95); blank gives None."""
    text = (text or "").strip().lstrip("~≈").strip()
    if not text:
        return None
    try:
        value = float(text.rstrip("%"))
    except ValueError:
        raise ValueError(f"{where}: cannot read {text!r} as a number") from None
    return value / 100 if text.endswith("%") else value


def load_hand_entered(path):
    """Rows from the hand-entered dye table, plus names still missing numbers."""
    rows, missing = [], []
    if not path.exists():
        return rows, missing
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for line, record in enumerate(csv.DictReader(handle), start=2):
            name = (record.get("name") or "").strip()
            if not name:
                continue
            where = f"{path.name} line {line}"
            ex, em, qy, error = (
                read_number(record.get(key), where)
                for key in ("abs_peak_nm", "em_peak_nm", "qy", "qy_uncertainty")
            )
            if ex is None or em is None or qy is None:
                missing.append(name)
                continue
            if not valid_measurement(qy, ex, em) or (error is not None and not 0 <= error < 1):
                raise ValueError(f"{where}: QY must be in 0-1, peaks positive and uncertainty in 0-1")
            source = (record.get("source") or "").strip()
            rows.append(new_row(
                name, (record.get("type") or "dye").strip(), "hand-entered", ex, em, qy,
                qy_uncertainty=error,
                environment=(record.get("environment") or "").strip() or "not stated",
                source=source or "MISSING",
                pubchem_link=pubchem(name),
                notes=[] if source else ["no source given: every number needs one"],
            ))
    return rows, missing


def add_metrics(row, settings, kT):
    """Fill in the four tests and the Lesson 2 score for one molecule."""
    notes = row["notes"]
    qy, ex, em = row["qy"], row["abs_peak_nm"], row["em_peak_nm"]
    row["shift_meV"] = 1000 * (HC / ex - HC / em)
    row["shift_kT"] = row["shift_meV"] / (1000 * kT)
    row["in_corner"] = qy >= settings.min_qy and 0 < row["shift_meV"] < settings.max_shift

    absorption, emission = row["absorption"], row["emission"]
    glow = emission.mean_photon_energy() if emission else None
    row["glow_from"] = "emission peak" if glow is None else "spectrum"
    if glow is None:
        glow = HC / em
        notes.append("no emission spectrum: average glow set to the peak, which is too blue")
    pump = glow - settings.pump_kt * kT
    row["glow_nm"], row["pump_nm"] = HC / glow, HC / pump
    row["qy_needed"] = pump / glow
    row["could_be_modified_to_cool"] = could_be_modified_to_cool(row)
    row["efficiency_pct"] = 100 * (qy * glow / pump - 1)
    if row["qy_uncertainty"] is None:
        row["qy_uncertainty"] = settings.qy_uncertainty
    row["qy_margin"] = qy - row["qy_needed"]
    if row["qy_margin"] > row["qy_uncertainty"]:
        row["verdict"] = "cools"
    elif row["qy_margin"] < -row["qy_uncertainty"]:
        row["verdict"] = "heats"
    else:
        row["verdict"] = "uncertain"

    relative = absorption.at(row["pump_nm"]) if absorption else None
    row["pump_absorption"] = relative
    row["pump_ext_coeff"] = relative * row["ext_coeff"] if relative is not None and row["ext_coeff"] else None
    row["self_absorption"] = self_absorption(absorption, emission) if absorption and emission else None
    row["reabsorption_ratio"] = (
        row["self_absorption"] / relative if row["self_absorption"] is not None and relative else None
    )
    if absorption and relative is None:
        notes.append("pump is outside the measured absorption spectrum")
    elif relative is not None and relative < 0.01:
        notes.append("pump absorption under 1% of the peak, near the noise level")
    if qy >= 0.995:
        notes.append("QY listed as 1.00, the highest possible: confirm it in the original paper")
    if row["shift_meV"] <= 0:
        notes.append("emission peak is not redder than the absorption peak: check the data")
    row["notes"] = "; ".join(notes)


def score(row):
    """The ranking score: Lesson 2 cooling efficiency. Edit this to try your own."""
    return row["efficiency_pct"]


def assign_families(rows, size=5, share=0.5):
    """Label near-copies (td-, ox-, point mutants) with their best-ranked relative.

    Proteins are relatives when they share at least half of their 5-letter
    sequence pieces (roughly 87% identical or more). A protein without a
    sequence joins the protein named before its last hyphen, so mBaoJin-S134P
    joins mBaoJin. Dyes are their own family. Expects rows sorted best first.
    """
    leaders = []
    for row in rows:
        sequence = row["sequence"]
        pieces = {sequence[i:i + size] for i in range(len(sequence) - size + 1)}
        row["family"] = row["name"]
        if not pieces:
            continue
        for name, others in leaders:
            if len(pieces & others) >= share * min(len(pieces), len(others)):
                row["family"] = name
                break
        else:
            leaders.append((row["name"], pieces))

    families = {row["name"].lower(): row["family"] for row in rows if row["sequence"]}
    for row in rows:
        if row["type"] == "protein" and not row["sequence"]:
            parent = row["name"].lower()
            while "-" in parent and parent not in families:
                parent = parent.rsplit("-", 1)[0]
            row["family"] = families.get(parent, row["family"])

    best = {}
    for row in rows:
        best.setdefault(row["family"], row["name"])
    for row in rows:
        row["family"] = best[row["family"]]


def shortlist(rows, top):
    """The best corner molecule of each family, in rank order."""
    chosen, families = [], set()
    for row in rows:
        if row["in_corner"] and row["family"] not in families:
            families.add(row["family"])
            chosen.append(row)
    return chosen[:top]


def plus_minus(value):
    """Format an uncertainty without rounding it away: 0.05, 0.005, 0.0005."""
    if value <= 0:
        return "0"
    decimals = max(2, 1 - math.floor(math.log10(value)))
    return f"{value:.{decimals}f}".rstrip("0").rstrip(".")


def tidy(value, digits):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if digits is not None and isinstance(value, float):
        return round(value, digits) if digits else int(round(value))
    return value


def write_table(rows, path):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(COLUMNS), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: tidy(row.get(key), digits) for key, digits in COLUMNS.items()})


def make_plots(rows, top, settings, kT, folder):
    """Save the two project plots; returns their paths (empty without matplotlib)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Rectangle
    except ImportError:
        return []
    kT_meV = 1000 * kT
    needed = statistics.median(r["qy_needed"] for r in rows)
    shown = [r for r in rows if r["shift_meV"] > 0]
    fig, ax = plt.subplots(figsize=(9, 6))
    styles = {"FPbase protein": ("o", "#2a9d8f"), "FPbase dye": ("^", "#8e44ad"), "hand-entered": ("s", "#e76f51")}
    for origin, (marker, color) in styles.items():
        group = [r for r in shown if r["origin"] == origin]
        if group:
            ax.scatter([r["shift_meV"] for r in group], [r["qy"] for r in group], marker=marker,
                       s=18, color=color, alpha=0.6, label=f"{origin} ({len(group)})")
    ax.set_xscale("log")
    left = min(r["shift_meV"] for r in shown) / 1.5
    ax.set_xlim(left, max(r["shift_meV"] for r in shown) * 1.5)
    ax.set_ylim(0, 1.06)
    ax.add_patch(Rectangle((left, settings.min_qy), settings.max_shift - left, 1.06 - settings.min_qy,
                           color="#2a9d8f", alpha=0.15,
                           label=f"corner: QY ≥ {settings.min_qy:.2f}, shift < {settings.max_shift:g} meV"))
    ax.axhline(needed, color="#c0392b", ls="--", lw=1, label=f"QY needed to cool (about {needed:.3f})")
    for r in shown:
        if r["name"] in FAMOUS and r["origin"] == "FPbase protein":
            ax.annotate(r["name"], (r["shift_meV"], r["qy"]), xytext=(4, 4), textcoords="offset points", fontsize=8)
    # Top candidates sit close together, so they get rank numbers and a key instead of names.
    for rank, r in enumerate(top, start=1):
        ax.scatter([r["shift_meV"]], [r["qy"]], s=70, facecolors="none", edgecolors="black", linewidths=1)
        ax.annotate(str(rank), (r["shift_meV"], r["qy"]), xytext=(-9, 3), textcoords="offset points",
                    fontsize=8, weight="bold")
    if top:
        ax.text(0.99, 0.02, "Top candidates\n" + "\n".join(f"{i}  {r['name']}" for i, r in enumerate(top, 1)),
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
                bbox={"boxstyle": "round", "facecolor": "white", "edgecolor": "0.7"})
    ax.set_xlabel("Stokes shift (meV, log scale)")
    ax.set_ylabel("Quantum yield")
    top_axis = ax.secondary_xaxis("top", functions=(lambda m: m / kT_meV, lambda k: k * kT_meV))
    top_axis.set_xlabel(f"Stokes shift (kT at {settings.temperature:g} K)")
    fig.suptitle(f"Molecule Hunt: {len(shown)} molecules with a measured QY", fontsize=12)
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    paths = [folder / "population.png"]
    fig.savefig(paths[0], dpi=150)
    plt.close(fig)

    if top:
        fig, ax = plt.subplots(figsize=(max(6, 1.7 * len(top)), 4.8))
        xs = list(range(len(top)))
        lower = [r["qy_uncertainty"] for r in top]
        upper = [min(r["qy_uncertainty"], 1 - r["qy"]) for r in top]  # a QY cannot exceed 1
        ax.errorbar(xs, [r["qy"] for r in top], yerr=[lower, upper], fmt="o", color="#2a9d8f", capsize=6)
        for x, r in zip(xs, top):
            ax.hlines(r["qy_needed"], x - 0.3, x + 0.3, color="#c0392b", lw=2)
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{r['name']}\n{r['type']}, {r['shift_meV']:.0f} meV" for r in top], fontsize=8)
        ax.set_xlim(-0.6, len(top) - 0.4)
        ax.set_ylim(min(r["qy"] - r["qy_uncertainty"] for r in top) - 0.01, 1.005)
        ax.set_ylabel("Quantum yield")
        ax.set_title("Top candidates: reported QY (green, ± uncertainty) vs QY needed to cool (red)", fontsize=10)
        fig.tight_layout()
        paths.append(folder / "shortlist.png")
        fig.savefig(paths[1], dpi=150)
        plt.close(fig)
    return paths


def shown_path(path):
    try:
        return str(path.resolve().relative_to(HERE))
    except ValueError:
        return str(path)


def print_report(rows, top, settings, kT, dates, missing, table, plots, rcsb_problem=None):
    origins = Counter(r["origin"] for r in rows)
    corner = [r for r in rows if r["in_corner"]]
    families = Counter(r["family"] for r in corner)
    needed = statistics.median(r["qy_needed"] for r in (corner or rows))
    kT_meV = 1000 * kT
    print(f"Molecule Hunt v2 - FPbase data downloaded {' to '.join(sorted({min(dates), max(dates)}))}"
          " (--refresh downloads it again)")
    print(f"Molecules with a QY and both peaks: {origins['FPbase protein']} proteins, "
          f"{origins['FPbase dye']} FPbase dyes, {origins['hand-entered']} hand-entered")
    print(f"Corner (QY >= {settings.min_qy:.2f} and 0 < shift < {settings.max_shift:g} meV = "
          f"{settings.max_shift / kT_meV:.1f} kT): {len(corner)} molecules in {len(families)} families")
    print(f"To cool, a molecule needs a QY of about {needed:.3f} when pumped {settings.pump_kt:g} kT "
          f"({settings.pump_kt * kT_meV:.1f} meV) below its average glow.")
    print(f"QYs without a stated uncertainty, including all FPbase values, are taken as "
          f"±{plus_minus(settings.qy_uncertainty)} (change with --qy-uncertainty).\n")

    if top:
        print(f"Top {len(top)} families in the corner, ranked by ideal cooling efficiency:")
        line = "{:>2}  {:<14} {:<8} {:<15} {:<7} {:<15} {:>10}  {:<10} {:<15} {}"
        print(line.format("#", "Name", "Type", "QY", "Needed", "Shift", "Efficiency", "Verdict",
                          "Pump absorbs", "Relatives"))
        for i, r in enumerate(top, start=1):
            if r["pump_absorption"] is not None:
                pump = f"{100 * r['pump_absorption']:.1f}% of peak"
            else:
                pump = "outside data" if r["absorption"] else "no spectrum"
            print(line.format(
                i, r["name"][:14], r["type"][:8], f"{r['qy']:.3f} ± {plus_minus(r['qy_uncertainty'])}",
                f"{r['qy_needed']:.3f}", f"{r['shift_meV']:.0f} meV {r['shift_kT']:.1f} kT",
                f"{r['efficiency_pct']:+.2f}%", r["verdict"], pump, families[r["family"]] - 1,
            ))
        leaders = shortlist(rows, len(families))[len(top):]
        if leaders:
            others = []
            for r in leaders:
                relatives = [x["name"] for x in corner if x["family"] == r["family"] and x is not r]
                others.append(r["name"] + (f" (+{len(relatives)}: {', '.join(relatives[:2])}"
                                           f"{', ...' if len(relatives) > 2 else ''})" if relatives else ""))
            print(f"Also in the corner: {'; '.join(others)}. Use --top {len(families)} to rank them all.")
    else:
        print("No molecule passes the corner filter; try --min-qy 0.8 or --max-shift 100.")

    checks = []
    perfect = [r["name"] for r in top if r["qy"] >= 0.995]
    if perfect:
        checks.append(f"QY listed as 1.00 for {', '.join(perfect)}: find out how it was measured.")
    unmeasured = [r["name"] for r in top if r["glow_from"] != "spectrum"]
    if unmeasured:
        checks.append(f"No FPbase spectra for {', '.join(unmeasured)}: average glow is taken at the "
                      "peak and pump absorption is unknown.")
    if missing:
        checks.append(f"Still to look up in {settings.dyes.name}: {', '.join(missing)}.")
    if rcsb_problem:
        checks.append(f"Could not search rcsb.org for 3D structures ({rcsb_problem}); "
                      "run again later to fill in pdb_ids.")
    checks.append("Spot-check each top candidate against its original paper (reference column).")
    print("\nCheck next:")
    for check in checks:
        print(f" - {check}")

    print("\nSaved:")
    print(f"  {shown_path(table)}  ({len(rows)} molecules; column guide in README.md)")
    for path in plots:
        print(f"  {shown_path(path)}")
    if not plots:
        print(f"  (no plots: this Python has no matplotlib. Install it with: {sys.executable} -m pip install matplotlib)")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Rank fluorescent proteins and dyes as laser-cooling candidates (Molecule Hunt)."
    )
    parser.add_argument("--min-qy", type=float, default=0.9, help="corner: lowest quantum yield (default 0.9)")
    parser.add_argument("--max-shift", type=float, default=60,
                        help="corner: largest Stokes shift in meV (default 60, about 2 kT)")
    parser.add_argument("--pump-kt", type=float, default=1.0,
                        help="pump this many kT below the average glow (default 1)")
    parser.add_argument("--temperature", type=float, default=300, help="sample temperature in K (default 300)")
    parser.add_argument("--qy-uncertainty", type=float, default=0.005,
                        help="QY uncertainty when the source gives none, including all FPbase values (default 0.005)")
    parser.add_argument("--top", type=int, default=5, help="families in the shortlist (default 5)")
    parser.add_argument("--dyes", type=Path, default=HERE / "dyes_by_hand.csv", help="hand-entered dye table")
    parser.add_argument("--out-dir", type=Path, default=HERE / "results",
                        help="folder for the table, plots and saved downloads (default results/)")
    parser.add_argument("--refresh", action="store_true", help="download fresh data instead of reusing saved data")
    args = parser.parse_args(argv)
    checks = {
        "--min-qy must be between 0 and 1": 0 < args.min_qy <= 1,
        "--max-shift must be positive": args.max_shift > 0,
        "--pump-kt must be between 0 and 10": 0 < args.pump_kt <= 10,
        "--temperature must be between 0 and 1000 K": 0 < args.temperature <= 1000,
        "--qy-uncertainty must be between 0 and 1": 0 <= args.qy_uncertainty < 1,
        "--top must be at least 1": args.top >= 1,
    }
    for message, ok in checks.items():
        if not ok:  # NaN fails every comparison, so it is rejected too
            parser.error(message)
    return args


def main(argv=None):
    settings = parse_args(argv)
    kT = K_B * settings.temperature
    downloader = Downloader(settings.out_dir / "downloads", settings.refresh)
    rows = load_proteins(downloader.get) + load_dyes(downloader.get)
    hand_rows, missing = load_hand_entered(settings.dyes)
    rows += hand_rows
    if not rows:
        raise ValueError("no molecules with a QY and both peaks were found")
    for row in rows:
        add_metrics(row, settings, kT)
    rows.sort(key=lambda r: (-score(r), r["shift_meV"], r["name"]))
    assign_families(rows)
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
    top = shortlist(rows, settings.top)
    # A separate downloader keeps RCSB dates out of the "FPbase data downloaded" line.
    rcsb_problem = find_structures(rows, Downloader(settings.out_dir / "downloads", settings.refresh).get)

    settings.out_dir.mkdir(parents=True, exist_ok=True)
    table = settings.out_dir / "mhunt_table.csv"
    write_table(rows, table)
    plots = make_plots(rows, top, settings, kT, settings.out_dir)
    print_report(rows, top, settings, kT, downloader.dates, missing, table, plots, rcsb_problem)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:  # network, file and data errors
        print(f"Molecule Hunt failed: {exc}", file=sys.stderr)
        sys.exit(1)
