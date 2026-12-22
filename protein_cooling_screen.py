"""Screen FPbase fluorescent proteins and look up linked UniProt/PDB records.

The ranking is a research shortlist, not a prediction of optical cooling.
Run: python3 protein_cooling_screen.py --output candidates.csv
Optional: add --pump-nm 650 to calculate an idealized peak-based indicator.
"""

import argparse
import csv
import json
import math
import sys
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


FPBASE = "https://www.fpbase.org/api/proteins/"
UNIPROT = "https://rest.uniprot.org/uniprotkb/"
RCSB = "https://data.rcsb.org/rest/v1/core/entry/"
FIELDS = [
    "rank", "name", "quantum_yield", "excitation_peak_nm", "emission_peak_nm",
    "brightness", "extinction_coefficient", "bleach", "pump_nm",
    "peak_based_ideal_indicator", "fpbase_url", "uniprot_id", "uniprot_name",
    "uniprot_organism", "uniprot_url", "pdb_ids", "rcsb_title", "pdb_url",
]


def fetch_json(url, params=None):
    if params:
        url += "?" + urlencode(params)
    request = Request(url, headers={"User-Agent": "Molecule-Hunt-Project/1.0"})
    with urlopen(request, timeout=60) as response:
        return json.load(response)


def fetch_fpbase(endpoint):
    records = fetch_json(FPBASE + endpoint, {"format": "json"})
    if not isinstance(records, list) or not records:
        raise ValueError(f"FPbase {endpoint or 'protein'} response is not a nonempty list")
    return records


def number(value):
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def make_candidates(basic_records, protein_records, pump_nm=None):
    proteins = {record["slug"]: record for record in protein_records}
    candidates = []
    for record in basic_records:
        qy = number(record.get("qy"))
        ex = number(record.get("ex_max"))
        em = number(record.get("em_max"))
        if qy is None or not 0 <= qy <= 1 or ex is None or ex <= 0 or em is None or em <= 0:
            continue
        protein = proteins.get(record["slug"], {})
        pdb_ids = protein.get("pdb") or []
        if not isinstance(pdb_ids, list):
            raise ValueError(f"Unexpected PDB identifiers for {record['name']}")
        candidate = {
            "name": record["name"],
            "quantum_yield": qy,
            "excitation_peak_nm": ex,
            "emission_peak_nm": em,
            "brightness": number(record.get("brightness")),
            "extinction_coefficient": number(record.get("ext_coeff")),
            "bleach": number(record.get("bleach")),
            "pump_nm": pump_nm,
            # Assumes internal QY equals external QY, perfect absorption and
            # emission peak equals mean photon-energy wavelength.
            "peak_based_ideal_indicator": qy * pump_nm / em - 1 if pump_nm else None,
            "fpbase_url": "https://www.fpbase.org" + record["url"],
            "uniprot_id": protein.get("uniprot") or "",
            "pdb_ids": ";".join(pdb_ids),
        }
        candidates.append(candidate)

    def sort_key(candidate):
        brightness = candidate["brightness"]
        primary = (
            candidate["peak_based_ideal_indicator"]
            if pump_nm is not None
            else candidate["quantum_yield"]
        )
        return (-primary, -candidate["quantum_yield"], -(brightness if brightness is not None else -1), candidate["name"])

    candidates.sort(key=sort_key)
    for rank, candidate in enumerate(candidates, start=1):
        candidate["rank"] = rank
    return candidates


def enrich_top(candidates, limit):
    uniprot_cache = {}
    pdb_cache = {}
    for candidate in candidates[:limit]:
        accession = candidate["uniprot_id"]
        if accession:
            candidate["uniprot_url"] = f"https://www.uniprot.org/uniprotkb/{accession}"
            if accession not in uniprot_cache:
                uniprot_cache[accession] = fetch_json(UNIPROT + accession)
            entry = uniprot_cache[accession]
            recommended = entry.get("proteinDescription", {}).get("recommendedName", {})
            candidate["uniprot_name"] = recommended.get("fullName", {}).get("value", "")
            candidate["uniprot_organism"] = entry.get("organism", {}).get("scientificName", "")
        ids = candidate["pdb_ids"].split(";")
        if ids[0]:
            pdb_id = ids[0]
            candidate["pdb_url"] = f"https://www.rcsb.org/structure/{pdb_id}"
            if pdb_id not in pdb_cache:
                pdb_cache[pdb_id] = fetch_json(RCSB + pdb_id)
            candidate["rcsb_title"] = pdb_cache[pdb_id].get("struct", {}).get("title", "")
    return len(uniprot_cache), len(pdb_cache)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="laser_cooling_candidates.csv", help="CSV output path")
    parser.add_argument("--pump-nm", type=float, help="Positive pump wavelength in nm")
    parser.add_argument("--enrich-top", type=int, default=10, help="Number of top candidates to look up in UniProt and RCSB (default: 10)")
    args = parser.parse_args()
    if args.pump_nm is not None and (not math.isfinite(args.pump_nm) or args.pump_nm <= 0):
        parser.error("--pump-nm must be a positive finite number")
    if args.enrich_top < 0:
        parser.error("--enrich-top must be nonnegative")

    basic = fetch_fpbase("basic/")
    proteins = fetch_fpbase("")
    candidates = make_candidates(basic, proteins, args.pump_nm)
    if not candidates:
        raise ValueError("No FPbase basic proteins had valid quantum yield and peak wavelengths")
    uniprot_count, pdb_count = enrich_top(candidates, args.enrich_top)

    with open(args.output, "w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(candidates)

    print(f"FPbase: {len(basic)} basic proteins; {len(candidates)} with QY and peak wavelengths.")
    print(f"Looked up {uniprot_count} linked UniProt records and {pdb_count} linked PDB structures.")
    print(f"Saved {len(candidates)} candidates to {args.output}")
    print("Ranking: " + ("idealized peak-based indicator" if args.pump_nm else "quantum yield") + "; NOT proven cooling.")
    for candidate in candidates[:10]:
        print(f"{candidate['rank']:>2}. {candidate['name']}: QY={candidate['quantum_yield']:.3f}, "
              f"excitation={candidate['excitation_peak_nm']:g} nm, emission={candidate['emission_peak_nm']:g} nm"
              + (f", indicator={candidate['peak_based_ideal_indicator']:.4f}" if args.pump_nm else ""))
    print("Check external QY, full emission spectrum, pump-wavelength absorption, reabsorption, "
          "background losses, and photostability experimentally.")


if __name__ == "__main__":
    try:
        main()
    except (URLError, ValueError, OSError) as exc:
        print(f"Screen failed: {exc}", file=sys.stderr)
        sys.exit(1)
