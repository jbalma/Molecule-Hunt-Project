# Molecule-Hunt-Project
Internship project for exploring organic dyes for laser cooling

## Molecule Hunt v2

`mhunt_v2.py` builds the deliverables described in the Molecule Hunt slides: a
sourced data table, two plots, and a top-5 shortlist with one entry per family.
Run it from this folder:

```bash
python3 mhunt_v2.py
```

It needs Python 3.9 or newer and internet access on the first run. The table
needs no extra packages; the plots need matplotlib (included with Anaconda).
Downloads are saved with their date in `results/downloads/`, so later runs
work offline; add `--refresh` to download new data.

What it does:

1. **Collects** FPbase fluorescent proteins and dyes, with full spectra where
   FPbase has them, plus the dyes you add to `dyes_by_hand.csv`. Molecules
   without a quantum yield (QY) and both peaks are left out.
2. **Filters** the "corner": QY ≥ 0.9 and a Stokes shift under 60 meV.
3. **Scores** each molecule with the Lesson 2 cooling efficiency,
   `QY × E_glow ÷ E_pump − 1`, pumping 1 kT below the average glow.
4. **Groups families**, so near-copies (td-, ox-, point mutants) don't fill the
   top list, then prints the top 5 and what to check next.
5. **Finds 3D structures**: the Protein Data Bank (PDB) entries FPbase lists
   for each protein. If FPbase lists none for a protein in the corner, or one
   that might cool, it searches rcsb.org for structures at least 90% identical.

Outputs in `results/`: `mhunt_table.csv`, `population.png` (QY against Stokes
shift for every molecule) and `shortlist.png` (top candidates' QY against the
QY needed to cool). A copy of the latest results is kept in the repository, so
you can look at them on GitHub without running anything. The saved downloads
in `results/downloads/` (about 8 MB) are left out; the script downloads them
again when needed.

Options, with defaults: `--min-qy 0.9`, `--max-shift 60` (meV),
`--pump-kt 1`, `--temperature 300` (K), `--qy-uncertainty 0.005`, `--top 5`,
`--dyes dyes_by_hand.csv`, `--out-dir results`, and `--refresh`. To try your
own score, edit `score()` in `mhunt_v2.py`.

### Adding dyes by hand

Fill in one row per dye and measurement in `dyes_by_hand.csv`: name, type,
environment (solvent), `abs_peak_nm`, `em_peak_nm`, `qy`, `qy_uncertainty` and
source. Values such as `~530` and `95%` are accepted. Rows that are still
blank are listed as dyes to look up. If two sources disagree, add a row for each.

### Table columns

| Column | Meaning |
| --- | --- |
| `rank` | Position by score, best first |
| `name`, `type` | Molecule, and whether it is a protein or a dye |
| `family` | Best-ranked relative; proteins sharing at least half their 5-letter sequence pieces (roughly 87% identical or more) form one family, and a protein without a sequence joins the one named before its last hyphen (mBaoJin-S134P joins mBaoJin) |
| `in_corner` | Passes the filter: QY ≥ 0.9 and 0 < shift < 60 meV |
| `verdict` | `cools` or `heats` when the whole QY ± uncertainty range is above or below `qy_needed`; otherwise `uncertain` |
| `could_be_modified_to_cool` | A rough `Yes`/`No` screen: `Yes` if the QY gap to `qy_needed` is no more than 0.24 and the needed QY is below 1.0. A 0.24 increase was reported for one engineered fluorescent protein; this does not predict that a specific molecule can be improved that much. |
| `qy`, `qy_uncertainty` | Quantum yield (photons out ÷ photons absorbed) and its uncertainty (±0.005 unless the source gives one) |
| `qy_needed` | QY needed to break even at the pump wavelength: `E_pump ÷ E_glow` |
| `qy_margin` | `qy − qy_needed`; positive means it could cool if the QY is right |
| `efficiency_pct` | Ideal cooling efficiency: heat removed as a percentage of absorbed pump power; negative means heating |
| `abs_peak_nm`, `em_peak_nm` | Absorption (excitation) and emission peaks |
| `shift_meV`, `shift_kT` | Stokes shift, `1000 × (1240/abs − 1240/em)`, in meV and in kT (25.9 meV at 300 K) |
| `glow_nm`, `glow_from` | Wavelength of the average emitted photon energy, from the full spectrum or, if missing, the emission peak |
| `pump_nm` | Pump wavelength, 1 kT below the average glow |
| `pump_absorption` | Absorption at the pump as a fraction of the absorption peak (needs spectra) |
| `pump_ext_coeff` | Extinction coefficient at the pump in M⁻¹cm⁻¹: `pump_absorption × ext_coeff` |
| `self_absorption` | Average absorption, as a fraction of the peak, met by the molecule's own glow |
| `reabsorption_ratio` | `self_absorption ÷ pump_absorption`: how much more strongly the glow is re-absorbed than the pump; lower is better |
| `ext_coeff` | Extinction coefficient at the absorption peak, M⁻¹cm⁻¹ |
| `bleach_half_time_s` | FPbase photobleaching half-time in seconds; conditions differ between measurements |
| `oligomer` | Monomer, dimer, tetramer and so on |
| `environment` | Where it was measured: solvent, or protein in buffer |
| `pdb_ids` | PDB entries for the protein's 3D structure, best match first (up to 5) |
| `rcsb_link` | The rcsb.org page of the first entry in `pdb_ids` |
| `pdb_match` | How the entries were found: `listed on FPbase`; `RCSB: identical sequence`; `RCSB: 97.4% identical` (a close variant); `RCSB: 100% identical over 213 of its 485 amino acids` (a structure of one part, such as half of a tandem dimer); `RCSB: no structure at least 90% identical`; or `not searched (outside corner and heats)` |
| `pubchem_link` | PubChem search for a dye's chemical structure |
| `source`, `source_url`, `reference` | Where the numbers came from: database page, plus the primary paper or manufacturer page |
| `notes` | Warnings, such as a missing spectrum or a QY listed as 1.00 |

### Assumptions to state in your talk

- **Average glow** is the mean photon energy of the FPbase emission spectrum,
  treating its values as photon counts. EGFP gives 524.5 nm, matching slide 15.
  Without a spectrum, the emission peak is used instead, which is too blue.
- **The pump sits 1 kT below the average glow.** For an absorption tail that
  falls by a factor of e per kT, absorption × energy carried per photon peaks
  there; Lesson 2's Yb:ZBLAN example uses about 1.2 kT.
- **QY uncertainty** is ±0.005 when the source gives none, which includes every
  FPbase value. Most FPbase QYs are listed to two decimal places, so this
  matches their rounding, but it is much tighter than the ±5% the project
  slides quote for typical database values (`--qy-uncertainty 0.05` uses that
  instead). With ±0.005, a molecule needs a QY about 0.005 above `qy_needed`
  to be labeled `cools`. Enter your own measurement's uncertainty in
  `dyes_by_hand.csv`.
- For proteins, the excitation spectrum stands in for absorption. Values below
  about 1% of the peak are near the noise level.
- The efficiency is an ideal upper limit: it ignores re-absorption, background
  absorption and light escape. A positive value does not prove cooling.
- `could_be_modified_to_cool` is only a rough potential flag, not a prediction.
  It compares the molecule's QY gap to the 0.24 absolute increase reported
  when computational design and directed evolution changed mRojoA (QY 0.02)
  into mSandy1 (QY 0.26). That result is one fluorescent-protein example and
  does not establish that the same gain is achievable for another protein or
  any dye. `No` means the gap is larger than that benchmark, not that
  improvement is impossible. The reference is
  [Legault et al., *Chemical Science* (2022)](https://doi.org/10.1039/D1SC05088E).
- Families come from sequences alone; check that each grouping makes sense.
- **3D structures** listed on FPbase are used as they are. Otherwise rcsb.org
  is searched by sequence, only for proteins in the corner or that might cool
  (at most 100 per run), to keep runs fast. Percentages compare the structure
  with the whole FPbase sequence; anything below 100% is a closely related
  protein, not this exact one.

## Earlier scripts

- `mhunt_v1.py`: the 10-line starter code from slide 13.
- `protein_cooling_screen.py`: an FPbase-only protein screen ranked by QY, with
  UniProt and PDB links for the top 10. Its `--pump-nm` indicator,
  `QY × pump_nm ÷ emission_peak_nm − 1`, treats the emission peak as the
  average glow, so it is more optimistic than `mhunt_v2.py`.

Sources: [FPbase API](https://www.fpbase.org/api/),
[UniProt API](https://www.uniprot.org/help/api),
[RCSB Data API](https://data.rcsb.org/),
[RCSB Search API](https://search.rcsb.org/), and
[laser cooling overview](https://usna.edu/Users/physics/mungan/Publications/Pub-Laser-Cooling.php).
