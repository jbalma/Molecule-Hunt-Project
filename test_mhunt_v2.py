import tempfile
import unittest
from pathlib import Path

import mhunt_v2 as mh

SETTINGS = mh.parse_args([])
KT = mh.K_B * SETTINGS.temperature


def molecule(name, qy, ex, em, sequence="", uncertainty=None, emission=None):
    return mh.new_row(name, "protein", "test", ex, em, qy, sequence=sequence,
                      qy_uncertainty=uncertainty, emission=emission)


class CoolingMathTests(unittest.TestCase):
    def test_slide_examples(self):
        # Slide 7: AausFP1 (504 -> 510 nm) shifts 29 meV = 1.1 kT.
        # Slide 15: EGFP needs a QY of about 0.99 and heats by about 39%.
        aaus, egfp = molecule("AausFP1", 0.97, 504, 510), molecule("EGFP", 0.60, 488, 507)
        for row in (aaus, egfp):
            mh.add_metrics(row, SETTINGS, KT)
        self.assertAlmostEqual(aaus["shift_meV"], 28.9, delta=0.1)
        self.assertAlmostEqual(aaus["shift_kT"], 1.1, delta=0.05)
        self.assertAlmostEqual(egfp["qy_needed"], 0.99, delta=0.002)
        self.assertEqual(egfp["could_be_modified_to_cool"], "No")
        self.assertAlmostEqual(egfp["efficiency_pct"], -39.4, delta=0.3)

    def test_average_glow_averages_photon_energies(self):
        # Equal photon counts at 500 and 550 nm average to 2.367 eV = 523.8 nm, not 525 nm.
        emission = mh.Spectrum([(500, 1.0), (550, 1.0)], peak_nm=500)
        row = molecule("two lines", 1.0, 490, 500, emission=emission)
        mh.add_metrics(row, SETTINGS, KT)
        self.assertEqual(row["glow_from"], "spectrum")
        self.assertAlmostEqual(row["glow_nm"], 523.8, delta=0.1)

    def test_red_edge_is_relative_to_the_main_band(self):
        absorption = mh.Spectrum([(300, 2.0), (500, 1.0), (540, 0.2)], peak_nm=500)
        self.assertAlmostEqual(absorption.at(520), 0.6)
        self.assertIsNone(absorption.at(600))

    def test_verdict_accounts_for_qy_uncertainty(self):
        # These peaks need a QY of 0.9894; a QY without its own uncertainty gets ±0.005.
        cases = [("heats", 0.97, None), ("uncertain", 0.99, None), ("cools", 1.0, None),
                 ("uncertain", 1.0, 0.05)]
        for expected, qy, uncertainty in cases:
            row = molecule("m", qy, 504, 510, uncertainty=uncertainty)
            mh.add_metrics(row, SETTINGS, KT)
            self.assertEqual(row["verdict"], expected)

    def test_modification_potential_uses_demonstrated_qy_gain_as_a_rough_limit(self):
        self.assertEqual(mh.could_be_modified_to_cool({"qy": 0.75, "qy_needed": 0.99}), "Yes")
        self.assertEqual(mh.could_be_modified_to_cool({"qy": 0.74, "qy_needed": 0.99}), "No")
        self.assertEqual(mh.could_be_modified_to_cool({"qy": 0.99, "qy_needed": 1.0}), "No")

    def test_uncertainty_is_shown_without_rounding(self):
        self.assertEqual([mh.plus_minus(u) for u in (0.05, 0.005, 0.0005)], ["0.05", "0.005", "0.0005"])


class RankingTests(unittest.TestCase):
    def test_near_copies_join_the_best_ranked_family_member(self):
        base = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFSRYPDHMKQ"
        mutant = base[:30] + "W" + base[31:]
        tandem = base + "GSGGSG" + base
        other = "MVSKGEEDNMAIIKEFMRFKVHMEGSVNGHEFEIEGEGEGRPYEGTQTAKLKVTKGGPLPFAWDILSPQFMYGSKAYVK"
        rows = [molecule("mutant-S1P", 1.0, 500, 510),  # no sequence: matched by name
                molecule("mutant", 0.95, 500, 510, mutant), molecule("other", 0.9, 500, 510, other),
                molecule("tandem", 0.9, 500, 510, tandem), molecule("unsequenced", 0.9, 500, 510)]
        mh.assign_families(rows)
        self.assertEqual([r["family"] for r in rows],
                         ["mutant-S1P", "mutant-S1P", "other", "mutant-S1P", "unsequenced"])

    def test_shortlist_keeps_best_corner_member_per_family(self):
        rows = [{"name": "a1", "family": "a", "in_corner": True},
                {"name": "x", "family": "x", "in_corner": False},
                {"name": "a2", "family": "a", "in_corner": True},
                {"name": "b", "family": "b", "in_corner": True}]
        self.assertEqual([r["name"] for r in mh.shortlist(rows, 5)], ["a1", "b"])


def rcsb_hit(entry, identity, aligned, subject):
    return {"identifier": entry + "_1", "services": [{"nodes": [{"match_context": [
        {"sequence_identity": identity, "alignment_length": aligned, "subject_length": subject}]}]}]}


def fpbase_protein(name, in_corner, pdb=(), verdict="heats"):
    row = mh.new_row(name, "protein", "FPbase protein", 500, 510, 0.95, sequence="MSKGEELFTG",
                     **mh.structure_columns(list(pdb), "listed on FPbase" if pdb else ""))
    row["in_corner"], row["verdict"] = in_corner, verdict
    return row


class StructureTests(unittest.TestCase):
    def test_rcsb_matches_are_labeled_by_how_similar_they_are(self):
        cases = [
            # Identical structures are listed best-fitting first; the 95% one is left out.
            ([rcsb_hit("7YAO", 1.0, 232, 260), rcsb_hit("6S67", 1.0, 232, 232), rcsb_hit("1ABC", 0.95, 232, 232)],
             232, (["6S67", "7YAO"], "RCSB: identical sequence")),
            ([rcsb_hit("7LG4", 0.978, 237, 242)], 238, (["7LG4"], "RCSB: 97.4% identical")),
            ([rcsb_hit("8BXT", 1.0, 213, 217)], 485,  # one half of a tandem dimer
             (["8BXT"], "RCSB: 100% identical over 213 of its 485 amino acids")),
            ([rcsb_hit("9FEM", 0.927, 240, 242), rcsb_hit("5LTQ", 0.982, 234, 269)], 473,  # 5LTQ has a tag
             (["5LTQ"], "RCSB: 98.2% identical over 234 of its 473 amino acids")),
            ([rcsb_hit("9ZZZ", 1.0, 100, 600)], 232, ([], "RCSB: no structure at least 90% identical")),
        ]
        for hits, length, expected in cases:
            self.assertEqual(mh.closest_structures({"result_set": hits}, length), expected)
        self.assertEqual(mh.closest_structures(None, 230)[0], [])  # RCSB's empty "no matches" answer

    def test_searches_only_candidates_fpbase_lists_no_structure_for(self):
        rows = [fpbase_protein("listed", True, pdb=["4eul"]), fpbase_protein("searched", True),
                fpbase_protein("outside", False), fpbase_protein("outside but cools", False, verdict="cools"),
                mh.new_row("dye", "dye", "FPbase dye", 500, 510, 0.95)]
        urls = []

        def fetch(url):
            urls.append(url)
            return {"result_set": [rcsb_hit("6S67", 1.0, 10, 10)]}

        self.assertIsNone(mh.find_structures(rows, fetch))
        self.assertEqual(len(urls), 2)
        self.assertEqual([(r["pdb_ids"], r["rcsb_link"], r["pdb_match"]) for r in rows], [
            ("4EUL", "https://www.rcsb.org/structure/4EUL", "listed on FPbase"),
            ("6S67", "https://www.rcsb.org/structure/6S67", "RCSB: identical sequence"),
            ("", "", "not searched (outside corner and heats)"),
            ("6S67", "https://www.rcsb.org/structure/6S67", "RCSB: identical sequence"),
            ("", "", ""),
        ])

    def test_stops_searching_when_rcsb_cannot_be_reached(self):
        rows = [fpbase_protein("a", True), fpbase_protein("b", True)]
        urls = []

        def fetch(url):
            urls.append(url)
            raise OSError("no internet")

        self.assertEqual(mh.find_structures(rows, fetch), "no internet")
        self.assertEqual(len(urls), 1)
        self.assertEqual([r["pdb_match"] for r in rows], ["not searched (rcsb.org failed)"] * 2)


class HandEnteredTests(unittest.TestCase):
    def read(self, lines):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "dyes.csv"
            header = "name,type,environment,abs_peak_nm,em_peak_nm,qy,qy_uncertainty,source\n"
            path.write_text(header + lines, encoding="utf-8")
            return mh.load_hand_entered(path)

    def test_reads_rows_and_lists_dyes_still_to_look_up(self):
        rows, missing = self.read("Dye A,dye,ethanol,~530,552,95%,0.02,Paper 2020\nDye B,dye,,,,,,\n")
        self.assertEqual(missing, ["Dye B"])
        self.assertEqual((rows[0]["abs_peak_nm"], rows[0]["qy"], rows[0]["qy_uncertainty"]), (530, 0.95, 0.02))

    def test_rejects_impossible_quantum_yield(self):
        with self.assertRaises(ValueError):
            self.read("Dye C,dye,water,500,520,1.5,,Paper\n")


if __name__ == "__main__":
    unittest.main()
