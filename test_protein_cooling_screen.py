import math
import unittest

from protein_cooling_screen import make_candidates


def protein(name, qy, excitation, emission, brightness=None):
    return {
        "name": name, "slug": name, "url": f"/protein/{name}/", "qy": qy,
        "ex_max": excitation, "em_max": emission, "brightness": brightness,
    }


class CandidateScreenTests(unittest.TestCase):
    def test_invalid_or_missing_measurements_are_excluded(self):
        records = [
            protein("valid", 0.9, 500, 550),
            protein("missing", None, 500, 550),
            protein("invalid_yield", 1.1, 500, 550),
            protein("invalid_wavelength", 0.9, 0, 550),
            protein("nonfinite", math.nan, 500, 550),
        ]
        self.assertEqual([x["name"] for x in make_candidates(records, [])], ["valid"])

    def test_default_orders_by_yield_then_brightness(self):
        records = [
            protein("less_yield", 0.8, 400, 450, 100),
            protein("dimmer", 0.9, 500, 550, 10),
            protein("brighter", 0.9, 500, 550, 20),
        ]
        result = make_candidates(records, [])
        self.assertEqual([x["name"] for x in result], ["brighter", "dimmer", "less_yield"])
        self.assertIsNone(result[0]["peak_based_ideal_indicator"])

    def test_pump_uses_peak_indicator_to_sort(self):
        records = [protein("A", 0.9, 500, 550), protein("B", 0.8, 400, 450)]
        result = make_candidates(records, [], 600)
        self.assertEqual([x["name"] for x in result], ["B", "A"])
        self.assertAlmostEqual(result[0]["peak_based_ideal_indicator"], 0.8 * 600 / 450 - 1)


if __name__ == "__main__":
    unittest.main()
