import csv
import unittest
from pathlib import Path

import numpy as np

from src import FourCompSlurryModel as model


class GIWExamples(unittest.TestCase):
    def test_published_curves(self):
        with Path(__file__).with_name("giw.csv").open() as file:
            cases = list(csv.DictReader(file))
        self.assertEqual([int(row["page"]) for row in cases], list(range(30, 38)))
        for row in cases:
            with self.subTest(page=row["page"]):
                weights = np.array([float(row[k]) for k in "fphs"])
                fractions = dict(zip(("Xf", "Xp", "Xh", "Xs"), weights / weights.sum()))
                result = model.pressure_gradient(
                    [4.5, 6, 7.5], D=0.489, e=2e-6, Ss=2.65, mu_l=0.001307,
                    Cv=float(row["Cv"]), **fractions,
                    d50_h=float(row["d50_h_mm"]) / 1000 if row["d50_h_mm"] else None,
                )
                expected = [float(row[k]) for k in ("im_4.5", "im_6", "im_7.5")]
                # Approximate readings of the black curves, not tabulated data.
                np.testing.assert_allclose(result["i_m"], expected, atol=0.003, rtol=0)
                for k in "phs":
                    if not fractions["X" + k]:
                        np.testing.assert_array_equal(result["delta_i_" + k], 0)
                if row["page"] == "30":
                    components = [result[k][0] for k in ("i_f", "delta_i_h", "delta_i_s")]
                    np.testing.assert_allclose(components, [0.024, 0.008, 0.026],
                                               atol=0.0015, rtol=0)
