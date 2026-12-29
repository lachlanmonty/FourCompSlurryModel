import unittest
from unittest.mock import patch

import numpy as np

from src import FourCompSlurryModel as model


BASE = dict(D=0.489, e=2e-6, Ss=2.65, Cv=0.2, d50_h=0.00068,
            Xf=0.25, Xp=0.25, Xh=0.25, Xs=0.25)


class ModelTests(unittest.TestCase):
    def test_original_notebook_at_20_degrees(self):
        r = model.pressure_gradient(4.5, **BASE)
        self.assertAlmostEqual(r["i_m"], 0.0602315703335, places=9)
        self.assertAlmostEqual(r["Vsm_h"], 3.94283363, places=7)
        self.assertAlmostEqual(r["Vsm_s"], 3.36359871, places=7)

        # Reproduce the old notebook with its rounded 7.33 mm diameter.
        sf = model.Sf(1, .25, .2, 2.65)
        viscosity = model.mu_f(.001, model.Cvf(.2, .25))
        vs = model.Vsm(.00733, .489, 2.65, sf, viscosity, 2e-6)
        self.assertAlmostEqual(vs, 3.36416649, places=7)
        b = model.B_prime(.25, .25, .25, model.V100_s(.489, 2.65, sf), 4.5, vs)
        sfph = model.Sfph(1, .25, .25, .25, .2, 2.65)
        old_s = model.i_s(b, sfph, 2.65, .05, vs, 4.5)
        self.assertAlmostEqual(r["i_m"] - r["delta_i_s"] + old_s, 0.06023162057525, places=9)

    def test_mixing_limit(self):
        for fn, args, low in [(model.B_prime, (.25, .25, .25), .375),
                              (model.C_prime, (.25, .25), .625)]:
            with self.subTest(fn=fn.__name__), np.errstate(all="raise"):
                self.assertEqual(fn(*args, 10, 11, 4), 1)
                values = fn(*args, 10, np.array([4, 10, 11]), 4)
                np.testing.assert_allclose(values, [low, 1, 1])
                with self.assertRaises(ValueError):
                    fn(*args, 4, 3, 4)

    def test_velocity_sweep(self):
        velocities = [4.5, 6, 20]
        r = model.pressure_gradient(velocities, **BASE)
        self.assertTrue(np.isfinite(r["i_m"]).all())
        np.testing.assert_allclose(r["i_m"], sum(r[k] for k in
                                   ("i_f", "delta_i_p", "delta_i_h", "delta_i_s")))
        for i, v in enumerate(velocities):
            self.assertAlmostEqual(r["i_m"][i], model.pressure_gradient(v, **BASE)["i_m"])

    def test_invalid_inputs(self):
        for change in [dict(Vm=v) for v in (0, -1, np.nan, np.inf, [], [1, 0])] + [
            dict(D=0), dict(e=-1), dict(Cv=1), dict(Cv=-.2), dict(Ss=1),
            dict(Xf=.3), dict(Xh=-.25, Xs=.75), dict(mu_l=0), dict(mu_s=0),
            dict(d50_h=None), dict(d50_h=.0001), dict(d50_h=.02),
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                model.pressure_gradient(**(dict(BASE, Vm=5) | change))

    def test_applicability(self):
        with self.assertWarnsRegex(RuntimeWarning, "deposition"):
            model.pressure_gradient([2, 5], **BASE)
        with self.assertWarnsRegex(RuntimeWarning, "Reynolds"):
            model.swamee_jain(0, .1, 1, .001, .1)
        with self.assertWarnsRegex(RuntimeWarning, "V100_s"):
            model.pressure_gradient(6, **dict(BASE, D=.07))

    def test_deposition_array_and_failure(self):
        args = (.489, 2.65, 1, .001, 2e-6)
        sizes = np.array([.00068, .007335])
        np.testing.assert_allclose(model.Vsm(sizes, *args),
                                   [model.Vsm(d, *args) for d in sizes])
        with patch.object(model, "swamee_jain", side_effect=[.01, .02] * 25):
            with self.assertRaises(RuntimeError):
                model.Vsm(sizes, *args)

    def test_no_solids(self):
        r = model.pressure_gradient(5, **dict(BASE, Cv=0, d50_h=None))
        self.assertEqual(r["i_m"], r["i_f"])
        self.assertIsNone(r["Vsm_h"])
        self.assertIsNone(r["Vsm_s"])
