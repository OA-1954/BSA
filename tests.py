"""Tests for model.py. Run: python tests.py

Each test checks the code against an independent calculation (numerical
integration, first-principles ionization fractions, published reference values).
"""
import json
import os
import tempfile
import unittest

import numpy as np
from scipy.integrate import quad

import model as m


class TestBSA(unittest.TestCase):
    def test_weight_loss_exact(self):
        # Du Bois BSA ~ W^0.425 at fixed height; Mosteller ~ W^0.5
        for loss in (5, 10, 20):
            f = 1 - loss / 100
            d = 100 * (1 - m.bsa_dubois(70 * f, 170) / m.bsa_dubois(70, 170))
            s = 100 * (1 - m.bsa_mosteller(70 * f, 170) / m.bsa_mosteller(70, 170))
            self.assertAlmostEqual(d, 100 * (1 - f ** 0.425), places=9)
            self.assertAlmostEqual(s, 100 * (1 - f ** 0.5), places=9)
        self.assertAlmostEqual(100 * (1 - 0.9 ** 0.425), 4.38, places=2)

    def test_reference_bsa_plausible(self):
        self.assertAlmostEqual(m.bsa_dubois(70, 170), 1.81, delta=0.02)
        self.assertAlmostEqual(m.bsa_mosteller(70, 170), 1.82, delta=0.02)


class TestIonTrapping(unittest.TestCase):
    def test_first_principles(self):
        rng = np.random.default_rng(1)
        for _ in range(200):
            pka = rng.uniform(4, 10)
            phe, phi = rng.uniform(6.3, 7.6, 2)
            # weak base: neutral fraction = 1/(1+10^(pKa-pH)); equal neutral conc. both sides
            a_i, a_e = 1 / (1 + 10 ** (pka - phi)), 1 / (1 + 10 ** (pka - phe))
            self.assertAlmostEqual(m.ratio_base(pka, phe, phi), (1 / a_i) / (1 / a_e), places=9)
            # weak acid: neutral fraction = 1/(1+10^(pH-pKa))
            b_i, b_e = 1 / (1 + 10 ** (phi - pka)), 1 / (1 + 10 ** (phe - pka))
            self.assertAlmostEqual(m.ratio_acid(pka, phe, phi), (1 / b_i) / (1 / b_e), places=9)

    def test_published_ionization_example(self):
        # Wojtkowiak 2011: pKa 8.3 -> ionized:non-ionized ~10:1 at pH 7.3, ~100:1 at 6.3
        self.assertAlmostEqual(10 ** (8.3 - 7.3), 10.0)
        self.assertAlmostEqual(10 ** (8.3 - 6.3), 100.0)

    def test_equal_ph_gives_no_trapping(self):
        for pka in (5.8, 7.6, 8.3):
            self.assertAlmostEqual(m.ratio_base(pka, 7.2, 7.2), 1.0)
            self.assertAlmostEqual(m.ratio_acid(pka, 7.2, 7.2), 1.0)

    def test_reference_factor_is_one_and_direction(self):
        for name, (kind, _, _) in m.DRUGS.items():
            self.assertAlmostEqual(float(m.f_ph(name, m.REF_PHE, m.REF_PHI)), 1.0)
            lower = m.f_ph(name, 6.6, 7.2)
            self.assertTrue(lower < 1 if kind == "b" else lower > 1, name)


class TestPerfusion(unittest.TestCase):
    def test_closed_form_matches_numerical_integration(self):
        rng = np.random.default_rng(2)
        for _ in range(100):
            rk, lh = rng.uniform(20, 300), rng.uniform(10, 100)
            num, _ = quad(lambda r: np.exp(-np.log(2) * (r - m.RV) / lh) * 2 * r / (rk ** 2 - m.RV ** 2),
                          m.RV, rk, epsabs=1e-13, epsrel=1e-12)
            self.assertAlmostEqual(float(m.mean_exposure(rk, lh)), num, places=9)

    def test_fraction_above_matches_numerical(self):
        for rk in (50, 75, 100, 150, 200):
            for theta in (0.25, 0.5):
                lh = 45
                rstar = m.RV + lh * np.log2(1 / theta)
                top = min(rstar, rk)
                num, _ = quad(lambda r: 2 * r / (rk ** 2 - m.RV ** 2), m.RV, top)
                self.assertAlmostEqual(float(m.frac_above(rk, lh, theta)), num, places=9)

    def test_limits_and_monotonicity(self):
        self.assertGreater(float(m.mean_exposure(m.RV + 1e-3, 45)), 0.9999)   # no tissue, full dose
        self.assertAlmostEqual(float(m.f_perf(m.REF_RK, m.REF_LH)), 1.0)
        rk = np.linspace(50, 200, 50)
        self.assertTrue(np.all(np.diff(m.mean_exposure(rk, 45)) < 0))          # farther -> less
        lh = np.linspace(30, 60, 50)
        self.assertTrue(np.all(np.diff(m.mean_exposure(100, lh)) > 0))         # longer reach -> more
        self.assertTrue(np.all((m.mean_exposure(rk, 45) > 0) & (m.mean_exposure(rk, 45) < 1)))

    def test_known_values(self):
        for rk, exp in {50: 0.65, 100: 0.41, 150: 0.27, 200: 0.18}.items():
            self.assertAlmostEqual(float(m.mean_exposure(rk, 45)), exp, delta=0.006)


class TestModelAgainstPublishedData(unittest.TestCase):
    def test_doxorubicin_uptake(self):
        pred = m.ratio("Doxorubicin", 7.4, 7.2) / m.ratio("Doxorubicin", 6.8, 7.05)
        obs = 168 / 65
        self.assertLess(abs(pred - obs) / obs, 0.05)

    def test_gerweck_prediction_range(self):
        R, _ = m.compute_results(n=1000)
        vals = [v for _, v in R["gerweck_ratio"]]
        self.assertTrue(all(2.2 < v < 2.5 for v in vals))

    def test_multiplier_identity(self):
        rng = np.random.default_rng(3)
        fp, fq = rng.uniform(0.1, 5, 100), rng.uniform(0.1, 1.5, 100)
        self.assertTrue(np.allclose(m.multiplier(fp, fq) * fp * fq, 1.0))


class TestSimulation(unittest.TestCase):
    def test_reproducible_and_seed_dependent(self):
        a, b, c = m.simulate(3000, 7), m.simulate(3000, 7), m.simulate(3000, 8)
        self.assertTrue(np.array_equal(a["M"]["Doxorubicin"], b["M"]["Doxorubicin"]))
        self.assertFalse(np.array_equal(a["M"]["Doxorubicin"], c["M"]["Doxorubicin"]))

    def test_inputs_within_ranges_and_consistent(self):
        s = m.simulate(20000, 5)
        i = s["inputs"]
        self.assertTrue(i["pHe"].min() >= 6.4 and i["pHe"].max() <= 7.2)
        self.assertTrue(i["pHi"].min() >= 7.0 and i["pHi"].max() <= 7.4)
        self.assertTrue(i["Krogh radius"].min() >= 50 and i["Krogh radius"].max() <= 200)
        self.assertTrue(i["half-distance"].min() >= 40 and i["half-distance"].max() <= 50)
        # recompute one draw by hand
        k = 123
        fp = m.f_ph("Doxorubicin", i["pHe"][k], i["pHi"][k])
        fq = m.f_perf(i["Krogh radius"][k], i["half-distance"][k])
        self.assertAlmostEqual(float(s["M"]["Doxorubicin"][k]), float(1 / (fp * fq)), places=10)
        self.assertTrue(np.array_equal(s["M"]["Daunorubicin"], s["M"]["Doxorubicin"]))  # same pKa

    def test_committed_results_match_regeneration(self):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
        with open(path) as fh:
            committed = json.load(fh)
        fresh, _ = m.compute_results()
        fresh = json.loads(json.dumps(fresh))      # same JSON round trip (tuples -> lists, int keys -> str)
        self.assertEqual(committed, fresh)


if __name__ == "__main__":
    unittest.main(verbosity=2)
