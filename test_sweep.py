"""Tests on sweep.py's summary and parameter sweep, since a bug there mislabels the spread."""

import unittest

import sweep


class SummariseTest(unittest.TestCase):
    def rows(self, errs, shape="s", n=10, q=0.99):
        return [{"shape": shape, "n": n, "quantile": q, "err": e} for e in errs]

    def test_spread_and_sign_count(self):
        errs = [float(e) for e in range(-2, 18)]  # -2..17, 20 values, 17 above 0
        (s,) = sweep.summarise(self.rows(errs))
        self.assertEqual(s["seeds"], 20)
        self.assertEqual((s["min_err"], s["max_err"]), (-2.0, 17.0))
        self.assertEqual(s["p05_err"], -2.0)   # ceil(0.05 * 20) = 1st smallest
        self.assertEqual(s["median_err"], 7.0)  # 10th smallest
        self.assertEqual(s["p95_err"], 16.0)    # 19th smallest
        self.assertEqual(s["frac_high"], 0.85)  # zero is not high
        self.assertAlmostEqual(s["mean_err"], 7.5)

    def test_groups_do_not_mix(self):
        data = self.rows([1.0, 2.0], n=10) + self.rows([5.0, 6.0], n=20) + self.rows([9.0, 9.0], q=0.5)
        out = {(r["n"], r["quantile"]): r for r in sweep.summarise(data)}
        self.assertEqual(len(out), 3)
        self.assertEqual(out[(20, 0.99)]["mean_err"], 5.5)
        self.assertEqual(out[(10, 0.5)]["seeds"], 2)


class SigmaSweepTest(unittest.TestCase):
    def test_median_held_and_true_p99_rises(self):
        data = sweep.sigma_sweep()
        p50 = [r for r in data if r["quantile"] == 0.50]
        p99 = [r["true"] for r in data if r["quantile"] == 0.99]
        self.assertTrue(all(abs(r["true"] - 3.4) < 1e-9 for r in p50))
        self.assertEqual(p99, sorted(p99))
        self.assertEqual(len(data), 3 * len(sweep.SIGMAS))


if __name__ == "__main__":
    unittest.main()
