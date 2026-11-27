"""Tests on friday.py, since Friday's attacks are only as good as the code that runs them."""

import math
import random
import statistics
import unittest

import friday
import hq


class Piecewise(hq.Dist):
    """Uniform pieces between CDF knots, so any F(10) and F(30) can be built around the
    native quantiles. Used to check the bound by brute force."""

    name = "piecewise"

    def __init__(self, knots):
        self.knots = knots  # [(x, F(x))], increasing in both, from (0, 0) to F = 1

    def cdf(self, x):
        if x <= self.knots[0][0]:
            return 0.0
        for (x0, f0), (x1, f1) in zip(self.knots, self.knots[1:]):
            if x <= x1:
                return f0 + (f1 - f0) * (x - x0) / (x1 - x0)
        return 1.0


class BoundsTest(unittest.TestCase):
    def test_reading_matches_interpolator(self):
        cum = [0.1, 0.6, 0.93, 1.0, 1.0]
        self.assertAlmostEqual(friday.p99_reading(0.93, 1.0), hq.histogram_quantile(0.99, cum))

    def test_bounds(self):
        lo, hi_bounded, hi = friday.p99_bounds()
        self.assertAlmostEqual(lo, 10.0)
        self.assertAlmostEqual(hi_bounded, 28.0)
        self.assertAlmostEqual(hi, 30.0, places=6)

    def test_f10_needed_inverts_reading(self):
        for r in (15.0, 20.0, 27.0):
            self.assertAlmostEqual(friday.p99_reading(friday.f10_needed(r), 1.0), r)

    def test_bound_holds_for_random_shapes_with_native_quantiles(self):
        rng = random.Random(7)
        seen_lo, seen_hi = 99.0, 0.0
        for _ in range(2000):
            f5 = rng.uniform(0.5, 0.9)
            f10 = rng.uniform(0.9, 0.99)
            f30 = rng.uniform(0.99, 1.0)
            knots = [(0.0, 0.0), (3.4, 0.5), (5.0, f5), (5.5, 0.9), (10.0, f10), (12.0, 0.99), (30.0, f30), (60.0, 1.0)]
            if not (f5 > 0.5 and f5 < 0.9):
                continue
            d = Piecewise(knots)
            for q, t in hq.NATIVE.items():
                self.assertAlmostEqual(d.quantile(q), t, places=6)
            r = hq.histogram_quantile(0.99, hq.bucket_fractions(d))
            seen_lo, seen_hi = min(seen_lo, r), max(seen_hi, r)
            self.assertGreaterEqual(r, 10.0 - 1e-9)
            self.assertLessEqual(r, 30.0 + 1e-9)
        # the random shapes reach well into both ends, so the bound is not loose by much
        self.assertLess(seen_lo, 10.5)
        self.assertGreater(seen_hi, 27.0)


class BumpTest(unittest.TestCase):
    def test_body_holds_native_p50_p90(self):
        for m in (0.0, 0.02, 0.05, 0.09):
            for top in (12.0, 14.0, 30.0):
                d = friday.fit_body(m, (10.0, top))
                self.assertAlmostEqual(d.quantile(0.5), 3.4, places=6)
                self.assertAlmostEqual(d.quantile(0.9), 5.5, places=6)

    def test_every_row_has_all_three_native_numbers(self):
        rows = friday.bump_rows()
        self.assertGreater(len(rows), 0)
        for r in rows:
            self.assertAlmostEqual(r["true"], hq.NATIVE[r["quantile"]], places=3)

    def test_no_mass_works_when_pile_ends_at_12(self):
        # with nothing of the body above 12 s, F(12) cannot fall to 0.99
        self.assertIsNone(friday.mass_for_native_p99(12.0))

    def test_reading_falls_as_the_pile_spreads(self):
        p99 = [r["interp"] for r in friday.bump_rows() if r["quantile"] == 0.99]
        self.assertEqual(p99, sorted(p99, reverse=True))


class NativeTest(unittest.TestCase):
    def test_edges_are_powers_of_two_per_schema(self):
        e = friday.native_edges(3, 1.0, 2.0)
        self.assertAlmostEqual(e[0], 1.0)
        self.assertAlmostEqual(e[-1], 2.0)
        self.assertEqual(len(e), 9)
        for a, b in zip(e, e[1:]):
            self.assertAlmostEqual(b / a, 2 ** 0.125)

    def test_linear_exact_on_uniform(self):
        d = hq.Uniform(1.0, 8.0)  # both ends on schema 3 edges, so every bucket is evenly filled
        edges = friday.native_edges(3)
        for q in (0.1, 0.5, 0.99):
            self.assertAlmostEqual(friday.native_quantile(q, d, edges, "linear"), d.quantile(q), places=9)

    def test_exponential_exact_on_log_uniform(self):
        class LogUniform(hq.Dist):
            def cdf(self, x):
                return min(1.0, max(0.0, math.log(x) / math.log(16.0))) if x > 0 else 0.0
        d = LogUniform()
        edges = friday.native_edges(3)
        for q in (0.1, 0.5, 0.99):
            self.assertAlmostEqual(friday.native_quantile(q, d, edges, "exponential"), 16.0 ** q, places=9)

    def test_finer_schema_is_closer(self):
        rows = friday.native_rows()
        for shape in ("lognormal", "gamma", "shifted_lognormal"):
            for mode in ("linear", "exponential"):
                e3 = [abs(r["err"]) for r in rows if r["shape"] == shape and r["schema"] == 3 and r["mode"] == mode]
                e0 = [abs(r["err"]) for r in rows if r["shape"] == shape and r["schema"] == 0 and r["mode"] == mode]
                self.assertLess(max(e3), max(e0))


class TiebreakTest(unittest.TestCase):
    def test_type7_matches_statistics(self):
        rng = random.Random(3)
        v = sorted(rng.random() for _ in range(101))
        for q in (0.5, 0.9, 0.99):
            want = statistics.quantiles(v, n=100, method="inclusive")[round(q * 100) - 1]
            self.assertAlmostEqual(friday.linear_sample_quantile(v, q), want)

    def test_rows_are_the_low_windows(self):
        rows = friday.tiebreak_rows(seeds=range(200))
        self.assertEqual(len(rows), 3)  # Thursday's count of n = 500 p99 windows at or below true
        for r in rows:
            self.assertLessEqual(r["err_nearest_rank"], 0)


if __name__ == "__main__":
    unittest.main()
