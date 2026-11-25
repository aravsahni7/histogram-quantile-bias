"""Tests on the harness itself, since a bug here would be the result. Run: python3 -m unittest -v"""

import math
import random
import unittest

import hq


class Interpolator(unittest.TestCase):
    # cumulative counts at le 1, 5, 10, 30, +Inf
    CUM = [10, 50, 80, 95, 100]

    def test_hand_worked_middle_bucket(self):
        # rank 60 sits in 5..10, which holds ranks 50..80, so 5 + 5 * 10/30
        self.assertAlmostEqual(hq.histogram_quantile(0.60, self.CUM), 5 + 5 * 10 / 30)

    def test_first_bucket_lower_bound_is_zero(self):
        # rank 5 of 10 in 0..1
        self.assertAlmostEqual(hq.histogram_quantile(0.05, self.CUM), 0.5)

    def test_rank_on_an_edge_returns_that_edge(self):
        self.assertAlmostEqual(hq.histogram_quantile(0.50, self.CUM), 5.0)
        self.assertAlmostEqual(hq.histogram_quantile(0.95, self.CUM), 30.0)

    def test_rank_in_inf_returns_last_finite_edge(self):
        self.assertEqual(hq.histogram_quantile(0.99, self.CUM), 30.0)
        self.assertEqual(hq.histogram_quantile(0.999, [0, 0, 0, 0, 10]), 30.0)

    def test_empty_bucket_skipped(self):
        # nothing in 1..5, so rank 15 lands in 5..10 with 10 in it: 5 + 5 * 5/10
        self.assertAlmostEqual(hq.histogram_quantile(0.15, [10, 10, 20, 20, 100]), 7.5)

    def test_rank_on_edge_before_empty_bucket(self):
        # Prometheus takes the first bucket whose count reaches the rank, so rank 10 reads 1.0,
        # not the lower edge of the next non-empty bucket
        self.assertAlmostEqual(hq.histogram_quantile(0.10, [10, 10, 20, 20, 100]), 1.0)

    def test_no_data_is_nan(self):
        self.assertTrue(math.isnan(hq.histogram_quantile(0.5, [0, 0, 0, 0, 0])))

    def test_rejects_bad_q(self):
        with self.assertRaises(ValueError):
            hq.histogram_quantile(1.5, self.CUM)

    def test_uniform_inside_one_bucket_is_exact(self):
        # interpolation assumes even spread, so a distribution that is even spread must read true
        for a, b in [(1.0, 5.0), (5.0, 10.0), (10.0, 30.0), (0.0, 1.0)]:
            d = hq.Uniform(a, b)
            for q, r in hq.exact_errors(d).items():
                self.assertAlmostEqual(r["err"], 0.0, places=9, msg=(a, b, q))

    def test_uniform_across_buckets_is_exact(self):
        # even spread over 0..30 is even inside every bucket too
        for q, r in hq.exact_errors(hq.Uniform(0.0, 30.0)).items():
            self.assertAlmostEqual(r["err"], 0.0, places=9)


class Bucketing(unittest.TestCase):
    def test_edge_value_counts_in_its_own_bucket(self):
        self.assertEqual(hq.bucket_counts([1.0, 5.0, 10.0, 30.0, 31.0]), [1, 2, 3, 4, 5])

    def test_cumulative_and_monotone(self):
        rng = random.Random(1)
        vals = [rng.uniform(0, 40) for _ in range(1000)]
        cum = hq.bucket_counts(vals)
        self.assertEqual(cum[-1], 1000)
        self.assertEqual(cum, sorted(cum))
        self.assertEqual(cum[2], sum(v <= 10 for v in vals))

    def test_fractions_match_counts_for_large_sample(self):
        d = hq.fit_lognormal()
        vals = d.sample(random.Random(7), 200000)
        cum = hq.bucket_counts(vals)
        for frac, c in zip(hq.bucket_fractions(d), cum):
            self.assertAlmostEqual(frac, c / len(vals), delta=0.005)


class NearestRank(unittest.TestCase):
    def test_hand_cases(self):
        v = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
        self.assertEqual(hq.nearest_rank(v, 0.5), 5)
        self.assertEqual(hq.nearest_rank(v, 0.9), 9)
        self.assertEqual(hq.nearest_rank(v, 0.91), 10)
        self.assertEqual(hq.nearest_rank(v, 0.0), 1)


class Distributions(unittest.TestCase):
    def test_quantile_inverts_cdf(self):
        for d in hq.fitted_shapes() + hq.off_fit_shapes():
            for p in (0.01, 0.5, 0.9, 0.99, 0.999):
                self.assertAlmostEqual(d.cdf(d.quantile(p)), p, places=7, msg=(d.name, p))

    def test_gamma_k1_is_exponential(self):
        g = hq.Gamma(1.0, 2.0)
        for x in (0.1, 1.0, 3.0, 10.0, 40.0):
            self.assertAlmostEqual(g.cdf(x), 1 - math.exp(-x / 2.0), places=12)

    def test_gamma_k2_closed_form(self):
        # P(2, x) = 1 - e^-x (1 + x), covers both the series and the continued fraction branch
        g = hq.Gamma(2.0, 1.0)
        for x in (0.5, 2.9, 3.1, 8.0, 25.0):
            self.assertAlmostEqual(g.cdf(x), 1 - math.exp(-x) * (1 + x), places=12)

    def test_samples_match_cdf(self):
        # sampler and cdf must describe the same distribution
        for d in hq.fitted_shapes() + hq.off_fit_shapes():
            vals = sorted(d.sample(random.Random(3), 50000))
            for p in (0.5, 0.9):
                self.assertAlmostEqual(d.cdf(hq.nearest_rank(vals, p)), p, delta=0.01, msg=(d.name, p))

    def test_sampler_not_recycling(self):
        for d in hq.fitted_shapes() + hq.off_fit_shapes():
            vals = d.sample(random.Random(11), 20000)
            self.assertEqual(len(set(vals)), len(vals), d.name)

    def test_seeded_and_seed_sensitive(self):
        d = hq.fit_gamma()
        a = hq.sampled_errors(d, 5, 2000)
        self.assertEqual(a, hq.sampled_errors(d, 5, 2000))
        self.assertNotEqual(a, hq.sampled_errors(d, 6, 2000))

    def test_mixture_component_counts_vary(self):
        d = hq.off_fit_shapes()[1]  # 3% cluster near 27 s
        counts = {sum(v > 20 for v in d.sample(random.Random(s), 2000)) for s in range(5)}
        self.assertGreater(len(counts), 1)


class Fits(unittest.TestCase):
    def test_shifted_lognormal_hits_native_exactly(self):
        for p, e in hq.fit_error(hq.fit_shifted_lognormal()).items():
            self.assertAlmostEqual(e, 0.0, places=6, msg=p)

    def test_lognormal_is_least_squares(self):
        # nudging either parameter must not lower the log quantile sum of squares
        def sse(d):
            return sum((math.log(d.quantile(p)) - math.log(t)) ** 2 for p, t in hq.NATIVE.items())
        d = hq.fit_lognormal()
        base = sse(d)
        for dm, ds in [(1e-3, 0), (-1e-3, 0), (0, 1e-3), (0, -1e-3)]:
            self.assertGreaterEqual(sse(hq.LogNormal(d.mu + dm, d.sigma + ds)), base)

    def test_gamma_is_least_squares(self):
        def sse(d):
            return sum((math.log(d.quantile(p)) - math.log(t)) ** 2 for p, t in hq.NATIVE.items())
        d = hq.fit_gamma()
        base = sse(d)
        for f in (0.99, 1.01):
            self.assertGreaterEqual(sse(hq.Gamma(d.k * f, d.theta)), base)
            self.assertGreaterEqual(sse(hq.Gamma(d.k, d.theta * f)), base)

    def test_fit_errors_stay_under_1_5_s(self):
        # the README reports up to about 0.9 s and 1.4 s; a jump means the fit changed
        for d in (hq.fit_lognormal(), hq.fit_gamma()):
            for e in hq.fit_error(d).values():
                self.assertLess(abs(e), 1.5, d.name)


class Rows(unittest.TestCase):
    def test_exact_rows_shape(self):
        r = hq.rows()
        self.assertEqual(len(r), 5 * 3)
        self.assertTrue(all(x["path"] == "exact" for x in r))
        self.assertEqual({x["fitted"] for x in r if x["shape"] in ("top_of_5_10", "cluster_near_30")}, {0})

    def test_err_is_interp_minus_true(self):
        for x in hq.rows(seeds=range(2), n=500):
            self.assertAlmostEqual(x["err"], x["interp"] - x["true"], places=3)

    def test_sampled_rows_counted(self):
        self.assertEqual(len(hq.rows(seeds=range(3), n=500)), 5 * 3 * 4)


if __name__ == "__main__":
    unittest.main()
