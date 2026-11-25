"""Classic histogram quantile bias, standard library only.

Fits delay distributions to the post's native histogram numbers, buckets them
at 1, 5, 10, 30 and +Inf the way a Prometheus classic histogram does, and
compares the interpolated quantile to the true one.

Two ways to get each number, since they answer different questions:
  exact   - bucket fractions come straight from the CDF, so there is no
            sampling noise and the error is the bias of interpolation alone
  sampled - a seeded window of n delays is bucketed and compared to its own
            nearest rank quantile, so the error includes window noise
"""

import math
import random
import statistics

BUCKETS = (1.0, 5.0, 10.0, 30.0)  # finite `le` edges from the post; +Inf is implied
QUANTILES = (0.50, 0.90, 0.99)
NATIVE = {0.50: 3.4, 0.90: 5.5, 0.99: 12.0}  # the post's native histogram readings, seconds

_STD = statistics.NormalDist()


# ---------- distributions ----------

class Dist:
    """A delay distribution. Subclasses give cdf and sample; quantile is by bisection
    unless a subclass has a closed form."""

    name = "dist"

    def cdf(self, x):
        raise NotImplementedError

    def sample(self, rng, n):
        raise NotImplementedError

    def quantile(self, p, lo=0.0, hi=1e4):
        if not 0.0 < p < 1.0:
            raise ValueError("p must be in (0, 1)")
        if self.cdf(lo) >= p:
            return lo
        while self.cdf(hi) < p:
            hi *= 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if self.cdf(mid) < p:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-12 * max(1.0, hi):
                break
        return 0.5 * (lo + hi)


class LogNormal(Dist):
    def __init__(self, mu, sigma, shift=0.0):
        if sigma <= 0:
            raise ValueError("sigma must be positive")
        self.mu, self.sigma, self.shift = mu, sigma, shift
        self.name = "lognormal" if shift == 0 else "shifted_lognormal"

    def cdf(self, x):
        y = x - self.shift
        if y <= 0:
            return 0.0
        return _STD.cdf((math.log(y) - self.mu) / self.sigma)

    def quantile(self, p):
        return self.shift + math.exp(self.mu + self.sigma * _STD.inv_cdf(p))

    def sample(self, rng, n):
        return [self.shift + rng.lognormvariate(self.mu, self.sigma) for _ in range(n)]

    def params(self):
        return {"mu": self.mu, "sigma": self.sigma, "shift": self.shift}


def _lower_inc_gamma_reg(a, x):
    """Regularized lower incomplete gamma P(a, x). Series below a+1, continued fraction above."""
    if x <= 0:
        return 0.0
    lg = math.lgamma(a)
    if x < a + 1.0:
        term = 1.0 / a
        total = term
        ap = a
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return total * math.exp(-x + a * math.log(x) - lg)
    # Lentz continued fraction for Q(a, x), then P = 1 - Q
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    q = math.exp(-x + a * math.log(x) - lg) * h
    return 1.0 - q


class Gamma(Dist):
    name = "gamma"

    def __init__(self, k, theta):
        if k <= 0 or theta <= 0:
            raise ValueError("k and theta must be positive")
        self.k, self.theta = k, theta

    def cdf(self, x):
        return _lower_inc_gamma_reg(self.k, x / self.theta) if x > 0 else 0.0

    def sample(self, rng, n):
        return [rng.gammavariate(self.k, self.theta) for _ in range(n)]

    def params(self):
        return {"k": self.k, "theta": self.theta}


class Uniform(Dist):
    name = "uniform"

    def __init__(self, a, b):
        if not b > a:
            raise ValueError("need b > a")
        self.a, self.b = a, b

    def cdf(self, x):
        return min(1.0, max(0.0, (x - self.a) / (self.b - self.a)))

    def sample(self, rng, n):
        return [rng.uniform(self.a, self.b) for _ in range(n)]

    def params(self):
        return {"a": self.a, "b": self.b}


class Mixture(Dist):
    def __init__(self, parts, name="mixture"):
        total = sum(w for w, _ in parts)
        if total <= 0 or any(w < 0 for w, _ in parts):
            raise ValueError("weights must be non-negative with a positive sum")
        self.parts = [(w / total, d) for w, d in parts]
        self.name = name

    def cdf(self, x):
        return sum(w * d.cdf(x) for w, d in self.parts)

    def sample(self, rng, n):
        # pick each component per draw, so the component counts vary with the seed
        weights = [w for w, _ in self.parts]
        out = []
        for _ in range(n):
            d = rng.choices(self.parts, weights=weights)[0][1]
            out.append(d.sample(rng, 1)[0])
        return out

    def params(self):
        return {"parts": [(w, d.name, d.params()) for w, d in self.parts]}


# ---------- fitting to the post's native numbers ----------

def fit_lognormal(targets=NATIVE):
    """Least squares on log quantiles: ln q = mu + sigma * z is linear, so closed form."""
    ps = sorted(targets)
    zs = [_STD.inv_cdf(p) for p in ps]
    ys = [math.log(targets[p]) for p in ps]
    zbar, ybar = sum(zs) / len(zs), sum(ys) / len(ys)
    sigma = sum((z - zbar) * (y - ybar) for z, y in zip(zs, ys)) / sum((z - zbar) ** 2 for z in zs)
    mu = ybar - sigma * zbar
    return LogNormal(mu, sigma)


def fit_gamma(targets=NATIVE):
    """Least squares on log quantiles. For a fixed shape k the best log scale is the mean
    residual, so only k needs a search: golden section on ln k."""
    ps = sorted(targets)
    ys = [math.log(targets[p]) for p in ps]

    def solve(k):
        std = Gamma(k, 1.0)
        lq = [math.log(std.quantile(p)) for p in ps]
        ln_theta = sum(y - l for y, l in zip(ys, lq)) / len(ps)
        sse = sum((y - l - ln_theta) ** 2 for y, l in zip(ys, lq))
        return sse, math.exp(ln_theta)

    a, b = math.log(0.05), math.log(200.0)
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = solve(math.exp(c))[0], solve(math.exp(d))[0]
    for _ in range(80):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = solve(math.exp(c))[0]
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = solve(math.exp(d))[0]
    k = math.exp(0.5 * (a + b))
    return Gamma(k, solve(k)[1])


def fit_shifted_lognormal(targets=NATIVE):
    """Three parameters, three quantiles, so an exact fit. The ratio
    (q99 - q50) / (q90 - q50) depends on sigma alone; solve it by bisection,
    then the scale and the shift follow."""
    q50, q90, q99 = targets[0.50], targets[0.90], targets[0.99]
    z90, z99 = _STD.inv_cdf(0.90), _STD.inv_cdf(0.99)
    want = (q99 - q50) / (q90 - q50)

    def ratio(s):
        return math.expm1(s * z99) / math.expm1(s * z90)

    lo, hi = 1e-6, 10.0
    if not ratio(lo) < want < ratio(hi):
        raise ValueError("no shifted lognormal hits these quantiles")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if ratio(mid) < want:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    scale = (q90 - q50) / math.expm1(s * z90)  # e^mu
    shift = q50 - scale
    return LogNormal(math.log(scale), s, shift)


def fit_error(dist, targets=NATIVE):
    """Fitted minus target, per quantile, in seconds."""
    return {p: dist.quantile(p) - t for p, t in targets.items()}


# ---------- bucketing and interpolation ----------

def bucket_counts(values, buckets=BUCKETS):
    """Cumulative `le` counts, one per finite edge, then +Inf. A value equal to an edge
    counts in that edge's bucket, as with Prometheus `le`."""
    cum = [0] * (len(buckets) + 1)
    for v in values:
        for i, edge in enumerate(buckets):
            if v <= edge:
                cum[i] += 1
        cum[-1] += 1
    return cum


def bucket_fractions(dist, buckets=BUCKETS):
    """The same cumulative series from the CDF, total 1, with no sampling."""
    return [dist.cdf(e) for e in buckets] + [1.0]


def histogram_quantile(q, cum, buckets=BUCKETS):
    """Follows Prometheus histogram_quantile for classic buckets: the first bucket's lower
    bound is 0 when its upper bound is positive, linear inside a bucket, and a rank that
    lands in +Inf returns the last finite upper bound."""
    if not 0.0 <= q <= 1.0:
        raise ValueError("q must be in [0, 1]")
    total = cum[-1]
    if total <= 0:
        return float("nan")
    rank = q * total
    i = 0
    while i < len(buckets) and cum[i] < rank:
        i += 1
    if i == len(buckets):
        return buckets[-1]
    upper = buckets[i]
    if i == 0:
        if upper <= 0:
            return upper
        lower, prev = 0.0, 0.0
    else:
        lower, prev = buckets[i - 1], cum[i - 1]
    in_bucket = cum[i] - prev
    if in_bucket <= 0:
        return upper
    return lower + (upper - lower) * (rank - prev) / in_bucket


def nearest_rank(sorted_values, q):
    """Nearest rank sample quantile: the ceil(q n)th smallest value."""
    n = len(sorted_values)
    idx = max(1, math.ceil(q * n)) - 1
    return sorted_values[idx]


# ---------- the two measurements ----------

def exact_errors(dist, quantiles=QUANTILES, buckets=BUCKETS):
    """Interpolated minus true quantile, both from the CDF. No randomness."""
    cum = bucket_fractions(dist, buckets)
    out = {}
    for q in quantiles:
        true = dist.quantile(q)
        est = histogram_quantile(q, cum, buckets)
        out[q] = {"true": true, "interp": est, "err": est - true}
    return out


def sampled_errors(dist, seed, n, quantiles=QUANTILES, buckets=BUCKETS):
    """One seeded window of n delays: interpolated vs that window's own nearest rank quantile."""
    rng = random.Random(seed)
    values = dist.sample(rng, n)
    cum = bucket_counts(values, buckets)
    srt = sorted(values)
    out = {}
    for q in quantiles:
        true = nearest_rank(srt, q)
        est = histogram_quantile(q, cum, buckets)
        out[q] = {"true": true, "interp": est, "err": est - true}
    return out


# ---------- shapes ----------

def fitted_shapes():
    """Shapes fitted to the post's native p50, p90 and p99."""
    return [fit_lognormal(), fit_gamma(), fit_shifted_lognormal()]


def off_fit_shapes():
    """Shapes not fitted to the post, built so interpolation can read low (hypothesis point 4).
    Each piles mass near the top of the bucket its quantile falls in."""
    return [
        # most delays near 9 to 10 s, so p90 sits in a 5 to 10 bucket whose density rises
        Mixture([(0.6, Uniform(0.2, 1.0)), (0.4, LogNormal(math.log(9.3), 0.05))], name="top_of_5_10"),
        # a tail cluster just under 30 s, so p99 sits where density rises toward the edge
        Mixture([(0.97, LogNormal(math.log(3.0), 0.5)), (0.03, LogNormal(math.log(27.0), 0.04))], name="cluster_near_30"),
    ]


# ---------- the number ----------

FIELDS = ("shape", "fitted", "path", "seed", "n", "quantile", "true", "interp", "err", "fit_err")


def rows(shapes=None, seeds=(), n=5000, quantiles=QUANTILES):
    """One row per shape, path and quantile. err is interpolated minus true, in seconds;
    fit_err is how far the shape's own quantile sits from the post's native number,
    blank for shapes not fitted to it. The exact path comes first and is the headline."""
    if shapes is None:
        shapes = [(d, True) for d in fitted_shapes()] + [(d, False) for d in off_fit_shapes()]
    out = []
    for d, fitted in shapes:
        fe = fit_error(d) if fitted else {}
        runs = [("exact", "", "", exact_errors(d, quantiles))]
        runs += [("sampled", s, n, sampled_errors(d, s, n, quantiles)) for s in seeds]
        for path, seed, size, res in runs:
            for q in quantiles:
                r = res[q]
                out.append({
                    "shape": d.name, "fitted": int(fitted), "path": path, "seed": seed, "n": size,
                    "quantile": q, "true": round(r["true"], 4), "interp": round(r["interp"], 4),
                    "err": round(r["err"], 4), "fit_err": round(fe[q], 4) + 0.0 if q in fe else "",
                })
    return out


def main(argv=None):
    import argparse
    import csv
    import sys

    ap = argparse.ArgumentParser(description="Interpolated minus true quantile for a 1/5/10/30 s classic histogram.")
    ap.add_argument("--seeds", type=int, default=0, help="sampled windows per shape, seeds 0..N-1 (default 0: exact only)")
    ap.add_argument("--n", type=int, default=5000, help="delays per sampled window")
    args = ap.parse_args(argv)
    w = csv.DictWriter(sys.stdout, fieldnames=FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows(seeds=range(args.seeds), n=args.n))


if __name__ == "__main__":
    main()
