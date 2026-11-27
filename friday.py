"""Friday's attacks on the week's result. Stdlib only, no randomness except the
re-read of Thursday's windows, which uses the same seeds.

  results/friday_bounds.csv    what the post's three native numbers alone allow the
                               1/5/10/30 histogram to read, over every distribution
                               that has them, not only smooth ones
  results/friday_bump.csv      lognormal body plus a pile of delays spread evenly over
                               (10, top], with the body and the pile's mass solved so the
                               mix has all three native numbers exactly, swept over top
  results/friday_native.csv    error of the reference itself: the fitted shapes read
                               through native histogram buckets (schema 3, factor 2^(1/8))
  results/friday_tiebreak.csv  Thursday's n = 500 p99 windows that read at or below true,
                               with "true" taken as nearest rank and as linear interpolation

Run from this directory: python3 friday.py
"""

import csv
import math
import os
import random

import hq

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
BUMP = (10.0, 12.0)  # default pile: just above the 10 s edge, up to the native p99
BUMP_TOPS = (12.25, 12.5, 13.0, 14.0, 15.0, 17.5, 20.0, 25.0, 30.0)  # pile spread over (10, top]


# ---------- 1. what three quantiles allow ----------

def p99_reading(f10, f30, q=0.99):
    """Interpolated p99 when the rank lands in the 10 to 30 bucket, from the two CDF
    values that bucket depends on. Same arithmetic as hq.histogram_quantile."""
    return 10.0 + 20.0 * (q - f10) / (f30 - f10)


def p99_bounds(native=hq.NATIVE):
    """Range of the interpolated p99 over every distribution with the native quantiles.
    True p90 = 5.5 < 10 and true p99 = 12 give F(10) in [0.90, 0.99] and F(30) >= 0.99.
    Returns (lowest, highest with F(30) = 1, highest at all)."""
    lo_f10, hi_f10 = 0.90, 0.99
    assert native[0.90] < 10.0 < native[0.99] < 30.0
    lowest = p99_reading(hi_f10, 1.0)              # all of the top 10% at or under 10 s but 1%
    highest_bounded = p99_reading(lo_f10, 1.0)     # nothing above 30 s
    highest = p99_reading(lo_f10, 0.99 + 1e-12)    # 1% beyond 30 s, so the reading hits the cap
    return lowest, highest_bounded, highest


def f10_needed(reading, q=0.99, f30=1.0):
    """F(10) that makes the interpolated p99 equal `reading`, given F(30)."""
    frac = (reading - 10.0) / 20.0
    return (q - frac * f30) / (1.0 - frac)


def bounds_rows():
    lowest, highest_bounded, highest = p99_bounds()
    out = [
        {"item": "p99 reading, lowest possible", "value": round(lowest, 4)},
        {"item": "p99 reading, highest with nothing above 30 s", "value": round(highest_bounded, 4)},
        {"item": "p99 reading, highest at all (capped at 30)", "value": round(highest, 4)},
        {"item": "F(10) needed for a 27 s reading, nothing above 30 s", "value": round(f10_needed(27.0), 4)},
        {"item": "share of delays in (10, 12] needed for 27 s", "value": round(0.99 - f10_needed(27.0), 4)},
    ]
    for d in hq.fitted_shapes():
        out.append({"item": f"share of delays in (10, 12], {d.name} fit",
                    "value": round(d.cdf(12.0) - d.cdf(10.0), 4)})
    return out


# ---------- 2. a pile of delays just above 10 s ----------

def fit_body(mass, bump=BUMP, native=hq.NATIVE):
    """Lognormal body so that body plus Uniform(bump) with weight `mass` has the native
    p50 and p90 exactly. Both targets sit below the bump, so the body's own CDF must
    reach p / (1 - mass) there, which is closed form."""
    if not 0.0 <= mass < 0.10:
        raise ValueError("mass must leave room for the native p90 below the bump")
    z50 = hq._STD.inv_cdf(0.50 / (1.0 - mass))
    z90 = hq._STD.inv_cdf(0.90 / (1.0 - mass))
    l50, l90 = math.log(native[0.50]), math.log(native[0.90])
    sigma = (l90 - l50) / (z90 - z50)
    mu = l50 - sigma * z50
    body = hq.LogNormal(mu, sigma)
    if mass == 0:
        return hq.Mixture([(1.0, body)], name="bump_0")
    return hq.Mixture([(1.0 - mass, body), (mass, hq.Uniform(*bump))], name=f"bump_{mass}")


def mass_for_native_p99(top, native=hq.NATIVE):
    """Bump mass m for a pile spread evenly over (10, top] so the mixture's p99 is the
    native 12 s as well, with the body still holding p50 and p90 exactly. F(12) falls
    as m grows when top > 12, so bisect. Returns None when no m in [0, 0.1) works."""
    def g(m):
        return fit_body(m, (10.0, top)).cdf(native[0.99]) - 0.99
    lo, hi = 0.0, 0.0999
    if not g(lo) > 0 > g(hi):
        return None
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def bump_rows(tops=BUMP_TOPS):
    """One block per bump top: every row matches all three native numbers."""
    out = []
    for top in tops:
        m = mass_for_native_p99(top)
        if m is None:
            continue
        d = fit_body(m, (10.0, top))
        res = hq.exact_errors(d)
        for q in hq.QUANTILES:
            r = res[q]
            out.append({"bump_top": top, "bump_mass": round(m, 4), "body_sigma": round(d.parts[0][1].sigma, 4),
                        "quantile": q, "true": round(r["true"], 4), "interp": round(r["interp"], 4),
                        "err": round(r["err"], 4), "share_10_to_12": round(d.cdf(12.0) - d.cdf(10.0), 4)})
    return out


# ---------- 3. how wrong is the native reference ----------

def native_edges(schema=3, lo=1e-3, hi=1e3):
    """Native histogram bucket upper bounds 2^(i / 2^schema) covering [lo, hi]."""
    step = 2 ** -schema
    i0 = math.floor(math.log2(lo) / step)
    i1 = math.ceil(math.log2(hi) / step)
    return tuple(2.0 ** (i * step) for i in range(i0, i1 + 1))


def native_quantile(q, dist, edges, mode):
    """Quantile from native-like buckets, linear or exponential inside the bucket.
    The rank never reaches the first bucket for these shapes, so its lower bound
    does not matter."""
    rank = q
    prev_edge, prev_f = 0.0, 0.0
    for e in edges:
        f = dist.cdf(e)
        if f >= rank:
            frac = (rank - prev_f) / (f - prev_f) if f > prev_f else 1.0
            if mode == "linear" or prev_edge <= 0:
                return prev_edge + (e - prev_edge) * frac
            return prev_edge * (e / prev_edge) ** frac
        prev_edge, prev_f = e, f
    return edges[-1]


def native_rows(schemas=(3, 0)):
    out = []
    for d in hq.fitted_shapes():
        for s in schemas:
            edges = native_edges(s)
            for mode in ("linear", "exponential"):
                for q in hq.QUANTILES:
                    true = d.quantile(q)
                    est = native_quantile(q, d, edges, mode)
                    out.append({"shape": d.name, "schema": s, "mode": mode, "quantile": q,
                                "true": round(true, 4), "native": round(est, 4),
                                "err": round(est - true, 4)})
    return out


# ---------- 4. does the definition of "true" decide the n = 500 ties ----------

def linear_sample_quantile(sorted_values, q):
    """Hyndman and Fan type 7, the default in numpy and R."""
    n = len(sorted_values)
    h = (n - 1) * q
    lo = math.floor(h)
    hi = min(lo + 1, n - 1)
    return sorted_values[lo] + (h - lo) * (sorted_values[hi] - sorted_values[lo])


def tiebreak_rows(n=500, seeds=range(200)):
    out = []
    for d in hq.fitted_shapes():
        for s in seeds:
            values = d.sample(random.Random(s), n)
            cum = hq.bucket_counts(values)
            est = hq.histogram_quantile(0.99, cum)
            srt = sorted(values)
            nr = hq.nearest_rank(srt, 0.99)
            if est - nr <= 0:
                t7 = linear_sample_quantile(srt, 0.99)
                out.append({"shape": d.name, "seed": s, "n": n, "interp": round(est, 4),
                            "true_nearest_rank": round(nr, 4), "err_nearest_rank": round(est - nr, 4),
                            "true_type7": round(t7, 4), "err_type7": round(est - t7, 4)})
    return out


def write(name, data):
    path = os.path.join(OUT, name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    return path


def main():
    os.makedirs(OUT, exist_ok=True)
    write("friday_bounds.csv", bounds_rows())
    bump = bump_rows()
    write("friday_bump.csv", bump)
    write("friday_native.csv", native_rows())
    write("friday_tiebreak.csv", tiebreak_rows())


if __name__ == "__main__":
    main()
