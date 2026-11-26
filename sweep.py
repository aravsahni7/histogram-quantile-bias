"""Thursday's sweep. Writes raw output under results/, stdlib only.

  results/exact.csv          exact path, every shape, the headline table
  results/sampled.csv        every seeded window, every shape, every window size
  results/sampled_summary.csv  per shape, window size and quantile: spread of err over seeds
  results/sigma_sweep.csv    lognormal with the median held at the post's 3.4 s, spread swept,
                             exact path, so the refutation lines are checked over a parameter
                             and not only at three fits

Run from this directory: python3 sweep.py
"""

import csv
import math
import os
import statistics

import hq

SEEDS = range(200)
SIZES = (500, 1000, 5000, 20000, 100000)
SIGMAS = tuple(round(0.10 + 0.05 * i, 2) for i in range(29))  # 0.10 to 1.50
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def write(name, fields, data):
    path = os.path.join(OUT, name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    return path


def summarise(sampled):
    """Group sampled rows by shape, n and quantile. Quantiles of err are nearest rank over seeds."""
    groups = {}
    for r in sampled:
        groups.setdefault((r["shape"], r["n"], r["quantile"]), []).append(r["err"])
    out = []
    for (shape, n, q), errs in groups.items():
        s = sorted(errs)
        out.append({
            "shape": shape, "n": n, "quantile": q, "seeds": len(s),
            "mean_err": round(statistics.fmean(s), 4),
            "sd_err": round(statistics.stdev(s), 4),
            "p05_err": hq.nearest_rank(s, 0.05), "median_err": hq.nearest_rank(s, 0.50),
            "p95_err": hq.nearest_rank(s, 0.95),
            "min_err": s[0], "max_err": s[-1],
            "frac_high": round(sum(e > 0 for e in s) / len(s), 4),
        })
    return out


def sigma_sweep(median=hq.NATIVE[0.50]):
    out = []
    for sg in SIGMAS:
        d = hq.LogNormal(math.log(median), sg)
        res = hq.exact_errors(d)
        for q in hq.QUANTILES:
            r = res[q]
            out.append({"sigma": sg, "quantile": q, "true": round(r["true"], 4),
                        "interp": round(r["interp"], 4), "err": round(r["err"], 4)})
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    write("exact.csv", hq.FIELDS, hq.rows())
    sampled = []
    for n in SIZES:
        sampled += [r for r in hq.rows(seeds=SEEDS, n=n) if r["path"] == "sampled"]
    write("sampled.csv", hq.FIELDS, sampled)
    summary = summarise(sampled)
    write("sampled_summary.csv", list(summary[0]), summary)
    write("sigma_sweep.csv", ["sigma", "quantile", "true", "interp", "err"], sigma_sweep())


if __name__ == "__main__":
    main()
