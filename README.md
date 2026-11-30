# histogram-quantile-bias

**Inspired by [How we halved DNS build delay and cut memory use by 85%](https://blog.cloudflare.com/dns-targeted-zone-builds/)**, Alex Fattouche, Cloudflare, 2 Nov 2026.

The post's first latency chart used a classic histogram with buckets at 1, 5, 10 and 30 seconds. It says a percentile between two edges "is estimated as if delays were spread evenly across that range", and since "most delays sit near the bottom of their range, those estimates come out high": that chart read p90 about 7.4 s and p99 near 27 s, while a native histogram later put the median at about 3.4 s, p90 at about 5.5 s and p99 at about 12 s. The post does not say how big that bias is or when it holds. This project measures it on delay distributions fitted to the post's native numbers, read through the same 1/5/10/30 buckets the way Prometheus `histogram_quantile` reads them, and asks whether bucketing alone can explain the gap between the two charts. That second question, and the search for shapes where the error flips sign, are ours, not the post's.

## Finding

**The answer depends on the shape of the tail, and the post's numbers cannot pin it down.**

- If delays form one smooth hump (lognormal, gamma or shifted lognormal fitted to the native p50, p90 and p99), the 1/5/10/30 buckets read p99 high by 5.7 to 6.8 s, so 16.3 to 18.6 s, and p90 high by 1.0 to 1.4 s. Bucketing then explains only part of the post's 12 s vs 27 s gap.
- If a few percent of delays pile up just above 10 s, bucketing alone reproduces the whole coarse chart. A lognormal body plus 5% of delays spread over 10 to 12.5 s has the native p50, p90 and p99 exactly and reads p50 3.33, p90 7.23 and p99 26.0 s, against the coarse chart's about 3.3, 7.4 and near 27.
- What separates the two is one number: the share of all delays between 10 and 12 s. A 27 s reading needs at least **5.7%** there (arithmetic on the post's numbers, no fitting). The smooth fits have **0.7% to 1.0%**, 6 to 8 times less.

The post's three native numbers allow any 1/5/10/30 p99 reading from 10 s to 30 s, so without the raw bucket counts the coarse vs native gap is confounded: a pile just above 10 s and a different measurement period both fit.

Exact path (bucket fractions from the CDF, no sampling noise), seconds. `err` is interpolated minus true.

| shape | p50 err | p90 err | p99 true | p99 interpolated | p99 err | share of delays in 10 to 12 s |
|---|---|---|---|---|---|---|
| lognormal fit | +0.28 | +1.40 | 11.10 | 17.88 | +6.79 | 1.0% |
| gamma fit | +0.26 | +1.38 | 10.64 | 16.35 | +5.71 | 1.0% |
| shifted lognormal fit | -0.09 | +0.96 | 12.00 | 18.60 | +6.60 | 0.7% |
| body + 1.1% pile over 10 to 30 s | -0.05 | +1.32 | 12.00 | 13.65 | +1.65 | 0.2% |
| body + 1.6% pile over 10 to 15 s | -0.05 | +1.36 | 12.00 | 18.56 | +6.56 | 0.8% |
| body + 3.0% pile over 10 to 13 s | -0.06 | +1.48 | 12.00 | 23.41 | +11.41 | 2.0% |
| body + 5.0% pile over 10 to 12.5 s | -0.07 | +1.73 | 12.00 | 26.01 | +14.01 | 4.0% |
| body + 9.0% pile over 10 to 12.25 s | -0.13 | +2.75 | 12.00 | 27.78 | +15.78 | 8.0% |
| post's coarse chart, after the change | | | | near 27 | | |

Every "body + pile" row has the native p50 3.4, p90 5.5 and p99 12 exactly; the fits miss by up to 0.9 s (lognormal) and 1.4 s (gamma) at p90 and p99, shown in `results/exact.csv` as `fit_err`.

Other measured results that held up:

- **Sampling.** Over 200 seeded windows per size, the fitted shapes' p99 error averages +5.0 to +6.1 s at 500 events per window and +5.7 to +6.8 s at 100000, and never reaches 27 s in 3000 windows (highest 25.38 s at n = 500, 21.24 s at n = 5000). p99 read at or below true in 3 of 600 windows at n = 500, by 0.01 to 0.02 s, and in none of 2400 at n = 1000 and above.
- **p50 sign depends on spread.** With the median held at 3.4 s, a lognormal's p50 reads low up to sigma 0.35 and high from 0.40; the fit sits at 0.536, so it reads high. Within that family the interpolated p99 first reaches 27 s at sigma 0.70, where the true p99 is already 17.3 s.
- **The native reference is close to true.** Read through native buckets with growth factor 2^(1/8), the fitted shapes' p99 reads at most 0.054 s high. With factor 2 it reads 1.9 to 3.7 s high. The post does not say which it used.
- **"Comes out high" is a property of the shape.** A cluster just under 10 s reads p90 0.57 s low, and 3% of delays near 27 s reads p99 2.71 s low.

## Method

Everything is Python 3 standard library, offline and seeded.

- `hq.py` fits three shapes to the post's native numbers: lognormal and gamma by least squares on log quantiles (two parameters cannot hit three quantiles), and a shifted lognormal that hits all three exactly. It buckets each one at 1, 5, 10, 30 and +Inf and interpolates the way Prometheus `histogram_quantile` does for classic buckets: lower bound 0 for the first bucket, linear inside a bucket, and the last finite edge (30) when the rank lands in +Inf. The headline compares against each shape's exact quantile, so there is no sampling noise; the sampled path compares a seeded window against that window's nearest rank quantile.
- `sweep.py` runs the sampled path for 5 shapes x 200 seeds x window sizes 500, 1000, 5000, 20000 and 100000, plus a lognormal sigma sweep from 0.10 to 1.50 with the median held at 3.4 s.
- `friday.py` does the attacks: the bounds the native numbers allow on the 1/5/10/30 p99 reading, the body plus pile mix (lognormal body plus a uniform share from 10 s to a top edge, with body sigma and share solved so the mix has all three native numbers), the native histogram reading at schema 0 and 3, and a recheck of the n = 500 ties under type 7 sample quantiles.

The choices were made before the sweeps ran and are ours: the headline uses the exact path, the three parameter fit is a shifted lognormal (its minimum delay is near 2.8 s), and the pile is uniform.

## Repro

    cd projects/histogram-quantile-bias
    python3 -m unittest -v      # 45 tests, about 2 s
    python3 hq.py               # exact path table, same as results/exact.csv
    python3 sweep.py            # about 3.5 minutes, writes exact, sampled, sampled_summary, sigma_sweep
    python3 friday.py           # a few seconds, writes friday_bounds, friday_bump, friday_native, friday_tiebreak

All output lands in `results/`, and rerunning reproduces the committed files. The tests cover the interpolator against hand worked cases, the +Inf rule, exactness on uniform spread, the samplers not recycling values, the summary and sigma sweep, and every pile row having all three native numbers. Mutation checks planted bugs in copies of `hq.py` (9 of 9 real bugs caught, after one added test) and `friday.py` (9 of 9).

## What was wrong first

The hypothesis, written Monday before any code and kept as written (trimmed here; the full text is in commit 3562cb0):

> I believe the post is right about p90 and p99 but that its explanation does not cover the size of the gap it shows. [...] p50 falls in the 1 to 5 bucket, which for a median of 3.4 s likely holds the mode of the distribution [...] so I expect p50 to read low or near true, not high. I also believe bucketing alone cannot turn a true p99 of 12 s into a reading of 27 s for any smooth shape fitted to the native numbers, so most of the post's coarse vs native p99 gap comes from something else, most likely the different time window and the system changing in between.
>
> 1. Interpolated p99 above true p99 for every fitted shape and every seed, by somewhere between about 3 and 10 seconds.
> 2. Interpolated p90 above true p90 for every fitted shape, by under 2 seconds.
> 3. Interpolated p50 within a few tenths of a second of true, and below true for at least the lognormal and gamma fits.
> 4. Shapes not fitted to the post where p90 or p99 reads low.

What broke:

- **The main claim does not survive.** "Most of the gap comes from something else" held only because the fits were all single hump shapes. Friday showed the native numbers allow any p99 reading from 10 to 30 s, and built a shape with all three native numbers that reproduces the coarse p50, p90 and p99. So the 16 to 19 s result is a statement about smooth shapes, not about Cloudflare's delays, and the gap is confounded. A hint, not a result: the coarse p99 stays near 27 s even before the change, while the median halves, which a separate group of slow delays would do. The post's per plan rebuild interval is one candidate for such a group; that is a guess and goes in no claim.
- **Point 3 was wrong on sign.** p50 reads high on the lognormal (+0.28) and gamma (+0.26) fits. Checked by hand, not a bug: F(1) = 0.0152 and F(5) = 0.799 give 1 + 4 x (0.5 - 0.0152) / (0.799 - 0.0152) = 3.474. The sigma sweep then showed the sign depends on spread.
- **Point 1's "every seed" fails at n = 500**, 3 of 600 windows. All three are windows whose own p99 sits just under 10 s, so the rank lands in the 5 to 10 bucket, and they read low under type 7 sample quantiles too, so it is not an artifact of how "true" is defined.
- **A single sampled window looked like a result.** Tuesday's smoke run gave a 5.0 s p99 error against the exact path's 6.8 s. Five windows of 5000 ranged from 4.18 to 8.45 s, since only about 50 delays sit above p99; that is why the headline uses the exact path and the sweep reports spread.
- **Friday's first pile arm reported a number from a broken solve.** It spread the pile over 10 to 12 s only, which cannot give p99 = 12, and the bisection silently returned its upper limit: a mix with p99 at 11.8 s that looked like a 28 s reading from the native numbers. Caught by printing the mix's own quantiles; a test now checks that a pile ending at 12 s has no solution.
- **A bucket search bug the first tests missed.** A `<` vs `<=` slip only shows when a rank lands exactly on an edge before an empty bucket. The mutation check found the gap and a test now covers it.

## Limits

- **The headline is partly arithmetic.** The 5.7% threshold and the 10 to 30 s range follow from the post's three numbers with no simulation, and the smooth fit errors are fixed by each CDF. What is measured is the size over a small family of shapes we chose, which is not evidence about Cloudflare's real distribution. We see three numbers from the post, read off charts, and nothing else.
- **The two charts are different periods.** The coarse chart covers about two hours and the native one about four, and the post says the system changed in between. Fitting everything to the native numbers assumes they describe the same population the coarse chart saw after the change. The post's own caption says the native p99 was "mostly between 10 and 14 seconds", not a fixed 12.
- **The pile shape is ours.** A uniform share from 10 s up is the simplest thing that can sit just above an edge, not something the post describes. Other shapes with the same share between 10 and 12 s would read similarly, but that is the bound in Friday's attack, not a sweep of them.
- **The fitted shapes miss the native numbers.** Lognormal and gamma miss p90 and p99 by up to 0.9 and 1.4 s. Only the shifted lognormal and the pile mixes hit all three, and the shifted lognormal assumes no delay under about 2.8 s.
- **The interpolator follows Prometheus classic histograms as documented.** If Cloudflare's dashboard computed quantiles another way, for example a different +Inf rule or a different lower bound for the first bucket, the numbers move.
- **The native reference check assumes the native histogram is the fine schema.** At schema 0 it would read 1.9 to 3.7 s high itself, which would shrink the gap the post describes.
- **Sampled windows are independent draws.** Real scrape windows overlap and the delays inside them are correlated, so the per window spread here is a floor, not an estimate.
