# histogram-quantile-bias

**Inspired by [How we halved DNS build delay and cut memory use by 85%](https://blog.cloudflare.com/dns-targeted-zone-builds/)**, Alex Fattouche, Cloudflare, 2 Nov 2026.

The post's first latency chart used a classic histogram with buckets at 1, 5, 10 and 30 seconds. It says a percentile that falls between two edges "is estimated as if delays were spread evenly across that range", and since "most delays sit near the bottom of their range, those estimates come out high": that chart read p99 near 27 to 30 s and p90 about 7.4 s, while a native histogram later put the median at about 3.4 s, p90 at about 5.5 s and p99 at about 12 s. The post gives no measure of how big that bias is or when it holds. This project puts a number on it: it fits delay distributions to the post's native numbers, buckets them the way a Prometheus classic histogram does, and compares the interpolated p50, p90 and p99 to the true ones. The question of when the error flips sign is ours, not the post's.

Status: Wednesday. `python3 hq.py` emits the exact path table as CSV and `test_hq.py` has 28 tests on the harness. Not swept yet (Thursday) and not attacked yet (Friday), so nothing below is a finding.

## Hypothesis

Written before any code, and kept as written whatever the week finds.

> I believe the post is right about p90 and p99 but that its explanation does not cover the size of the gap it shows. With buckets at 1/5/10/30, p90 and p99 fall in the 5 to 10 and 10 to 30 buckets, where a right skewed delay distribution has falling density, so interpolation reads high there. But p50 falls in the 1 to 5 bucket, which for a median of 3.4 s likely holds the mode of the distribution, so density there is rising over part of the range and I expect p50 to read low or near true, not high. I also believe bucketing alone cannot turn a true p99 of 12 s into a reading of 27 s for any smooth shape fitted to the native numbers, so most of the post's coarse vs native p99 gap comes from something else, most likely the different time window and the system changing in between.
>
> If true I would see:
>
> 1. Interpolated p99 above true p99 for every fitted shape and every seed, by somewhere between about 3 and 10 seconds, so a reading of roughly 15 to 22 s, not 27.
> 2. Interpolated p90 above true p90 for every fitted shape, by under 2 seconds.
> 3. Interpolated p50 within a few tenths of a second of true, and below true for at least the lognormal and gamma fits.
> 4. Shapes not fitted to the post (mass piled near the top of a bucket, or a bimodal mix) where p90 or p99 reads low, which shows "comes out high" is a property of the shape and not of interpolation.

### What would prove it wrong

Decided now so the experiment can fail:

- Any shape fitted to the native numbers where interpolated p99 reads **at or below** true p99. That contradicts the post's "comes out high" for its own distribution, and my point 1.
- Any smooth fitted shape where interpolated p99 reaches **27 s or more**. Then bucketing alone does explain the post's gap and my second claim is wrong.
- Interpolated p50 reading high by more than the p90 error, for the fitted shapes. Then the "bottom of the range" story holds even in the 1 to 5 bucket and point 3 is wrong.

A hand bound for the second check, so Friday has something to compare the sweep against. With true p99 at 12 s, at least 99% of delays sit below 12 s, so the 10 to 30 bucket's interpolation gives `10 + 20 * (0.99 - F(10)) / (F(30) - F(10))`. Reaching 27 needs that fraction at 0.85, which with `F(30)` near 1 means `F(10)` about 0.93: about 6% of all delays packed between 10 and 12 s and only 1% beyond. A smooth right skewed fit should not look like that, which is why I expect 15 to 22 s. If the fits do look like that, the bound was the wrong intuition and the README says so.

## Plan for the week

- **Tue.** `hq.py`, zero dependencies. A seeded sampler for each shape, a bucketer with cumulative `le` counts at 1, 5, 10, 30 and +Inf, and an interpolator that follows Prometheus `histogram_quantile` (lower bound 0 for the first bucket, linear inside a bucket, and the last finite upper bound, 30, when the rank lands in +Inf). Also the exact quantile from the CDF, so the sampled result has a reference that does not depend on seeds.
- **Wed.** Emit one number per row: interpolated minus true, for p50, p90 and p99. Tests on the harness itself: the interpolator against hand worked cases, the +Inf rule, a uniform distribution inside a bucket (interpolation must be exact there, so error near 0), and a check that the sampler is not recycling values.
- **Thu.** Sweep shapes and seeds, raw output under `results/`. `python3 hq.py --seeds N --n SIZE` emits the sampled rows; sweep window size too, since the sampled p99 spread is wide at 5000.
- **Fri.** Try to kill it (see below).
- **Sat.** Rewrite this README around whatever survived.

## Modelling choices still open

These are ours, not the post's, and each one gets recorded when it is made.

- **Shapes.** Lognormal and gamma, which have two parameters each and cannot hit three quantiles exactly, so they get a least squares fit on log quantiles and the fit error is reported next to the result. Plus a three parameter shape (a lognormal body with a heavier tail component) that can hit all three. Plus the off fit shapes for point 4.
- **True quantile.** The exact quantile of the fitted distribution, and for sampled runs the nearest rank sample quantile. Which one the headline uses is decided Tuesday, before results.
- **Window size.** How many events one scrape window holds changes the sampling noise, not the bias. Sweep it, and say so if the answer moves with it.

## Choices made Tuesday

Made before any sweep, so the sweep cannot pick them.

- **Headline uses the exact path.** Bucket fractions come from the CDF and the true quantile is the distribution's own, so the headline error is the bias of interpolation with no sampling noise. The sampled path (a seeded window, compared to that window's nearest rank quantile) is the check on window noise, reported beside it, not instead of it.
- **Three parameter shape is a shifted lognormal**, not the body plus tail mix planned Monday, because it hits all three native quantiles exactly in closed form plus one bisection. Its fit puts the minimum delay near 2.8 s, which is a strong assumption, so it stays one arm of three. The body plus tail mix can join Thursday as an extra arm if there is time.
- **Lognormal and gamma** are fitted by least squares on log quantiles and miss the native numbers by up to about 0.9 s (lognormal) and 1.4 s (gamma) at p90 and p99. That fit error gets reported next to every result.
- **Interpolator** follows Prometheus `histogram_quantile` for classic buckets: lower bound 0 for the first bucket, linear inside a bucket, and the last finite edge (30) when the rank lands in +Inf.
- **Off fit shapes** for point 4: `top_of_5_10` (a cluster just under 10 s) and `cluster_near_30` (3% of delays clustered near 27 s).

## Wednesday's output, before the sweep

`python3 hq.py`, exact path, seconds. `err` is interpolated minus true; `fit err` is the shape's own quantile minus the post's native number.

| shape | q | true | interpolated | err | fit err |
|---|---|---|---|---|---|
| lognormal | p50 | 3.19 | 3.47 | +0.28 | -0.21 |
| lognormal | p90 | 6.34 | 7.73 | +1.40 | +0.84 |
| lognormal | p99 | 11.10 | 17.88 | +6.79 | -0.90 |
| gamma | p50 | 3.19 | 3.46 | +0.26 | -0.21 |
| gamma | p90 | 6.60 | 7.98 | +1.38 | +1.10 |
| gamma | p99 | 10.64 | 16.35 | +5.71 | -1.36 |
| shifted lognormal | p50 | 3.40 | 3.31 | -0.09 | 0 |
| shifted lognormal | p90 | 5.50 | 6.46 | +0.96 | 0 |
| shifted lognormal | p99 | 12.00 | 18.60 | +6.60 | 0 |
| top_of_5_10 (off fit) | p90 | 9.62 | 9.05 | -0.57 | |
| top_of_5_10 (off fit) | p99 | 10.26 | 23.18 | +12.92 | |
| cluster_near_30 (off fit) | p99 | 27.47 | 24.76 | -2.71 | |

Against the hypothesis as written Monday:

1. p99 reads high on all three fitted shapes, by 5.7 to 6.8 s, so 16.3 to 18.6 s. Inside the 15 to 22 s predicted and well short of 27, so on this table bucketing alone does not explain the post's coarse p99.
2. p90 reads high by 0.96 to 1.40 s, under the 2 s predicted.
3. **Wrong on sign.** p50 reads high on lognormal (+0.28) and gamma (+0.26) and low only on the shifted lognormal (-0.09). It stays well under the p90 error, so the refutation line for point 3 is not crossed, but the prediction that it reads low for lognormal and gamma failed. Kept as written above.
4. Each off fit shape reads low at one quantile: p90 in `top_of_5_10`, p99 in `cluster_near_30`.

Tuesday's two flags, checked:

- **p50 reading high is not an interpolator bug.** By hand from the lognormal fit, F(1) = 0.0152 and F(5) = 0.799, so the 1 to 5 bucket gives 1 + 4 x (0.5 - 0.0152) / (0.799 - 0.0152) = 3.474, which is what `hq.py` prints. The interpolator also reads exact on uniform spread, inside one bucket and across all of them (tests).
- **The 5.0 s sampled p99 error was window noise.** Five seeded windows of 5000 from the lognormal fit gave sampled p99 errors of 7.86, 5.08, 5.03, 4.18 and 8.45 s against 6.79 s on the exact path. Only about 50 delays per window sit above p99, and the 10 to 30 bucket's count moves the interpolated value a lot. Thursday sweeps window size to put a number on that spread.

Tests: `python3 -m unittest -v`, 28 pass. A mutation check planted 10 bugs in a copy of `hq.py`; the tests caught 9 at first and missed a `<` vs `<=` slip in the bucket search, which only shows when a rank lands exactly on an edge before an empty bucket. A test for that case was added and catches it. The tenth mutant moves the switch point between the two gamma CDF methods, both correct, so no test can or should catch it.

## Friday risks, planned now

- **Definitional.** For one fixed distribution the bias is just arithmetic on its CDF. So the result is not "interpolation is biased"; it is the size over the fitted family, whether the post's own numbers are consistent with each other, and the shapes where the sign flips.
- **Fixture.** The coarse chart covers about two hours and the native one about four, and the system changed in between. Everything is fitted to the native numbers, and the README must say the coarse readings come from a different period, so a mismatch is not proof of anything about Cloudflare.
- **Headline restated.** The checks above are the numbers that would have shown the hypothesis wrong. If a result cannot move any of them, it is not a result.
- **No claim about Cloudflare's real distribution.** We only see three or four numbers from the post.
