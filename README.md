# histogram-quantile-bias

**Inspired by [How we halved DNS build delay and cut memory use by 85%](https://blog.cloudflare.com/dns-targeted-zone-builds/)**, Alex Fattouche, Cloudflare, 2 Nov 2026.

The post's first latency chart used a classic histogram with buckets at 1, 5, 10 and 30 seconds. It says a percentile that falls between two edges "is estimated as if delays were spread evenly across that range", and since "most delays sit near the bottom of their range, those estimates come out high": that chart read p99 near 27 to 30 s and p90 about 7.4 s, while a native histogram later put the median at about 3.4 s, p90 at about 5.5 s and p99 at about 12 s. The post gives no measure of how big that bias is or when it holds. This project puts a number on it: it fits delay distributions to the post's native numbers, buckets them the way a Prometheus classic histogram does, and compares the interpolated p50, p90 and p99 to the true ones. The question of when the error flips sign is ours, not the post's.

Status: Monday. Hypothesis and plan only. No code yet, on purpose.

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
- **Thu.** Sweep shapes and seeds, raw output under `results/`.
- **Fri.** Try to kill it (see below).
- **Sat.** Rewrite this README around whatever survived.

## Modelling choices still open

These are ours, not the post's, and each one gets recorded when it is made.

- **Shapes.** Lognormal and gamma, which have two parameters each and cannot hit three quantiles exactly, so they get a least squares fit on log quantiles and the fit error is reported next to the result. Plus a three parameter shape (a lognormal body with a heavier tail component) that can hit all three. Plus the off fit shapes for point 4.
- **True quantile.** The exact quantile of the fitted distribution, and for sampled runs the nearest rank sample quantile. Which one the headline uses is decided Tuesday, before results.
- **Window size.** How many events one scrape window holds changes the sampling noise, not the bias. Sweep it, and say so if the answer moves with it.

## Friday risks, planned now

- **Definitional.** For one fixed distribution the bias is just arithmetic on its CDF. So the result is not "interpolation is biased"; it is the size over the fitted family, whether the post's own numbers are consistent with each other, and the shapes where the sign flips.
- **Fixture.** The coarse chart covers about two hours and the native one about four, and the system changed in between. Everything is fitted to the native numbers, and the README must say the coarse readings come from a different period, so a mismatch is not proof of anything about Cloudflare.
- **Headline restated.** The checks above are the numbers that would have shown the hypothesis wrong. If a result cannot move any of them, it is not a result.
- **No claim about Cloudflare's real distribution.** We only see three or four numbers from the post.
