# histogram-quantile-bias

**Inspired by [How we halved DNS build delay and cut memory use by 85%](https://blog.cloudflare.com/dns-targeted-zone-builds/)**, Alex Fattouche, Cloudflare, 2 Nov 2026.

The post's first latency chart used a classic histogram with buckets at 1, 5, 10 and 30 seconds. It says a percentile that falls between two edges "is estimated as if delays were spread evenly across that range", and since "most delays sit near the bottom of their range, those estimates come out high": that chart read p99 near 27 to 30 s and p90 about 7.4 s, while a native histogram later put the median at about 3.4 s, p90 at about 5.5 s and p99 at about 12 s. The post gives no measure of how big that bias is or when it holds. This project puts a number on it: it fits delay distributions to the post's native numbers, buckets them the way a Prometheus classic histogram does, and compares the interpolated p50, p90 and p99 to the true ones. The question of when the error flips sign is ours, not the post's.

Status: Friday. Attacked, see "Friday's attacks" and "What was wrong first" at the end. The README gets rewritten around what survived on Saturday, so sections above Friday's still read as they did before it.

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

## Thursday's sweep, before Friday

`python3 sweep.py` (about 3.5 minutes) writes four files to `results/`:

- `exact.csv`, the headline table above, identical to `python3 hq.py`
- `sampled.csv`, 15000 rows: 5 shapes, 200 seeds (0 to 199), window sizes 500, 1000, 5000, 20000 and 100000, three quantiles
- `sampled_summary.csv`, per shape, window size and quantile: mean, sd, 5th, 50th and 95th percentile, min and max of the error over the 200 seeds, and the fraction reading high
- `sigma_sweep.csv`, a lognormal with the median held at the post's 3.4 s and sigma from 0.10 to 1.50 in steps of 0.05, exact path

Rerunning reproduces the files: `hq.py` output diffs clean against `exact.csv`, and regenerating the n = 1000 windows matches all 3000 rows. `test_sweep.py` adds 3 tests on the summary and the sigma sweep, so 31 pass.

**Window size, p99 error on the fitted shapes** (seconds, 200 windows each, from `sampled_summary.csv`):

| shape | n | mean | 5th to 95th pct | min | windows reading at or below true |
|---|---|---|---|---|---|
| lognormal | 500 | +6.12 | +0.14 to +10.42 | -0.02 | 1 of 200 |
| lognormal | 5000 | +6.53 | +4.29 to +8.09 | +2.44 | 0 |
| lognormal | 100000 | +6.76 | +6.34 to +7.15 | +6.17 | 0 |
| gamma | 500 | +4.95 | +0.09 to +10.40 | -0.01 | 2 of 200 |
| gamma | 5000 | +5.69 | +3.14 to +7.66 | +1.73 | 0 |
| gamma | 100000 | +5.72 | +5.21 to +6.27 | +4.94 | 0 |
| shifted lognormal | 500 | +5.97 | +0.42 to +10.13 | +0.04 | 0 |
| shifted lognormal | 5000 | +6.39 | +4.44 to +7.89 | +1.81 | 0 |
| shifted lognormal | 100000 | +6.58 | +6.24 to +6.91 | +6.08 | 0 |

The mean moves toward the exact path value as the window grows, and the spread shrinks roughly with the square root of n. p50 and p90 barely move with n (sd under 0.3 s even at 500). Against the refutation lines:

- **p99 at or below true, line 1.** Never on the exact path. In sampled windows, 3 of 600 at n = 500 (by 0.01 to 0.02 s, so a tie in practice) and 0 of 2400 at n = 1000 and above. Point 1 said "every seed", so strictly it fails at n = 500, where about 5 delays sit above p99 and the window decides. Recorded here, not smoothed over.
- **p99 reaching 27 s, line 2.** Not in any of the 3000 fitted windows. The highest reading was 25.38 s (shifted lognormal, n = 500); at n = 5000 it was 21.24 s.
- **Point 1's 3 to 10 s range** holds for every window at n = 20000 and above, for all but 2 to 8 of 200 at n = 5000, and fails for a quarter to two fifths of windows at n = 500.

**Sigma sweep, median held at 3.4 s** (exact path, from `sigma_sweep.csv`). The fitted lognormal has sigma 0.536.

- p50 reads low for sigma up to 0.35 (-0.40 s at 0.10) and high from 0.40 up (+0.15 at 0.50, +0.57 at 1.50). So point 3's sign depends on spread, and the fit sits on the high side of the crossover.
- Interpolated p99 first reaches 27 s at sigma 0.70, where the true p99 is already 17.3 s, not 12. So within this family a 27 s reading needs a true p99 well above the native 12 s.
- p99 reads low from sigma 0.95 up, where the true p99 passes 30 s and the rank lands in +Inf, so the reading is capped at 30.
- p99 error is not monotonic in sigma: it dips to +0.27 s at sigma 0.45, where the true p99 (9.69 s) sits just under the 10 s edge and the 5 to 10 bucket does the interpolating. Bucket edges, not spread, set the size there.

Not done Thursday: the body plus tail mix arm from Monday's plan.

## Friday risks, planned now

- **Definitional.** For one fixed distribution the bias is just arithmetic on its CDF. So the result is not "interpolation is biased"; it is the size over the fitted family, whether the post's own numbers are consistent with each other, and the shapes where the sign flips.
- **Fixture.** The coarse chart covers about two hours and the native one about four, and the system changed in between. Everything is fitted to the native numbers, and the README must say the coarse readings come from a different period, so a mismatch is not proof of anything about Cloudflare.
- **Headline restated.** The checks above are the numbers that would have shown the hypothesis wrong. If a result cannot move any of them, it is not a result.
- **No claim about Cloudflare's real distribution.** We only see three or four numbers from the post.

## Friday's attacks

`python3 friday.py` (a few seconds) writes four files to `results/`, and `test_friday.py` adds 14 tests, so 45 pass. A mutation check planted 9 bugs in a copy of `friday.py` and the tests caught all 9.

**1. What the post's three native numbers allow, over every shape, not only smooth ones** (`friday_bounds.csv`). True p90 at 5.5 s and true p99 at 12 s pin F(10) between 0.90 and 0.99 and F(30) at 0.99 or more, and the 1/5/10/30 reading of p99 depends on nothing else. So the interpolated p99 can be anything from 10 s to 30 s, or up to 28 s if no delay passes 30 s. A 27 s reading with nothing above 30 s needs F(10) = 0.933, which means **5.7% of all delays between 10 and 12 s**. The three smooth fits put 0.7% to 1.0% there, 6 to 8 times less, which is why they read 16 to 19 s. This is arithmetic on the post's numbers, not a measurement, and it needs no sampling.

**2. A pile of delays just above 10 s** (`friday_bump.csv`). Ours, not the post's: a lognormal body plus a share of delays spread evenly over 10 s to a top edge, with the body and the share solved so the mix has the native p50, p90 and p99 exactly. Exact path, seconds:

| pile over | share of all delays | interp p50 | interp p90 | interp p99 |
|---|---|---|---|---|
| 10 to 12.25 s | 9.0% | 3.27 | 8.25 | 27.78 |
| 10 to 12.5 s | 5.0% | 3.33 | 7.23 | 26.01 |
| 10 to 13 s | 3.0% | 3.34 | 6.98 | 23.41 |
| 10 to 15 s | 1.6% | 3.35 | 6.86 | 18.56 |
| 10 to 20 s | 1.2% | 3.35 | 6.83 | 15.23 |
| 10 to 30 s | 1.1% | 3.35 | 6.82 | 13.65 |
| post's coarse chart, after the change | | about 3.3 | about 7.4 | near 27 |

The 10 to 12.5 s row has the post's native numbers and reads within about 0.2 s of the coarse p50 and p90 and about 1 s of the coarse p99. So bucketing alone can produce the post's whole coarse chart, if a few percent of delays sit just above 10 s. That is exactly the post's own wording ("most delays sit near the bottom of their range") applied to the 10 to 30 bucket.

**3. Is the native reference itself biased** (`friday_native.csv`). The fitted shapes read through native histogram buckets with growth factor 2^(1/8), which is what a bucket factor of 1.1 gives: p99 reads at most 0.054 s high, linear or exponential interpolation inside the bucket. With factor 2 (schema 0) it reads 1.9 to 3.7 s high. The post does not say which schema it used, so "native = true" costs about 0.05 s if it is the fine one.

**4. Do the n = 500 ties come from how "true" is defined** (`friday_tiebreak.csv`). No. The 3 windows where p99 read at or below true read low under linear (type 7) sample quantiles too, by 0.001 to 0.016 s. All three are windows whose own p99 sits just under 10 s (9.91 to 9.95), so the rank lands in the 5 to 10 bucket. Thursday's count stands.

## What was wrong first

- **Hypothesis claim 2 does not survive as written.** Monday said bucketing alone cannot turn a true 12 s p99 into 27 s "for any smooth shape", so most of the gap comes from something else. Attack 1 shows the post's numbers allow anything from 10 to 30 s, and attack 2 builds a shape with all three native numbers that reproduces the coarse p50, p90 and p99. The 16 to 19 s result holds only for single hump shapes. Whether Cloudflare's delays have a pile just above 10 s, or the coarse chart's period simply differed, the post's numbers cannot tell apart: **confounded**, and it stays confounded without the raw buckets. A hint, not a result: the coarse p99 stays near 27 s even before the change, while the median halves, which a separate population of slow delays would do. The post's per plan rebuild interval is one candidate for such a pile; that is a guess and goes in no claim.
- **Point 3 was wrong on sign** for the lognormal and gamma fits (Wednesday, kept above), and the sigma sweep showed the sign depends on spread.
- **Point 1's "every seed" fails at n = 500**, 3 of 600 windows (Thursday). Attack 4 confirms it is real, not a definition of "true".
- **Friday's first pile arm was wrong.** It spread the pile over 10 to 12 s only. With nothing of the body above 12 s, the mix cannot have its p99 at 12, and the bisection quietly returned its upper limit, a mix with p99 at 11.8 s, which then looked like a 28 s reading from the native numbers. Caught by printing the mix's own quantiles. Fixed by letting the pile run past 12 s and solving its share; a test now checks that a pile ending at 12 s has no solution and that every row has all three native numbers.
- **A Friday test was wrong, not the code.** Linear interpolation is exact on a uniform only when its ends sit on bucket edges; the first version used 1 to 9 s, and 9 is not a schema 3 edge.

What survives for Saturday: for smooth single hump shapes fitted to the native numbers, the 1/5/10/30 p99 reads high by 5.7 to 6.8 s (16.3 to 18.6 s), and a 27 s reading needs at least 5.7% of all delays between 10 and 12 s, 6 to 8 times what those shapes have. Both are about the shape, so the README has to lead with the condition, not the 16 to 19 s.

