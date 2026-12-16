# Two simulations and a deliberate failure

[Overview](../README.md) · [Theory](inference.md) · [Trial records](../trials.csv) · [Explorer](../index.html)

All figures here describe synthetic data from fixed seeds. There are no measured rooms, training sets or inferred human preferences. The two experiments differ in pulse, sample rate, gain distribution, delay information and sample count. Comparing error numbers between them cannot isolate the price of unknown delay.

## A · Measure one known repeat

[known_delay.py](../known_delay.py) samples one deterministic 800-entry pulse at 16 kHz. The pulse uses a multiplicative congruential generator initialized to 123, exponential decay, and overrides at samples 0, 121 and 275. The script truncates the family to 100 periods for numerical checks. All fitted blocks occur within the first two periods. A 960-sample delay places the repeat at 60 ms. Capturing through 110 ms gives one complete direct block and one complete repeat. The gap samples are unused.

The clean direct block has RMS measured after common scaling. The same Gaussian noise standard deviation, equal to RMS times 10 raised to minus SNR divided by 20, applies independently to both blocks. NumPy seed 20261215. Each row below averages 512 trials at each of 12 gains from 0.25 to 0.80 in increments of 0.05. These 43,008 trials supply [84 aggregate rows](../benchmark.csv). The last CSV column gives the within-setting 95th percentile of absolute error for total least squares. CSV units are seconds.

| Head SNR | Midpoint, 50 ms | Ordinary LS, 110 ms | Total LS, 110 ms |
|---:|---:|---:|---:|
| −10 dB | 487.9 | 495.5 | 495.4 |
| −5 dB | 487.9 | 495.5 | 240.6 |
| 0 dB | 487.9 | 451.4 | 108.7 |
| 5 dB | 487.9 | 302.5 | 54.0 |
| 10 dB | 487.9 | 147.4 | 28.6 |
| 20 dB | 487.9 | 19.8 | 8.8 |
| 30 dB | 487.9 | 3.4 | 2.8 |

Entries are mean absolute errors in milliseconds. Ordinary least squares divides cross energy by observed head energy. The expected numerator equals gain times clean head energy. The expected denominator has an extra 800 noise variances. This illustrates attenuation, though a ratio of expectations does not equal the expected ratio. Both fits constrain gain to the known limits. The constant decision is minimax for the noiseless prefix under absolute loss. A prior-weighted median could perform better for a particular gain distribution. The −10 dB row shows the cost of fitting a weakly informative repeat.

## B · Search for the return

[sweep.py](../sweep.py) draws 512 independent cases per condition with NumPy seed 770391. Each head has 160 entries at 3.2 kHz and unit RMS. Delay is uniformly sampled from 192 through 224 samples inclusive. Gain is uniform on [0.25, 0.80). The acquisition ends at 120 ms, just before the earliest possible second repeat. The search includes 33 integer delays. Pulse and parameter draws vary across conditions, so compare estimators on the same rows, and treat across-condition contrasts as unpaired.

* **Click** places all energy at the first sample.
* **Broadband** multiplies independent normal draws by an exponential with time constant 64 samples.
* **Tone** windows a random-phase sinusoid at 0.067 cycles/sample with a Hann taper.
* **Two arrivals** adds a second copy of the broadband pulse with gain 0.35, offset by 16 samples, later for primary offsets below 16 and earlier otherwise. This intervention changes the measured second block. The target remains the designated primary path, even when it is weaker. There is no defined single decay for a composite room in this trial.

The same independent Gaussian noise convention applies. The estimator knows its standard deviation for the coverage calculation only. The comparison picks the maximum unnormalized cross-correlation on the same integer grid, a simple delay baseline related to the [generalized correlation framework](https://doi.org/10.1109/TASSP.1976.1162830). Both algorithms use all candidates. No holdout parameters were tuned.

| Pulse | Head SNR | Fitted delay exact | Correlation exact | Joint coverage | Empty sets | MAE |
|---|---:|---:|---:|---:|---:|---:|
| Broadband | −10 | 12.3% | 11.9% | 94.1% | 0.6% | 805.5 ms |
| Broadband | 0 | 90.8% | 90.4% | 94.7% | 3.9% | 264.8 ms |
| Tone | 0 | 26.2% | 27.5% | 95.1% | 0.6% | 274.6 ms |
| Broadband | 10 | 100% | 100% | 95.5% | 4.1% | 67.9 ms |
| Two arrivals | 10 | 80.1% | 80.5% | 0% | 100% | 162.3 ms |

**What failed?** At 0 dB a narrowband tone makes nearby peaks hard to distinguish. Joint least squares did slightly worse than correlation for exact delay on this row. Even correct delay leaves substantial gain uncertainty. At −10 dB broadband, the median nonempty time span reached the entire 1,868 ms parameter range to rounding. Nominal coverage can coexist with almost no information. At 10 dB all 512 two-arrival sets were empty while the point estimate recovered the designated delay in 410 cases. Lower noise exposed model mismatch.

Across the three matched pulse families the true pair appears in 10,193 of 10,752 sets (94.80%). Under independent 95% coverage the standard deviation of the pooled proportion is about 0.21 percentage points. For a single 512-trial group it is about 0.96 points. These Monte Carlo checks supplement the [coverage proof](inference.md). They do not establish coverage under model mismatch.

## File conventions

[sweep.csv](../sweep.csv) contains 28 rows. Rates are fractions of all cases, including rejections. Unique delay counts sets containing exactly one delay. Width is the median span between the extreme time values among nonempty sets. Empty cells mean no such cases. Mean and 95th percentile errors include every point fit, even when the model is rejected. Time units here are milliseconds.

[trials.csv](../trials.csv) contains 14,336 rows. Trial indices restart at zero per pulse and SNR. Each row records true and fitted parameters, correlation delay, joint coverage indicator, number of feasible delays, time span, absolute error, true time and the endpoints of the containing time interval. Empty sets have blank time bounds. A stored time interval may bridge gaps in the exact feasible set. Recover the original data by replaying the script from the seed in the original order.

## What would make the result more convincing?

1. Pre-register a fractional-delay model and run the interval inversion against off-grid paths.
2. Replace known noise variance with an independent calibration recording and derive a variance-ratio pivot.
3. Compare equal-duration and equal-energy excitations under the same peak limit. The click here has a high crest factor.
4. Use measured impulse responses from unseen rooms. Evaluate calibration, rejection frequency, interval width and audibility separately. A single-path model may be inappropriate even for a clean recording.
