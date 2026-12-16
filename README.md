# Echo identifiability

**How much can we know about a filter from its first 50 milliseconds?** Two stable filters produce the same 800 observed samples. One takes 0.299 seconds to lose 60 dB. The other takes 1.857 seconds. Even an optimal estimator must miss by at least **0.779 seconds** in one of those cases.

This repository develops the obstruction, proves exactly which samples remove it for a single-delay echo, and implements joint delay and gain estimation with uncertainty. Open [index.html](index.html) from a local checkout to explore the results offline. No build or server is required.

## Read the argument

| Chapter | What it establishes |
|---|---|
| [1. Information limits](docs/limits.md) | Worst-case error, unseen energy, the first informative sample and optimal sampling even against adaptive policies |
| [2. Noisy inversion](docs/inference.md) | Unknown waveform, unknown delay, every feasible gain interval and exact Gaussian coverage under the model |
| [3. Experiments](docs/experiments.md) | 57,344 simulated trials, two baselines and a deliberately misspecified test |
| [4. Proof audit](docs/verification.md) | 22 symbolic obligations, seven rational enclosures and the boundary of machine verification |
| [5. Calibrating from silence](docs/calibration.md) | Unknown noise scale, unequal channel variances, a gap-based estimator and 18,432 new trials |

**How much can nine samples of silence tell us?** Using their sample variance as if it were exact drops nominal 95% coverage to 69.5% in the 32-sample example. [Theorem 9](docs/calibration.md) corrects for scale uncertainty with an independent quiet gap. If the two channels have different noise levels, the correction still needs their ratio.

**A useful failure.** At 10 dB in the two-arrival stress test, a single-echo fit picked the designated delay in 410 of 512 trials. Yet the confidence set rejected the entire model in **all 512**. A point estimate alone would have hidden the mismatch.

**A useful design rule.** With known pulse and delay, a fixed budget on total squared measurement error and a limit of $k$ distinct first-echo samples, measure the $k$ largest absolute pulse entries. [Theorem 4](docs/limits.md) constructs an adversary showing that choosing later samples based on earlier readings cannot improve worst-case accuracy. This claim depends on the noise model.

## Reproduce

Use Python 3.12. The estimator and experiments need NumPy. Only the proof script needs Z3. The simulation scripts regenerate their corresponding CSVs.

```sh
python -m pip install -r requirements.txt
python verify.py
python known_delay.py
python sweep.py
python calibration_study.py
python publish.py
python -m unittest -v
```

The [known-delay run](benchmark.csv) aggregates 43,008 trials. The [unknown-delay summary](sweep.csv) and [individual records](trials.csv) cover 14,336 more. The export script writes the summary to [explorer.js](explorer.js) for offline browsing. It makes no network requests.

## Try the estimator

```python
from echo import EchoFit, time_hull

# Four head samples and six more at indices 6 through 11.
# The repeat starts at index 7 with half the original amplitude.
model = EchoFit([1, 0, -.5, .2], [0, .5, 0, -.25, .1, 0], d_min=6)
print(model.fit())                    # approximately (7, 0.5)
print(model.feasible(radius_sq=.01))  # joint squared noise budget
bands = model.confidence(sigma=.02)   # separately assume known Gaussian noise
print(time_hull(bands, fs=100))        # seconds, or None on rejection
```

The second block starts at the smallest candidate delay. Its length determines the largest delay and must not exceed the smallest delay. This keeps second repeats outside the acquisition window. The included Gaussian quantile routine requires an even second-block length.

## Use the silent gap

```python
from calibration import from_record

head = [1, 0, -.25, 0]
gap = [.001, -.001, 0, .0002, .0001]
repeat_block = [0, .5, 0, -.125, 0, 0]
print(from_record(head + gap + repeat_block, m=4, d_min=9, d_max=11))
```

This asks for every compatible pair using the five guaranteed quiet samples to estimate noise variance. The [calibration study](calibration.csv) adds 18,432 simulations, bringing the combined count to 75,776. The two original experiments remain unchanged.

## Scope and origins

[Deep room impulse response completion](https://doi.org/10.1186/s13636-024-00383-1) motivates the short-observation question. This study uses a [feedback comb](https://www.dsprelated.com/freebooks/pasp/Feedback_Comb_Filters.html) and an envelope time measured along repeat peaks. It cannot establish accuracy in real rooms or rule out useful learned predictions with informative priors. See also [Donoho on optimal recovery](https://web.stanford.edu/dept/statistics/cgi-bin/donoho/wp-content/uploads/2018/08/SEOR.pdf), [total least squares](https://doi.org/10.1016/j.sigpro.2007.04.004) and [test inversion](https://www.stat.berkeley.edu/~wfithian/courses/stat210a/lectures/lecture15-F21.pdf).

This exploratory study, code and manuscript were developed with OpenAI Codex at Michael Meyers’ request. It is independent of university coursework and employer projects. All measurements are simulated. The results have not been peer reviewed and no claim of research priority is made.
