# Can silence calibrate an echo?

[Observation model](inference.md) · [Estimator](../calibration.py) · [Experiment](../calibration_study.py) · [All counts](../calibration.csv)

The previous chapter assumes a known noise variance. Replacing that variance with a measurement from nine quiet samples can reduce nominal 95% joint coverage to **69.5%**, even if the echo model is exactly right. Here is a correction, including a way to use the previously discarded gap between arrivals.

## 9. What has to be known?

Keep the notation of [Theorem 5](inference.md). The direct block has length $m$ and the repeat search block has length $q$. Observe

$$
x=p+e, \qquad y=gS_dp+f.
$$

Allow different noise levels. Suppose $e$ has covariance $\sigma^2 I_m$ and $f$ has covariance $\rho^2\sigma^2 I_q$. The **ratio** $\rho>0$ is known. The **scale** $\sigma>0$ is unknown. The errors are independent centered Gaussian vectors. An independent quiet record of length $n$ has iid Gaussian samples with the same variance $\sigma^2$ as the direct block and arbitrary constant mean $\mu$.

One source of calibration data is internal to the experiment. Under the compact support hypothesis, samples $m,\dots,D-1$ are quiet for **every** admissible delay. Independent noise in these samples makes them usable without a separate recording. Select their indices before inspecting any values. Picking the quietest-looking region or using a gap ending at an estimated delay can break independence. A nonzero tail from the source also invalidates this construction.

## 10. Unequal noise levels

Write $w=S_d^\top y$ and $B=\|y\|^2-\|w\|^2$. For trial pulse $u$ the weighted objective is

$$
J_\rho(u)=\|x-u\|^2+(\|w-gu\|^2+B)/\rho^2.
$$

**Theorem 8.** For each candidate delay and gain, the minimizer and minimum are

$$
\hat p=\frac{\rho^2 x+g w}{\rho^2+g^2},\qquad
R_\rho(d,g)=\frac{B}{\rho^2}+\frac{\|w-gx\|^2}{\rho^2+g^2}.
$$

**Proof.** Multiply $J_\rho(u)-B/\rho^2$ by $\rho^2(\rho^2+g^2)$. Expand and regroup to obtain

$$
\rho^2\|w-gx\|^2+\|(\rho^2+g^2)u-\rho^2x-gw\|^2.
$$

The second term vanishes exactly at the displayed pulse. $\square$

For $X=\|x\|^2$, $Y=\|y\|^2$, $C=x^\top w$, a squared budget $c$ is attainable precisely when

$$
(X+B/\rho^2-c)g^2-2Cg+Y-\rho^2 c\le0.
$$

This follows by multiplying $R_\rho-c$ by the positive factor $\rho^2+g^2$. Thus unequal variances preserve the finite quadratic inversion, including isolated points or disconnected intervals. The deterministic statement requires no distributional assumptions.

## 11. A finite calibration record

Let $s^2=\sum_i(z_i-\bar z)^2/(n-1)$ and $\nu=n-1$. Denote the upper $\alpha$ critical value of the [F distribution](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3665.htm) by $F^*_{q,\nu}(\alpha)$.

**Theorem 9.** The set returned by Theorem 8 using

$$
c=q s^2 F^*_{q,\nu}(\alpha)
$$

covers the true pair $(d,g)$ with probability exactly $1-\alpha$ for every pulse, scale and calibration mean under the stated model.

**Proof.** Evaluate at the fixed true pair. The $m$ entries of $w-gx$ are independent centered Gaussian differences of variance $\sigma^2(\rho^2+g^2)$. The remaining $q-m$ repeat samples consist solely of noise, independent of those differences. Their squared norm is $B$. Dividing by the corresponding variances gives $R_\rho/\sigma^2\sim\chi_q^2$.

Rotate the calibration vector so its first axis is the normalized constant vector. Subtracting the mean annihilates exactly that axis. The remaining $\nu$ coordinates are independent centered Gaussians with variance $\sigma^2$. Consequently $\nu s^2/\sigma^2\sim\chi_\nu^2$, independent of the first statistic. Their ratio after division by degrees of freedom is $R_\rho/(qs^2)\sim F_{q,\nu}$. Inverting the upper-tail test proves the claim. $\square$

Every candidate is tested, but coverage concerns the single **true** pair. There is no post-selection conditioning. Mapping accepted pairs through the decay-time function preserves at least this coverage. An empty set is a rejection and counts as a miss. The theorem does not imply a narrow set or a useful point estimate.

**Corollary.** Plugging $s^2$ into the known-scale procedure instead gives coverage

$$
\Pr\!\left(F_{q,\nu}\le \chi^*_{q}(\alpha)/q\right).
$$

For $q=32$ and $\alpha=0.05$ this is 69.50%, 84.79% and 92.09% for 9, 33 and 129 quiet samples. These are probabilities under the model, determined independently of the trial counts.

## 12. Numeric implementation and proof boundary

For even $q,\nu$, put $a=q/2$, $b=\nu/2$, $N=a+b-1$, and $z=qt/(qt+\nu)$. The [incomplete beta identity](https://dlmf.nist.gov/8.17#E5) gives

$$
\Pr(F_{q,\nu}>t)=\sum_{j=0}^{a-1}{N\choose j}z^j(1-z)^{N-j}.
$$

Differentiating the sum telescopes to $-N{N-1\choose a-1}z^{a-1}(1-z)^{b-1}$. Its endpoint values are 1 and 0, so bisection on $z$ is unambiguous. The implementation evaluates the terms in log space. The solver checks the square completion, polynomial and variance identities. The rational verifier checks the two sides of each numerical critical value at distance $10^{-10}$ by **exact arithmetic**. It does not certify general floating-point data, the Gaussian model or the distributional proof.

The implementation requires even $q$ and positive even $\nu$. For an even gap length the internal helper discards the last quiet sample before computing a centered variance. This rule depends only on acquisition geometry. An entirely constant calibration record is rejected because it has zero observed variance.

## 13. Replication and failure

The experiment has a 16-sample head, a 32-sample search block beginning at delay 32 and a uniformly sampled delay from 32 to 48. The four nonzero pulse entries are 1, −0.5, 0.2, −0.1 at indices 0, 3, 7, 12. Each trial draws a gain uniformly from 0.25 to 0.80, independent Gaussian noise with head standard deviation 0.08 and an external quiet record with mean 0.7. There are 2,048 trials per row, nine rows and 18,432 trials in all. All estimators within a row share each observation.

| Noise ratio | Quiet samples | Calibrated hits | Plug-in hits | Known-scale hits | Average surviving delays |
|---:|---:|---:|---:|---:|---:|
| 1 | 9 | 1,951 | 1,449 | 1,954 | 7.96 |
| 1 | 33 | 1,956 | 1,722 | 1,943 | 2.84 |
| 1 | 129 | 1,966 | 1,907 | 1,959 | 1.74 |
| 2 | 129 | 1,948 | 1,898 | 1,940 | 8.87 |

The mean delay count includes empty sets. At ratio 2 and 129 quiet samples, falsely imposing equal variances retains the true pair only **3 times in 2,048**. Accurate head calibration cannot identify an unknown repeat-channel variance. Real hardware may add colored noise, gain drift, clipping or multipath. This test does not cover those effects.

[Reproduce](../README.md) the study, inspect [all nine rows](../calibration.csv) and check the algebra against [dense numerical least squares](../test_calibration.py).
