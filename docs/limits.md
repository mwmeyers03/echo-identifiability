# Which echoes are identifiable?

[Overview](../README.md) · [Unknown delay](inference.md) · [Proof audit](verification.md)

**Question.** You can measure the beginning of a causal impulse response. Which claims about its future follow from those measurements alone? Which extra samples would help most?

All signals here are real discrete sequences. A prefix of length $N$ contains indices $0$ through $N-1$. Zero extension applies outside the indicated support. Time is in seconds at a known sample rate $f_s$. We use scalar absolute loss.

## 1 · A decision rule

For any observation $z$, let $F_z$ be all admissible systems and noises producing $z$. Suppose the real target $\tau$ on $F_z$ has nonempty, bounded range with infimum $L$ and supremum $U$.

**Theorem 1.** The unique deterministic decision minimizing worst-case error at $z$ is $(L+U)/2$. Its error is $(U-L)/2$. This holds for a disconnected range.

**Proof.** For any decision $t$, the supremum of $|t-\tau|$ equals the larger of $|t-L|$ and $|t-U|$. The upper bound holds by containment. Approaching each extreme along a sequence of admissible values gives the reverse bound by continuity. The larger distance equals $(U-L)/2+|t-(L+U)/2|$. For randomized decisions with expected absolute error, the expected distances to the two extremes sum to at least $U-L$ by the triangle inequality, so randomization cannot lower the value. $\square$

The global deterministic minimax error is the supremum of the conditional radii because the pointwise rule simultaneously attains all the bounds. An empty feasible set rejects the model.

## 2 · Stability

Assume $\|h\|_1\le A$. Write $b$ for the measured prefix and $B=A-\|b\|_1$. A negative $B$ contradicts the premise.

**Theorem 2.** For $B\ge0$, the exact feasible range of unseen energy $\sum_{n\ge N}|h[n]|^2$ is $[0,B^2]$. Its minimax radius is $B^2/2$.

**Proof.** Every finite partial energy is bounded by the square of the partial absolute sum because all cross terms are nonnegative. Pass to the limit. Conversely, place one unseen tap of size $\sqrt E$ at any $n\ge N$ for each $E\in[0,B^2]$. Apply Theorem 1. $\square$

For $B>0$ even fixing positive tail energy leaves its arrival time arbitrarily late. Absolute summability without a common bound $A$ permits unbounded unseen energy. Requiring known finite support and observing the whole support removes this ambiguity.

## 3 · A sharp observation threshold

Choose a nonzero pulse $b$ supported in $[0,m-1]$, integer delay $d\ge m$ and gain $0<a\le g\le u<1$. Fix $c=(1-u)/\|b\|_1$ and define

$$
h_g[n]=c\sum_{k=0}^{\infty}g^k b[n-kd].
$$

This is a [feedback comb](https://www.dsprelated.com/freebooks/pasp/Feedback_Comb_Filters.html) driven by a finite pulse. Support intervals are disjoint because $d\ge m$. Geometric summation gives $\|h_g\|_1=c\|b\|_1/(1-g)\le1$. The convolution output of any bounded input is bounded by its peak amplitude. The response has finite energy $c^2\|b\|_2^2/(1-g^2)$. The common scale matters because per-response normalization can leak the gain into the prefix.

Define $T$ by the line through repeat levels in dB relative to the first. After $k$ periods the level is $20k\log_{10}g$. Solving for a 60 dB drop gives

$$
T(d,g)=\frac{-3d}{f_s\log_{10}g}.
$$

A discrete threshold crossing rounds up to an integer number of periods. Neither quantity is asserted to equal reverberation time in a diffuse room. Energy after $K$ complete blocks is $c^2\|b\|_2^2 g^{2K}/(1-g^2)$. The ambiguity affects physically distinct tails even without the envelope definition.

**Theorem 3.** Let $j$ be the first nonzero index of $b$. With known $d$ and a fixed common pulse, the exact noiseless minimax error for $T$ is

$$
R_N=
\begin{cases}
(T(d,u)-T(d,a))/2 & N\le d+j,\\
0 & N>d+j.
\end{cases}
$$

**Proof.** Before $d+j$ all samples are independent of $g$. At index $d+j$ the response equals $g h_g[j]$ with nonzero denominator. The ratio identifies $g$ without prior knowledge of $b$. The first case follows by monotonicity of $T$ and Theorem 1. $\square$

A common additive noise law on identical observed prefixes leaves their distributions identical. The same lower bound holds for worst-case expected error by the two-point argument. It need not hold if wall absorption or other system information is separately measured.

**Numerical certificate.** For $f_s=16000$, $m=800$, $d=960$, $a=0.25$, $u=0.8$, a 50 ms head is identical for all gains. Endpoint times are 0.29897352853986… and 1.85739320853291… s. The unique midpoint is 1.07818336853638… s and its worst error is 0.77920983999652… s. [Exact fractions](../verify.py) verify each displayed truncation. Allowing gains to approach one while keeping the pulse scale fixed gives arbitrarily large $T$. This last example drops the uniform norm requirement.

## 4 · Optimal sampling under an energy budget

Now the direct pulse $x=cb$ and delay are calibrated. Measure selected first-repeat entries $z=g x_S+e$ with $\|e\|_2\le\epsilon$. Write $A_S=\|x_S\|_2$.

**Theorem 4.** For $A_S>0$ let $\delta=\min(u-a,2\epsilon/A_S)$, otherwise $\delta=u-a$. When $a\ge e^{-2}$ the exact global minimax absolute error is

$$
R(S)=\frac{T(d,u)-T(d,u-\delta)}{2}.
$$

Measuring the $k$ largest absolute pulse entries is optimal among all fixed subsets of size $k$. It remains minimax if an adaptive deterministic policy can choose the next distinct entry using previous readings under the same total noise budget.

**Proof for a fixed set.** Two gains $v,w$ can produce a common observation exactly when $|v-w|A_S\le2\epsilon$. Necessity follows by subtracting the two noise vectors. Sufficiency follows by taking the midpoint of the noiseless observations. The largest separation in gain is $\delta$. For fixed $d$, write $T=C/(-\ln g)$ with $C=3d\ln(10)/f_s$. Then

$$
T'=\frac{C}{g(-\ln g)^2},\qquad
T''=\frac{C(2+\ln g)}{g^2(-\ln g)^3}.
$$

By convexity the largest time separation for a given gain separation occurs at the upper endpoint. Apply Theorem 1 to this pair. Maximizing $A_S^2=\sum_{i\in S}x_i^2$ minimizes the bound. Exchanging any smaller selected square for a larger omitted one increases that sum. $\square$

**Proof for adaptive policies.** Let $A_*$ be the norm of the largest $k$ entries and $\delta_*$ the corresponding spacing. Run the policy on replies $(u-\delta_*/2)x_i$ at each requested index $i$. It must follow the same path under both gains $u$ and $u-\delta_*$. Realize these replies by opposite noises of magnitude $\delta_*|x_i|/2$ on the selected entries and zero elsewhere. Each noise norm is at most $\delta_* A_*/2\le\epsilon$. The policy cannot distinguish this pair. The fixed top-$k$ policy attains the resulting lower bound. $\square$

**Constructing the estimator.** For $A_S>0$, let $p=x_S^\top z/A_S^2$. The squared residual is $\|z-px_S\|^2+A_S^2(g-p)^2$ by orthogonality. Subtract the first term from $\epsilon^2$. A negative remainder rejects the model. Otherwise the feasible interval is centered at $p$ with radius equal to the square root of the remainder divided by $A_S$, intersected with the gain limits. Transform endpoints into time before averaging. When $A_S=0$, the observation tests only $\|z\|\le\epsilon$.

The formula for the worst pair uses the lower gain restriction. For wider gain ranges the top-$k$ design remains optimal by nesting of the admissible pair sets. Independent random noise, per-sample error budgets and unknown arrival times define different design problems.

[Continue to noisy unknown delays →](inference.md)
