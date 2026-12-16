# Recovering an unknown delay and gain

[Limits and optimal design](limits.md) · [Experiments](experiments.md) · [Implementation](../echo.py)

We now observe a noisy direct pulse and a noisy block that contains its first repeat. Both the clean pulse and delay are unknown. The profile calculation below leads to three distinct outputs.

* A least-squares point estimate of delay and gain.
* Every pair compatible with a specified energy budget.
* A joint frequentist confidence set when white noise has known variance.

These outputs answer different questions. A precise-looking point estimate can coexist with an empty confidence set.

## 5 · The observation model

Let $m$ be the direct pulse length and $D\le d\le H$ an unknown integer delay. Require $q=m+H-D\le D$. Let $S_d$ place a length-$m$ vector in a zero vector of length $q$, starting at offset $d-D$. Thus $S_d^\top S_d=I$. The observed blocks are

$$
x=p+e,\qquad y=gS_dp+f.
$$

Here $p\in\mathbb R^m$ is unrestricted, $g\in[a,u]\subset(0,1)$, $x$ contains indices $[0,m)$, and $y$ covers $[D,H+m)$. The gap is unused. Since $H+m\le2D$, no second repeat can enter either block. This model does not impose a unit norm bound. The gain still corresponds to a stable echo train.

**Noiseless recovery.** For $p\ne0$, let $j$ be the first nonzero head index. The first nonzero index in the second block is $d-D+j$. Subtract $j$ and add $D$ to recover $d$. Divide that entry by $x_j$ to get $g$. The zero pulse makes every pair observationally identical. Including it keeps the nuisance space closed and preserves the exact projection formula.

## 6 · Eliminate the unknown waveform

Let $w_d=S_d^\top y$ and $B_d=\|y\|^2-\|w_d\|^2\ge0$. All norms here are Euclidean. For fixed $d,g$ the residual for a trial pulse $p$ is

$$
J(p)=B_d+\|x-p\|^2+\|w_d-gp\|^2.
$$

**Theorem 5.** The unique minimizer and its value are

$$
\widehat p=\frac{x+gw_d}{1+g^2},\qquad
R_d(g)=B_d+\frac{\|w_d-gx\|^2}{1+g^2}.
$$

**Proof.** Expand both sides of

$$
(1+g^2)(J(p)-B_d)=\|w_d-gx\|^2+\|(1+g^2)p-x-gw_d\|^2.
$$

The last square vanishes exactly at the asserted minimizer. [SMT obligations 09–10](verification.md) check the scalar identity and equality case, which sum over coordinates. $\square$

The off-window term $B_d$ matters. Dropping it lets a proposed window hide observed energy by moving away from a strong arrival.

### Point estimate

Write $X=\|x\|^2$, $Y=\|y\|^2$, $W=\|w_d\|^2$, $C=x^\top w_d$. Differentiation gives

$$
R'_d(g)=\frac{2(Cg^2+(X-W)g-C)}{(1+g^2)^2}.
$$

For $C>0$ the roots have product $-1$. The derivative changes from negative to positive at the unique positive root. Equivalently maximize the energy projected onto the line of slope $g$. Setting $g=\tan\theta$ gives projected energy $X\cos^2\theta+2C\sin\theta\cos\theta+W\sin^2\theta$. Its double-angle terms are proportional to $(X-W)\cos(2\theta)+2C\sin(2\theta)$, maximized at

$$
\theta=\tfrac12\operatorname{atan2}(2C,X-W).
$$

Clip $\tan\theta$ to the permitted interval. For $C<0$ the positive stationary point is a maximum of the residual, so compare the endpoints. For $C=0$ the derivative has constant sign or is zero, so the same comparison works. Minimize the resulting values over the finite delay grid. This is joint least squares in the two noisy blocks and the unknown pulse. It is a profile maximum likelihood estimate for independent Gaussian errors with equal variance. See [Markovsky and Van Huffel](https://doi.org/10.1016/j.sigpro.2007.04.004) for general total least squares.

### All compatible pairs

**Theorem 6.** Under the deterministic budget $\|e\|^2+\|f\|^2\le r^2$, the exact feasible set consists of all permitted pairs satisfying

$$
(X+Y-W-r^2)g^2-2Cg+Y-r^2\le0.
$$

**Proof.** The minimum residual must be at most $r^2$. Conversely, the pulse in Theorem 5 attains the minimum, so taking the actual differences as errors constructs a witness for any pair passing the inequality. Multiply $R_d(g)-r^2$ by $1+g^2>0$ and collect terms. $\square$

Each delay yields at most two closed intervals after intersection with the allowed gains. For a quadratic with two distinct real roots take the inside for positive leading coefficient, the outside for negative. A repeated root yields a singleton or the entire range. No real root yields all or nothing. Zero leading coefficient leaves a linear or constant test. Use [Theorem 1](limits.md) on the smallest and largest endpoint times across all surviving intervals for the exact conditional deterministic minimax decision. The midpoint need not represent any feasible pair.

A concrete disconnected example has $m=q=D=1$, $x=1$, $y=-2$, $r^2=4.99$. The polynomial is $-3.99g^2+4g-0.99$, negative at 0.25 and 0.80 but positive at 0.5. A method that always returns a single gain interval must include invalid gains or lose valid ones.

## 7 · Gaussian uncertainty without selecting a delay first

Assume all $m+q$ error coordinates are independent $N(0,\sigma^2)$ with *known* $\sigma>0$. For each fixed candidate pair define a test using the upper $1-\alpha$ quantile of $\chi_q^2$.

**Theorem 7.** Setting $r^2=\sigma^2 F^{-1}_{\chi_q^2}(1-\alpha)$ in Theorem 6 gives a joint confidence set with exact coverage $1-\alpha$ for every fixed true $p,d,g$. Its image under $T$ and its enclosing time interval each cover the true time with probability at least $1-\alpha$.

**Proof.** At the true pair, $w_d-gx=S_d^\top f-ge$. Its $m$ entries divided by $\sigma\sqrt{1+g^2}$ are independent standard normals. The $q-m$ excluded entries of $y$ are independent noise, independent of those first $m$ combinations. Theorem 5 therefore gives $R_d(g)/\sigma^2$ as a sum of $q$ independent squared standard normals. The true pair is excluded precisely when that particular statistic exceeds the quantile, an event of probability $\alpha$. Inclusion of the pair implies inclusion of its time. $\square$

This is [test inversion](https://www.stat.berkeley.edu/~wfithian/courses/stat210a/lectures/lecture15-F21.pdf). Scanning delays requires no extra penalty for this coverage statement. We test inclusion of the true pair. We do **not** treat the minimum residual after searching as chi-squared, or infer a false inclusion rate for other pairs. Conditioning on nonempty sets also changes the interpretation.

For even $q=2k$, integration by parts on the chi-square density gives the survival function $e^{-z/2}\sum_{i=0}^{k-1}(z/2)^i/i!$. Each integration lowers the exponent by one until the exponential integral remains. The code inverts the monotone tail by bisection. The theorem also holds for odd $q$ with a suitable quantile implementation.

## 8 · Why uncertainty survives a correct delay

For known $d$, the first-order sensitivity of time to gain error is $3d\ln(10)/(f_sg(\ln g)^2)$. This diverges as $g$ approaches one. If both true and estimated gains are in $[a,u]$, the mean value theorem gives

$$
|\widehat T-T|\le\frac{3\ln 10}{f_s}\left[
\frac{|\widehat d-d|}{-\ln u}
+H\max_{v\in\{a,u\}}\frac{1}{v(\ln v)^2}|\widehat g-g|
\right].
$$

Split the difference into one change in delay and one in gain. The derivative multiplier decreases then increases by the second derivative in [Theorem 4](limits.md), so one of the endpoints attains its maximum. Delay success and time error should be reported separately.

Colored or unequal noise, estimating $\sigma$ on the same recording, pulse truncation, sub-sample delays and overlapping reflections all break premises of this derivation. The confidence sets can be very wide even under the model. An informative next comparison would invert a more powerful calibrated statistic and compare size at matched unconditional coverage.
