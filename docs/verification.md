# What the machine actually checked

[Overview](../README.md) · [Verifier](../verify.py) · [Numerical tests](../test_echo.py)

## Solver obligations

The verifier introduces symbolic variables over mathematical reals and integers, adds the assumptions and the negation of each claim, and requires **unsatisfiable**. A timeout, unknown answer or counterexample fails the run. The formulas have no floating coefficients. The engine is Z3 4.13.4 using quantifier-free arithmetic. The checks establish the listed local implications conditional on the solver and on correct translation.

| IDs | Algebra checked | Where the human proof takes over |
|---|---|---|
| 01–03 | Two endpoint distances, midpoint error and uniqueness | Pass to arbitrary target ranges using limits |
| 04 | Squared-sum bound after appending one nonnegative entry | Induction and convergence for infinite tails |
| 05–06 | Geometric sum step and the contraction inequality | Convergence of geometric series |
| 07–08 | Tap cancellation and disjoint scalar error intervals | Select the first nonzero tap and use a vector norm bound |
| 09–10 | Complete the square and certify attainment | Sum identities over pulse coordinates |
| 11–12 | Quadratic budget and derivative numerator | Positivity of denominator and rules of differentiation |
| 13–15 | Global stationary comparison and sign | Constrained endpoint handling and angle choice |
| 16 | Orthogonality up to scale | Distribution of independent Gaussian combinations |
| 17–19 | Pulse support, observation horizon and shift cancellation | Translate indexing conventions into delay recovery |
| 20–22 | Weighted projection, unequal variance budget polynomial and scaled rotation | Construct the F pivot from independent Gaussian samples |

The [calibration extension](calibration.md) checks three more constants. At degrees of freedom (32, 8), (32, 32) and (32, 128), the upper 5% quantiles are approximately 3.070326, 1.804482 and 1.534095. The program converts the full floating result to a rational, evaluates exact binomial sums at that value ±10⁻¹⁰ and requires them to bracket 1/20. Monotonicity gives the enclosure.

The decision proof for adaptive sampling, the probability arguments, convergence, calculus and all real-world modeling judgments are written proofs. This is a partial mechanization. No proof assistant has checked the full manuscript or floating-point implementation.

## Decimal enclosures with integer arithmetic

For rational $x\ge1$ use $z=(x-1)/(x+1)$. Integrate the geometric series for $2/(1-z^2)$ from zero to $z$. Its antiderivative there is $\ln((1+z)/(1-z))=\ln x$. For any positive term count $M$,

$$
L=2\sum_{j=0}^{M-1}\frac{z^{2j+1}}{2j+1},\qquad
L\le\ln x\le L+\frac{2z^{2M+1}}{(2M+1)(1-z^2)}.
$$

The tail bound follows by replacing every remaining denominator with $2M+1$ and summing the resulting geometric series. The script evaluates the bounds at $10$, $4$ and $5/4$ with 140 terms using Python fractions. To divide positive intervals, use the lower numerator over the upper denominator for a lower bound and the reverse for an upper bound. Subtraction pairs opposite endpoints. The script checks that the resulting intervals are inside four specified decimal bins of width $10^{-14}$ s. The derivation of the inequality remains a written proof.

## Numerical audit

The test suite exercises the noiseless threshold, calibrated sample selection, tangent and disconnected solutions, direct matrix least squares, independent grids for the optimizer and sets, degenerate pulse, Gaussian quantiles, a fixed-seed coverage check and CSV aggregation. Floating cancellation near double roots can make an interval appear or disappear. The code snaps discriminants very close to zero relative to their components. Rescale extreme-amplitude data before use. A formal enclosure of every floating-point output would require directed arithmetic.

## Reproducibility boundary

The checked results were generated on Python 3.12.14, NumPy 2.3.5 and z3-solver 4.13.4.0. Last-place differences can arise from platform math, BLAS and text newline conventions. Test the aggregate values with numerical tolerances. Review the [Z3 arithmetic guide](https://microsoft.github.io/z3guide/docs/theories/Arithmetic/) for the distinction between symbolic arithmetic and machine numbers.
