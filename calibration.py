"""Joint delay/gain inference with a separate noise record. See docs/calibration.md."""

from functools import lru_cache
from math import exp, fsum, isfinite, lgamma, log, log1p
from numbers import Integral

import numpy as np

from echo import Band, EchoFit, quadratic_set


@lru_cache(maxsize=128)
def f_upper(q, nu, alpha=0.05):
    """Quantile with upper tail alpha for F(q,nu) with even degrees of freedom.

    The finite binomial sum avoids an extra runtime dependency. Only typical
    confidence levels are supported. Values returned here are floating estimates.
    """
    if not all(isinstance(n, Integral) and n > 0 and n % 2 == 0 for n in (q, nu)):
        raise ValueError("Need positive even degrees of freedom")
    if not 1e-10 <= alpha <= 1 - 1e-10:
        raise ValueError("Tail probability out of supported range")
    a, b = int(q // 2), int(nu // 2)
    n = a + b - 1
    coeff = [lgamma(n+1)-lgamma(j+1)-lgamma(n-j+1) for j in range(a)]

    def tail(z):
        p, r = log(z), log1p(-z)
        return fsum(exp(c+j*p+(n-j)*r) for j, c in enumerate(coeff))

    lo, hi = 0., 1.
    for _ in range(60):
        z = (lo + hi)/2
        if z in (lo, hi):
            break
        if tail(z) > alpha:
            lo = z
        else:
            hi = z
    return nu*hi/(q*(1-hi))


def radius(q, quiet, alpha=0.05):
    """Squared residual threshold from independent head-channel calibration."""
    data = np.asarray(quiet, dtype=float)
    if data.ndim != 1 or data.size < 3 or not np.isfinite(data).all():
        raise ValueError("Supply a finite quiet record of odd length >= 3")
    variance = float(data.var(ddof=1))
    if not isfinite(variance) or variance <= 0:
        raise ValueError("Calibration must have positive finite variance")
    return variance*q*f_upper(q, data.size-1, alpha)


def weighted_set(model, budget, ratio=1.):
    """All candidate pairs for ||e||² + ||f||² / ratio² <= budget.

    The ratio is the repeat-to-head noise standard deviation ratio.
    Coordinates in model.y outside the proposed echo count in the budget.
    """
    if not isfinite(budget) or budget < 0 or not isfinite(ratio) or ratio <= 0:
        raise ValueError("Check budget and standard deviation ratio")
    r2 = ratio*ratio
    if not isfinite(r2) or r2 == 0:
        raise ValueError("Unrepresentable squared ratio")
    out = []
    for i, (w, t) in enumerate(zip(model.window, model.cross)):
        a = model.xx + (model.yy-w)/r2 - budget
        c = model.yy - r2*budget
        intervals = quadratic_set(a, -2*t, c, model.lo, model.hi)
        out.extend(Band(model.start+i, float(l), float(h)) for l,h in intervals)
    return out


def calibrated_set(model, quiet, ratio=1., alpha=.05):
    """Invert fixed-pair F tests accounting for noise estimated outside the signal."""
    return weighted_set(model, radius(model.q, quiet, alpha), ratio)


def from_record(samples, m, d_min, d_max, ratio=1., alpha=.05, limits=(.25,.8)):
    """Use the guaranteed signal-free gap [m,d_min) for variance calibration.

    The gap must share the head noise variance. Drop its final sample if
    necessary to leave even degrees of freedom after fitting the gap mean.
    """
    if not all(isinstance(k, Integral) for k in (m,d_min,d_max)):
        raise ValueError("Use integer pulse length and delay bounds")
    record = np.asarray(samples, dtype=float)
    if (not 0 < m <= d_min <= d_max or record.ndim != 1
            or len(record) < d_max + m or d_min-m < 3):
        raise ValueError("Need a full record and at least three gap samples")
    gap = record[m:d_min]
    if len(gap) % 2 == 0:
        gap = gap[:-1]
    model = EchoFit(record[:m], record[d_min:d_max+m], d_min, limits)
    return calibrated_set(model, gap, ratio, alpha)
