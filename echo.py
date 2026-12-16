"""Real, positive, single-delay echoes. See docs/inference.md for the exact model."""

from dataclasses import dataclass
from functools import lru_cache
from math import copysign, exp, fsum, isfinite, lgamma, log, sqrt
from numbers import Integral

import numpy as np


def decay(d, g, fs):
    """Seconds to lose 60 dB along the line through repeat levels, including vector inputs."""
    g = np.asarray(g, dtype=float)
    if not np.all((g > 0) & (g < 1)) or not np.all(np.asarray(d) > 0) or not fs > 0:
        raise ValueError("Need 0 < gain < 1, positive delay and positive sampling rate")
    return -3 * (np.asarray(d) / fs) / np.log10(g)


def quadratic_set(a, b, c, lo, hi):
    """Closed intervals in [lo, hi] satisfying a*g**2+b*g+c <= 0.

    Scaled floating arithmetic, with near-zero discriminants snapped to zero.
    This is a numerical implementation, not directed interval arithmetic.
    """
    def clip(x, y):
        x, y = max(x, lo), min(y, hi)
        return [(x, y)] if x <= y else []

    if not all(map(isfinite, (a, b, c, lo, hi))) or lo > hi:
        raise ValueError("Invalid polynomial or range")
    full = [(lo, hi)]
    scale = max(abs(a), abs(b), abs(c))
    if scale == 0:
        return full
    a, b, c = a / scale, b / scale, c / scale
    if a == 0:
        if b == 0:
            return full if c <= 0 else []
        return clip(lo, -c/b) if b > 0 else clip(-c/b, hi)

    delta = b*b - 4*a*c
    if abs(delta) <= 1e-13 * (b*b + abs(4*a*c)):
        delta = 0
    if delta < 0:
        return full if a < 0 else []
    if delta == 0:
        v = -b/(2*a)
        return full if a < 0 else clip(v, v)
    q = -0.5 * (b + copysign(sqrt(delta), b))
    r, s = sorted((q/a, c/q))
    return clip(r, s) if a > 0 else clip(lo, r) + clip(s, hi)


@lru_cache(maxsize=128)
def chi2_even(df, alpha=0.05):
    """Upper-tail quantile by Poisson finite sum and bisection. Even df only."""
    if not isinstance(df, Integral) or df <= 0 or df % 2 or not 0 < alpha < 1:
        raise ValueError("Need positive even df and 0 < alpha < 1")
    lf = [lgamma(i + 1) for i in range(df // 2)]

    def upper(x):
        z = x / 2
        return fsum(exp(i * log(z) - f - z) for i, f in enumerate(lf))

    left, right = 0., float(df)
    while upper(right) > alpha:
        right *= 2
    for _ in range(70):
        mid = (left + right) / 2
        if upper(mid) > alpha:
            left = mid
        else:
            right = mid
    return right


@dataclass(frozen=True)
class Band:
    delay: int
    low: float
    high: float


def time_hull(bands, fs):
    """Smallest containing time interval or None if the model is rejected."""
    if not bands:
        return None
    d = np.array([v.delay for v in bands])
    lo = decay(d, [v.low for v in bands], fs)
    hi = decay(d, [v.high for v in bands], fs)
    return float(lo.min()), float(hi.max())


class EchoFit:
    """Profile an unknown pulse and an unknown integer delay.

    x contains m head samples. y is the contiguous block starting at d_min.
    Its length m + d_max - d_min implicitly specifies d_max.
    """

    def __init__(self, x, y, d_min, limits=(0.25, 0.8)):
        x, y = (np.asarray(a, dtype=float) for a in (x, y))
        if (x.ndim != 1 or y.ndim != 1 or len(x) == 0 or len(y) < len(x)
                or not np.isfinite(x).all() or not np.isfinite(y).all()):
            raise ValueError("Expected finite 1D data with 0 < len(x) <= len(y)")
        if not isinstance(d_min, Integral) or len(y) > d_min:
            raise ValueError("Require len(y) <= integer d_min to exclude second echoes")
        self.lo, self.hi = limits
        if not 0 < self.lo < self.hi < 1:
            raise ValueError("Need 0 < lo < hi < 1")
        self.start, self.q = int(d_min), len(y)
        self.xx, self.yy = float(x @ x), float(y @ y)
        prefix = np.r_[0., np.cumsum(y**2)]
        self.window = prefix[len(x):] - prefix[:-len(x)]
        self.cross = np.correlate(y, x, mode="valid")

    def scores(self, gains):
        """Profile squared residual per delay for scalar or broadcastable gains."""
        return self.yy - self.window + (
            self.window - 2*gains*self.cross + gains**2*self.xx
        ) / (1 + gains**2)

    def fit(self):
        """Joint least-squares fit. Prefer earliest numerical minimizer on a tie."""
        angle = 0.5 * np.arctan2(2*self.cross, self.xx-self.window)
        pos = np.clip(np.tan(angle), self.lo, self.hi)
        end = np.where(self.scores(self.lo) <= self.scores(self.hi), self.lo, self.hi)
        gains = np.where(self.cross > 0, pos, end)
        index = int(np.argmin(self.scores(gains)))
        return self.start + index, float(gains[index])

    def correlation_delay(self):
        return self.start + int(np.argmax(self.cross))

    def feasible(self, radius_sq):
        """All compatible (delay, gain) pairs for the joint squared-error budget."""
        if not isfinite(radius_sq) or radius_sq < 0:
            raise ValueError("Invalid squared radius")
        c = self.yy - radius_sq
        out = []
        for i, (w, t) in enumerate(zip(self.window, self.cross)):
            bands = quadratic_set(self.xx+c-w, -2*t, c, self.lo, self.hi)
            out.extend(Band(self.start+i, float(l), float(h)) for l, h in bands)
        return out

    def confidence(self, sigma, alpha=0.05):
        """Invert fixed-pair Gaussian tests. Requires known equal noise and even q."""
        if not isfinite(sigma) or sigma <= 0:
            raise ValueError("Need a positive noise standard deviation")
        return self.feasible(sigma**2 * chi2_even(self.q, alpha))
