"""Unknown-delay run and a deliberately misspecified two-arrival stress test."""

import csv
from pathlib import Path
import numpy as np
from echo import EchoFit, decay, time_hull

M, FIRST, LAST, FS = 160, 192, 224, 3200
Q = M + LAST - FIRST
N = 512
ROOT = Path(__file__).resolve().parent
SEED = 770391


def pulse(kind, rng):
    t = np.arange(M)
    if kind == "tone":
        a = np.sin(2*np.pi*(.067*t + rng.random())) * np.hanning(M)
    elif kind == "click":
        a = np.eye(1, M).ravel()
    else:
        a = rng.standard_normal(M) * np.exp(-t/64)
    return a / np.sqrt(np.mean(a*a))


def trial(kind, snr, rng):
    x = pulse(kind, rng)
    d = int(rng.integers(FIRST, LAST+1))
    g = rng.uniform(.25, .8)
    y = np.zeros(Q)
    j = d - FIRST
    y[j:j+M] = g*x
    if kind == "two arrivals":
        k = j+16 if j < 16 else j-16
        y[k:k+M] += .35*x
    sigma = 10**(-snr/20)
    model = EchoFit(x+sigma*rng.standard_normal(M), y+sigma*rng.standard_normal(Q), FIRST)
    fit_d, fit_g = model.fit()
    bands = model.confidence(sigma)
    hull = time_hull(bands, FS)
    t = decay(d, g, FS)
    ok = any(b.delay == d and b.low <= g <= b.high for b in bands)
    return (d, g, fit_d, fit_g, model.correlation_delay(), ok,
            len({b.delay for b in bands}), (hull[1]-hull[0])*1000 if hull else np.nan,
            abs(decay(fit_d, fit_g, FS) - t)*1000, t*1000,
            hull[0]*1000 if hull else np.nan, hull[1]*1000 if hull else np.nan)


def run():
    rng = np.random.default_rng(SEED)
    with (ROOT/'sweep.csv').open('w', newline='') as summary, (ROOT/'trials.csv').open('w', newline='') as detail:
        rows, raw = csv.writer(summary), csv.writer(detail)
        rows.writerow('pulse snr_db n exact_delay correlation_delay joint_coverage empty unique_delay median_width_ms mae_ms p95_ms'.split())
        raw.writerow('pulse snr_db trial d g fitted_d fitted_g correlation_d covered delays width_ms error_ms true_ms low_ms high_ms'.split())
        for kind in ['click', 'broadband', 'tone', 'two arrivals']:
            for snr in [-10, -5, 0, 5, 10, 20, 30]:
                a = np.array([trial(kind, snr, rng) for _ in range(N)])
                for i, line in enumerate(a):
                    raw.writerow([kind, snr, i] + [format(v, '.12g') if np.isfinite(v) else '' for v in line])
                d, _, f, _, r, ok, count, width, err = a.T[:9]
                values = [np.mean(f==d), np.mean(r==d), ok.mean(), np.mean(count==0), np.mean(count==1),
                          np.nanmedian(width) if np.isfinite(width).any() else np.nan, err.mean(), np.quantile(err,.95)]
                rows.writerow([kind, snr, N]+[format(v,'.6f') if np.isfinite(v) else '' for v in values])
                print(kind, snr, np.round(values, 3))


if __name__ == "__main__":
    run()
