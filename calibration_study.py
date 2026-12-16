"""Independent synthetic replications. Every method sees the same observations."""
import csv
from pathlib import Path

import numpy as np

from calibration import calibrated_set, weighted_set
from echo import EchoFit, chi2_even


def experiment(repeats=2048, seed=29173):
    rng = np.random.default_rng(seed)
    m, q, start, sigma = 16, 32, 32, .08
    head = np.zeros(m)
    head[[0,3,7,12]] = [1.,-.5,.2,-.1]
    for ratio in (.5, 1., 2.):
        for count in (9, 33, 129):
            hit = plug = best = wrong = empty = delays = 0
            for _ in range(repeats):
                i = int(rng.integers(q-m+1))
                g = rng.uniform(.25,.8)
                x = head + rng.normal(0,sigma,m)
                y = rng.normal(0,ratio*sigma,q)
                y[i:i+m] += g*head
                quiet = .7 + rng.normal(0,sigma,count)
                model = EchoFit(x, y, start)

                def includes(bands):
                    return any(b.delay == start+i and b.low <= g <= b.high for b in bands)

                bands = calibrated_set(model,quiet,ratio)
                hit += includes(bands)
                plug += includes(weighted_set(model,quiet.var(ddof=1)*chi2_even(q),ratio))
                best += includes(weighted_set(model,sigma**2*chi2_even(q),ratio))
                wrong += includes(calibrated_set(model,quiet,1.))
                empty += not bands
                delays += len({b.delay for b in bands})

            yield dict(ratio=ratio,quiet_samples=count,trials=repeats,calibrated_hits=hit,
                       plug_in_hits=plug,known_scale_hits=best,assumed_equal_hits=wrong,
                       empty=empty,distinct_delays_total=delays)


if __name__ == "__main__":
    path = Path(__file__).with_name("calibration.csv")
    with path.open("w",newline="") as f:
        rows=list(experiment())
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
