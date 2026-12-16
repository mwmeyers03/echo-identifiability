"""Identical heads, different tails. Standalone demonstration. Python 3 and NumPy.
Run python known_delay.py
The synthetic 50 ms template is generated here. No archived model data required.
"""
import csv
from pathlib import Path
import numpy as np

FS = 16000
N, D = 800, 960                  # 50 ms head and 60 ms round trip
LO, HI = 0.25, 0.80
SEED, TRIALS = 20261215, 512

def head():
    # Small deterministic tapped response. Shared by the listening demo.
    state = 123
    b = np.zeros(N)
    for i in range(N):
        state = (state * 16807) % 2147483647
        b[i] = (state / 2147483647 - 0.5) * np.exp(-i/210) * .28
    b[0], b[121], b[275] = 1, -.5, .24
    return b

def tail(b,g,periods=100):
    c = (1-HI) / np.linalg.norm(b,ord=1)
    x = np.zeros(D*periods)
    for i in range(periods):
        x[i*D:i*D+len(b)] = c*b*g**i
    return x

def decay(g):
    return -3*(D/FS)/np.log10(g)

def fit(x,y):
    xx, yy, xy = [t.sum(axis=-1) for t in (x*x,y*y,x*y)]
    # Dominant right singular vector of the two-column data matrix.
    angle = 0.5*np.arctan2(2*xy,xx-yy)
    # Positive gains only. With negative correlation use the better endpoint.
    a = np.clip(np.tan(angle),LO,HI)
    def score(v):
        return (xx+2*v*xy+v*v*yy)/(1+v*v)
    return np.where(xy>0,a,np.where(score(LO)>score(HI),LO,HI))

def test():
    b = head()
    h0,h1 = tail(b,LO),tail(b,HI)
    m = (decay(LO)+decay(HI))/2
    bound = (decay(HI)-decay(LO))/2
    assert np.array_equal(h0[:D],h1[:D])
    assert np.argmax(h0!=h1)==D
    assert np.abs(h1).sum()<=1+1e-12
    print('Endpoint decay in seconds',decay(LO),decay(HI))
    print('Head-only minimax estimate and absolute error',m,bound)
    rng=np.random.default_rng(SEED)
    # One experiment per gain. White noise has the same variance in both blocks.
    gains=np.round(np.linspace(LO,HI,12),2)
    rows=[]
    for snr in (-10,-5,0,5,10,20,30):
        for g in gains:
            h=tail(b,g)
            x0,y0=h[:N],h[D:D+N]
            assert abs(fit(x0,y0)-g)<1e-12
            sigma=np.sqrt(np.mean(x0**2))*10.0**(-snr/20)
            x=x0+sigma*rng.normal(size=(TRIALS,N))
            y=y0+sigma*rng.normal(size=(TRIALS,N))
            tls=fit(x,y)
            ols=np.clip((x*y).sum(axis=1)/(x*x).sum(axis=1),LO,HI)
            T=decay(g)
            rows.append([snr,g,T,abs(T-m),np.mean(abs(T-decay(ols))),
                         np.mean(abs(T-decay(tls))),np.quantile(abs(T-decay(tls)),.95)])
        r=np.asarray(rows[-len(gains):])
        print('SNR %3d dB | mean absolute error (s), midpoint / OLS / TLS' % snr, r[:,3:6].mean(0).round(6))
    out=Path(__file__).with_name('benchmark.csv')
    with out.open('w',newline='') as handle:
        w=csv.writer(handle)
        w.writerow(('head_snr_db','gain','decay_s','midpoint_abs_error_s','ols_mae_s','tls_mae_s','tls_p95_s'))
        w.writerows(rows)
    print(len(rows)*TRIALS,'trials. Output:', out)
if __name__=='__main__':
    test()
