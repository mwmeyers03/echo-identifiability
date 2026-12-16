import csv
import itertools
from math import log
from pathlib import Path
import unittest

import numpy as np
from echo import Band, EchoFit, chi2_even, decay, quadratic_set, time_hull
import known_delay as kd


class Threshold(unittest.TestCase):
    def test_identity_and_threshold(self):
        for j in (0, 29, 799):
            b = np.zeros(800)
            b[j] = 1.
            low, high = kd.tail(b, kd.LO), kd.tail(b, kd.HI)
            self.assertEqual(np.flatnonzero(low != high)[0], kd.D+j)
            self.assertAlmostEqual(np.abs(high).sum(), 1., places=9)

    def test_radius(self):
        dt = decay(960, .8, 16000)-decay(960, .25, 16000)
        self.assertAlmostEqual(dt/2, .7792098399965242)

    def test_design(self):
        pulse = np.array([4., .2, -2., 3., .7])
        def err(subset):
            norm = np.linalg.norm(pulse[list(subset)])
            delta = min(.55, .2 / norm)
            gains = np.linspace(.25, .8-delta, 50)
            diffs = decay(960, gains+delta, 16000)-decay(960, gains, 16000)
            self.assertAlmostEqual(max(diffs), diffs[-1])
            return diffs[-1]/2
        self.assertEqual(min(itertools.combinations(range(5), 2), key=err), (0, 3))

    def test_tls(self):
        x = kd.head()
        for g in np.linspace(.25,.8,60):
            self.assertAlmostEqual(kd.fit(x, x*g), g)

    def test_bad_gain(self):
        for g in [0, 1, -.2, 2]:
            with self.assertRaises(ValueError):
                decay(2, g, 10)


class Quadratics(unittest.TestCase):
    def test_linear_and_flat(self):
        self.assertEqual(quadratic_set(0,1,-.4,0,1), [(0,.4)])
        self.assertEqual(quadratic_set(0,-1,.4,0,1), [(.4,1)])
        self.assertEqual(quadratic_set(0,0,1,0,1), [])
        self.assertEqual(quadratic_set(0,0,0,0,1), [(0,1)])

    def test_tangent(self):
        self.assertEqual(quadratic_set(4,-4,1,0,1), [(.5,.5)])
        self.assertEqual(quadratic_set(-4,4,-1,0,1), [(0,1)])

    def test_disconnected(self):
        bands = EchoFit([1],[-2],1).feasible(4.99)
        self.assertEqual(len(bands), 2)
        self.assertLess(bands[0].high, .5)
        self.assertGreater(bands[1].low, .5)

    def test_random_inequalities(self):
        g = np.linspace(-2,3,551)
        for a,b,c in np.random.default_rng(10).normal(size=(300,3)):
            ok = np.zeros(len(g), bool)
            for lo,hi in quadratic_set(a,b,c,-2,3):
                ok |= (lo <= g) & (g <= hi)
            np.testing.assert_array_equal(ok, a*g**2+b*g+c <= 0)


class Profile(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(321)

    def test_noiseless(self):
        for d in range(12, 17):
            p = np.r_[0., 0., self.rng.normal(size=6)]
            y = np.zeros(12)
            y[d-12:d-4] = p*.52
            model = EchoFit(p, y, 12)
            fit, gain = model.fit()
            self.assertEqual(fit, d)
            self.assertAlmostEqual(gain, .52)
            self.assertEqual(len(model.feasible(1e-10)), 1)

    def test_direct_projection(self):
        for _ in range(50):
            x,y = self.rng.normal(size=5), self.rng.normal(size=8)
            model = EchoFit(x,y,10)
            g = self.rng.uniform(.25,.8)
            for j in range(4):
                A = np.vstack([np.eye(5),g*np.eye(8)[:,j:j+5]])
                residual = np.linalg.lstsq(A,np.r_[x,y],rcond=None)[1][0]
                self.assertAlmostEqual(model.scores(g)[j],residual)

    def test_fit_beats_grid(self):
        for _ in range(80):
            model = EchoFit(self.rng.normal(size=5), self.rng.normal(size=8),10)
            d,g = model.fit()
            best = np.min(model.scores(np.linspace(.25,.8,2001)[:,None]))
            self.assertLessEqual(model.scores(g)[d-10],best+1e-12)

    def test_budget_equivalence(self):
        for _ in range(60):
            model = EchoFit(self.rng.normal(size=5), self.rng.normal(size=8),10)
            r = self.rng.uniform(0,20)
            bands = model.feasible(r)
            for g in np.linspace(.25,.8,41):
                for i, score in enumerate(model.scores(g)):
                    ok = any(b.delay==10+i and b.low<=g<=b.high for b in bands)
                    self.assertEqual(ok, score<=r)

    def test_zero_pulse(self):
        self.assertEqual(EchoFit([0,0],[0,0,0],4).feasible(0),
                         [Band(4,.25,.8), Band(5,.25,.8)])

    def test_hull(self):
        bands = [Band(5,.4,.8),Band(7,.25,.3)]
        self.assertIsNone(time_hull([],10))
        self.assertEqual(time_hull(bands,10),(decay(7,.25,10),decay(5,.8,10)))

    def test_quantile(self):
        self.assertAlmostEqual(chi2_even(2), -2*log(.05))
        self.assertAlmostEqual(chi2_even(10), 18.307038053275146)

    def test_invalid(self):
        for x,y,d in [([],[],1), ([1,2],[2],2), ([1],[1,2],1), ([1],[np.nan],2)]:
            with self.assertRaises(ValueError):
                EchoFit(x,y,d)
        with self.assertRaises(ValueError):
            chi2_even(3)
        with self.assertRaises(ValueError):
            EchoFit([1,2],[1,2],2).confidence(0)

    def test_coverage_smoke(self):
        cases = 2000
        hits = 0
        for _ in range(cases):
            x0 = self.rng.normal(size=6)
            y0 = np.r_[0.,x0*.51,0.]
            m = EchoFit(x0+self.rng.normal(size=6), y0+self.rng.normal(size=8),8)
            hits += any(b.delay==9 and b.low<=.51<=b.high for b in m.confidence(1.))
        self.assertTrue(.92 < hits/cases < .98)


class Archive(unittest.TestCase):
    def test_aggregates(self):
        root = Path(__file__).parent
        with (root/'trials.csv').open() as f, (root/'sweep.csv').open() as s:
            rows = csv.DictReader(f)
            count = 0
            for group in csv.DictReader(s):
                a = [next(rows) for _ in range(512)]
                count += len(a)
                self.assertTrue(all(r['pulse']==group['pulse'] and r['snr_db']==group['snr_db'] for r in a))
                for key, pred in [('exact_delay', lambda r:r['d']==r['fitted_d']),
                                  ('joint_coverage',lambda r:r['covered']=='1'),
                                  ('empty',lambda r:r['delays']=='0')]:
                    self.assertAlmostEqual(sum(map(pred,a))/512,float(group[key]),delta=1e-6)
                self.assertAlmostEqual(np.mean([float(r['error_ms']) for r in a]),float(group['mae_ms']),delta=1e-6)
            self.assertEqual(count,14336)
            self.assertIsNone(next(rows,None))


if __name__ == '__main__':
    unittest.main()
