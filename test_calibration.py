"""Checks independent of the Monte Carlo code path."""
import csv
from math import isclose
from pathlib import Path
import unittest

import numpy as np

from echo import EchoFit
from calibration import calibrated_set, f_upper, from_record, radius, weighted_set


class Calibration(unittest.TestCase):
    def test_quantiles(self):
        for p in [.1,.01,.05]:
            self.assertAlmostEqual(f_upper(2,2,p),1/p-1)
            for a,b in [(2,16),(32,8),(64,32),(8,256)]:
                self.assertAlmostEqual(f_upper(a,b,p)*f_upper(b,a,1-p),1.,places=10)

    def test_equal_noise_budget_identity(self):
        rng=np.random.default_rng(6)
        model=EchoFit(rng.normal(size=6),rng.normal(size=16),16)
        for budget in np.linspace(0,40,31):
            a=model.feasible(budget)
            b=weighted_set(model,budget)
            self.assertEqual([v.delay for v in a],[v.delay for v in b])
            np.testing.assert_allclose([(v.low,v.high) for v in a],[(v.low,v.high) for v in b])

    def test_against_whitened_full_matrix(self):
        rng=np.random.default_rng(5)
        x,y=rng.normal(size=4),rng.normal(size=10)
        model=EchoFit(x,y,11)
        for ratio in (.25,1.,2.):
            data=np.r_[x,y/ratio]
            for gain in (.27,.5,.78):
                for i in range(7):
                    design=np.vstack((np.eye(4),np.pad(np.eye(4)*gain/ratio,((i,6-i),(0,0)))))
                    fit=np.linalg.lstsq(design,data,rcond=None)[0]
                    residual=data-design@fit
                    for bump in (-.0001,.0001):
                        bands=weighted_set(model,residual@residual+bump,ratio)
                        contains=any(b.delay==11+i and b.low<=gain<=b.high for b in bands)
                        self.assertEqual(contains,bump>0)

    def test_unknown_mean_scale(self):
        quiet=np.array([-.3,.4,.1,.8,-.2])
        self.assertAlmostEqual(radius(10,quiet),radius(10,quiet+71))
        self.assertAlmostEqual(radius(10,quiet)*4,radius(10,quiet*-2))

    def test_gap_calibration(self):
        x=np.array([1.,0.,-.25,0.])
        y=np.r_[0.,.5*x,0.]
        gap=np.array([.001,-.001,0.,.0002,.0001])
        record=np.r_[x,gap,y]
        bands=from_record(record,4,9,11)
        self.assertEqual(bands,calibrated_set(EchoFit(x,y,9),gap))
        self.assertTrue(any(b.delay==10 and b.low<.5<b.high for b in bands))
        even=from_record(np.r_[x,gap,.001,y],4,10,12)
        self.assertEqual(even,calibrated_set(EchoFit(x,y,10),gap))

    def test_rejects_invalid_calibration(self):
        for quiet in ([0,0,0],[1,2],[0,1,2,3],[1,2,np.inf]):
            with self.assertRaises(ValueError):
                radius(32,quiet)
        with self.assertRaises(ValueError):
            radius(7,[-1,0,1])
        with self.assertRaises(ValueError):
            weighted_set(EchoFit([1],[1],1),1,0)
        with self.assertRaises(ValueError):
            from_record(np.ones(16),4,6,8)

    def test_calibration_archive(self):
        with Path(__file__).with_name('calibration.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),9)
        for row in rows:
            n=int(row['trials'])
            covered=int(row['calibrated_hits'])
            self.assertTrue(isclose(covered/n,.95,abs_tol=.025))
            self.assertLessEqual(covered+int(row['empty']),n)
            if float(row['ratio'])==1:
                self.assertEqual(row['calibrated_hits'],row['assumed_equal_hits'])
