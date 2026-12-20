import importlib.util
import math
import random
import unittest
from fractions import Fraction as F
from pathlib import Path

root=Path(__file__).resolve().parents[1]/'research/NT-001'
def load(name):
    spec=importlib.util.spec_from_file_location(name,root/(name+'.py'))
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

m,o=load('experiment'),load('optimal')


class OptimalTests(unittest.TestCase):
    def test_attainment(self):
        for cap in (.2,.6,.95,1.):
            for q0 in (.01,.3,.9,1.):
                q=1+q0*(cap**2/(1-cap**2) if cap<1 else 100)
                for lag in (1,2,3,10,100):
                    a,r=o.optimal_mixture(lag,q,cap)
                    self.assertAlmostEqual(sum(a),1)
                    self.assertLessEqual(max(r),cap)
                    self.assertAlmostEqual(m.variance(a,r),q,places=9)
                    self.assertAlmostEqual(m.kernel(a,r,lag),o.bound(lag,q,cap))

    def test_random_feasible_competitors(self):
        rng=random.Random(613)
        n=0
        for cap in (.2,.65,.9,.999):
            for _ in range(500):
                a=[rng.random()+.001 for _ in range(rng.randint(2,10))]
                a=[w/sum(a) for w in a]
                r=[rng.random()*cap for _ in a]
                q=m.variance(a,r)
                for lag in (1,2,3,5,10,25,50):
                    self.assertLessEqual(m.kernel(a,r,lag),o.bound(lag,q,cap)+1e-12)
                    n+=1
        self.assertEqual(n,14000)

    def test_high_variance_dual_exact(self):
        # Check the affine support inequality with rational arithmetic.
        n=0
        for lag in range(2,15):
            for i in range(1,100):
                b=F(i,100); s=b*b
                if s<F(lag-1,lag): continue
                E=s/(1-s)
                multiplier=lag*b**(lag-2)*(1-s)**2
                for j in range(100):
                    r=F(j,100)
                    support=b**lag+multiplier*(b*r/(1-b*r)-E)
                    self.assertLessEqual(r**lag,support)
                    n+=1
        self.assertGreater(n,1000)

    def test_boundary_and_invalid(self):
        self.assertEqual(o.optimal_mixture(4,1),([1.],[0.]))
        self.assertAlmostEqual(o.bound(2,2),.5)
        self.assertAlmostEqual(o.bound(2,1.5),math.sqrt(.125))
        for lag,q,cap in [(0,1,1),(2,.5,1),(2,3,.2),(1,2,0)]:
            with self.assertRaises(ValueError): o.bound(lag,q,cap)

if __name__=='__main__': unittest.main()
