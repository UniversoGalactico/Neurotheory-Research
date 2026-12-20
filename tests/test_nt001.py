import importlib.util
import math
import random
import unittest
from fractions import Fraction as F
from pathlib import Path

spec=importlib.util.spec_from_file_location('nt001',Path(__file__).resolve().parents[1]/'research/NT-001/experiment.py')
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


class MemoryTests(unittest.TestCase):
    def test_exact_rational_grid(self):
        # Compare squared moments to squared reference, avoiding square roots.
        n=0
        for i in range(10):
            for j in range(i+1,10):
                for k in range(1,10):
                    a=[F(k,10),F(10-k,10)]; r=[F(i,10),F(j,10)]
                    q=sum(w*v/(1-x*y) for w,x in zip(a,r) for v,y in zip(a,r))
                    z=1-1/q
                    self.assertLess(sum(w*x for w,x in zip(a,r))**2,z)
                    self.assertLess(z,max(r)**2)
                    seen=False
                    for lag in range(1,61):
                        diff=sum(w*x**lag for w,x in zip(a,r))**2-z**lag
                        if seen: self.assertGreater(diff,0)
                        if diff>0: seen=True
                    n+=1
        self.assertEqual(n,405)

    def test_random_mixtures(self):
        rng=random.Random(1701)
        for _ in range(1000):
            n=rng.randint(2,8); a=[rng.uniform(.01,1) for _ in range(n)]
            a=[w/sum(a) for w in a]; r=[rng.uniform(0,.995) for _ in a]
            ref=m.reference(a,r); cross=m.first_crossing(a,r)
            self.assertLess(m.kernel(a,r,1),ref)
            self.assertLess(ref,max(r)); self.assertIsNotNone(cross)
            self.assertLessEqual(m.log_ratio(a,r,ref,cross-1),1e-12)
            self.assertGreater(m.log_ratio(a,r,ref,cross),0)
            self.assertGreater(m.log_ratio(a,r,ref,cross+10),0)

    def test_variance_and_capacity(self):
        a,r=[.8,.2],[.4,.95]
        q=m.variance(a,r)
        self.assertAlmostEqual(q, sum(m.kernel(a,r,j)**2 for j in range(1000)),12)
        self.assertAlmostEqual(1,sum(m.correlation(a,r,j)**2 for j in range(1000)),12)
        self.assertAlmostEqual(q,m.variance([1],[m.reference(a,r)]),12)

    def test_colored_covariance(self):
        a,r=[.8,.2],[.4,.95]; rho=.8; lag=10
        k=[m.kernel(a,r,j) for j in range(400)]
        q=sum(x*y*rho**abs(i-j) for i,x in enumerate(k) for j,y in enumerate(k))
        self.assertAlmostEqual(q,m.variance(a,r,rho),12)
        c=sum(x*rho**abs(i-lag) for i,x in enumerate(k))/math.sqrt(q)
        self.assertAlmostEqual(c,m.correlation(a,r,lag,rho),10)
        self.assertGreater(abs(m.correlation(a,r,0,rho)-m.correlation([1],[m.reference(a,r)],0,rho)),.01)

    def test_degenerate_and_invalid(self):
        self.assertIsNone(m.first_crossing([.4,.6],[.7,.7]))
        self.assertEqual(m.reference([1],[0]),0)
        for a,r in [([],[]),([1],[1]),([.5],[.5]),([1],[-.1])]:
            with self.assertRaises(ValueError): m.variance(a,r)

    def test_seeded_monte_carlo(self):
        a,r=[.8,.2],[.4,.95]
        for rho in (0,.8):
            for lag in (0,10):
                self.assertAlmostEqual(m.simulate(a,r,lag,99,rho=rho),m.correlation(a,r,lag,rho),delta=.035)


if __name__=='__main__': unittest.main()
