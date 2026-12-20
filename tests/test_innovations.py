import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research/NT-001'))
import experiment as m
import innovations as n


class InnovationTests(unittest.TestCase):
    def test_parseval(self):
        a,r=[.8,.2],[.4,.95]
        for rho in (-.8,0,.8,.95):
            for noise in (0,.5,2):
                v=sum(n.innovation_capacity(a,r,j,rho,noise) for j in range(700))
                self.assertAlmostEqual(v,n.total_capacity(a,r,rho,noise),10)

    def test_equal_rate_limit(self):
        for lag in (0,1,4,12,100):
            r=.8
            self.assertAlmostEqual(n.innovation_kernel([1],[r],lag,r),
                                   math.sqrt(1-r*r)*(lag+1)*r**lag)

    def test_colored_counterexample(self):
        a,r=[.8,.2],[.4,.95]; rho=.8
        b=n.colored_reference(a,r,rho)
        self.assertAlmostEqual(m.variance(a,r,rho),m.variance([1],[b],rho),12)
        self.assertGreater(abs(m.correlation(a,r,0,rho)-m.correlation([1],[b],0,rho)),.01)
        self.assertGreater(sum(m.correlation(a,r,j,rho)**2 for j in range(200)),1)

    def test_white_noise_scaling(self):
        a,r=[.8,.2],[.4,.95]; q=m.variance(a,r); noise=1.3
        for lag in range(30):
            self.assertAlmostEqual(n.innovation_capacity(a,r,lag,0,noise),
                                   m.correlation(a,r,lag)**2*q/(q+noise))

if __name__=='__main__': unittest.main()
