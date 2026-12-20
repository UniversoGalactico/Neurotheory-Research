import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research/NT-001'))
import weighted as w


class WeightedTests(unittest.TestCase):
    def test_exact_counterexample(self):
        E,U,upper=w.certificate()
        self.assertGreater(U*U,upper)
        self.assertGreater(U*U,F(4,10)**2)
        self.assertLess(upper,F(4,10)**2)

    def test_grid_refinement(self):
        self.assertLessEqual(w.certificate(1000)[2],w.certificate(500)[2])

    def test_bound_contains_examples(self):
        E=F(3,2); cap=F(9,10); delays=[1,5]; weights=[F(1,2)]*2
        upper=w.one_positive_bound_squared(E,cap,delays,weights,100)
        for i in range(1,91):
            r=F(i,100); p2=min(F(1),E*(1-r*r)/(r*r))
            self.assertLessEqual(p2*w.utility(r,delays,weights)**2,upper)

if __name__=='__main__': unittest.main()
