"""Exact rational interval certificate for a multi-delay objective."""
from fractions import Fraction as F
import math


def utility(r, delays, weights):
    return sum(w*r**lag for lag,w in zip(delays,weights))


def energy(p,r):
    return sum(a*b*x*y/(1-x*y) for a,x in zip(p,r) for b,y in zip(p,r))


def one_positive_bound_squared(E, cap, delays, weights, intervals):
    """Rational upper bound on squared utility for support contained in {0,r}."""
    if not all(isinstance(x,(int,F)) for x in [E,cap,*weights]):
        raise TypeError('certificate requires rational inputs')
    if E<0 or not 0<cap<1 or not isinstance(intervals,int) or intervals<1:
        raise ValueError('requires E>=0, 0<cap<1, positive intervals')
    if len(delays)!=len(weights) or not delays or any(not isinstance(l,int) or l<1 for l in delays) or any(w<0 for w in weights):
        raise ValueError('requires nonnegative weights on positive delays')
    E,cap=F(E),F(cap)
    best=F(0)
    for i in range(intervals):
        lo=cap*i/intervals; hi=cap*(i+1)/intervals
        p2=min(F(1),E*(1-lo*lo)/(lo*lo)) if lo else F(1)
        best=max(best,p2*utility(hi,delays,weights)**2)
    return best


def certificate(intervals=1000):
    p=[F(52,100),F(48,100)]; r=[F(82,100),F(99,100)]
    delays=[1,3,50]; w=[F(7,100),F(16,100),F(77,100)]
    E=energy(p,r)
    U=sum(a*utility(x,delays,w) for a,x in zip(p,r))
    upper=one_positive_bound_squared(E,r[-1],delays,w,intervals)
    return E,U,upper


if __name__=='__main__':
    E,U,upper=certificate()
    print('energy:',float(E),'candidate utility:',float(U))
    print('certified upper bound (rounded):',math.sqrt(float(upper)))
    print('exact squared inequality:',U*U>upper)
