"""Exact global bounds for positive exponential mixtures with a quadratic budget."""
from fractions import Fraction as F
from heapq import heappush, heappop
from weighted import energy, utility


def certify(p, rates, delays, weights, E, cap, beta, tolerance=F(1,10**6), max_splits=1000):
    """Return rational (primal lower, global upper, splits), not just a grid optimum.

    Candidate/anchor must be feasible. Only rational inputs are accepted.
    A split limit returns a valid, possibly loose, upper bound.
    """
    if not all(type(x) in (int,F) for x in [*p,*rates,*weights,E,cap,beta,tolerance]):
        raise TypeError('rational inputs only')
    p,rates,weights=list(map(F,p)),list(map(F,rates)),list(map(F,weights))
    E,cap,beta,tolerance=map(F,(E,cap,beta,tolerance))
    if not p or len(p)!=len(rates) or sum(p)!=1 or min(p)<0:
        raise ValueError('normalized nonnegative candidate required')
    if not 0<cap<1 or any(not 0<=r<=cap for r in rates):
        raise ValueError('rates outside capped domain')
    if E<0 or beta<0 or tolerance<0 or type(max_splits)!=int or max_splits<0:
        raise ValueError('invalid budget, dual multiplier, tolerance or split limit')
    if not delays or len(delays)!=len(weights) or any(type(j)!=int or j<1 for j in delays) or min(weights)<0:
        raise ValueError('nonnegative polynomial reward on positive delays required')
    e=energy(p,rates)
    if e>E:
        raise ValueError('candidate exceeds energy budget')
    lower=sum(a*utility(r,delays,weights) for a,r in zip(p,rates))
    offset=beta*(E+e)

    def h(x):
        return utility(x,delays,weights)-2*beta*sum(a*x*r/(1-x*r) for a,r in zip(p,rates))

    def bound(lo,hi,hlo,hhi):
        # h'' >= -M throughout this interval. Linear interpolation error <= M*d^2/8.
        M=4*beta*sum(a*r*r/(1-hi*r)**3 for a,r in zip(p,rates))
        return max(hlo,hhi)+M*(hi-lo)**2/8

    heap=[]
    def push(lo,hi,hlo,hhi):
        heappush(heap,(-bound(lo,hi,hlo,hhi),lo,hi,hlo,hhi))

    push(F(0),cap,h(F(0)),h(cap))
    splits=0
    while splits<max_splits and -heap[0][0]+offset-lower>tolerance:
        _,lo,hi,hlo,hhi=heappop(heap)
        mid=(lo+hi)/2; hm=h(mid)
        push(lo,mid,hlo,hm); push(mid,hi,hm,hhi)
        splits+=1
    upper=-heap[0][0]+offset
    if upper<lower:
        raise ArithmeticError('internal inconsistent certificate')
    return lower,upper,splits


def example(tolerance=F(1,10**6),max_splits=1000):
    # Rounded candidate found by exploratory continuous SLSQP, not trusted for proof.
    p=[F(448335,10**6),F(551665,10**6)]
    r=[F(803591,10**6),F(98733765,10**8)]
    E=energy([F(52,100),F(48,100)],[F(82,100),F(99,100)])
    return certify(p,r,[1,3,50],[F(7,100),F(16,100),F(77,100)],E,F(99,100),F(1217931,10**8),tolerance,max_splits)


if __name__=='__main__':
    lo,hi,n=example()
    print('lower',float(lo),'upper',float(hi),'gap',float(hi-lo),'splits',n)
