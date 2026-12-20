"""NT-001: scalar linear memory under white input. Standard library only."""
import math
import random
import statistics
import json


def validate(a, r):
    if not a or len(a) != len(r):
        raise ValueError('nonempty equally sized weights and rates required')
    if any(not math.isfinite(x) or x <= 0 for x in a):
        raise ValueError('weights must be finite and positive')
    if not math.isclose(math.fsum(a), 1, rel_tol=0, abs_tol=1e-12):
        raise ValueError('weights must sum to one')
    if any(not 0 <= x < 1 for x in r):
        raise ValueError('rates must be in [0,1)')


def kernel(a, r, j):
    return math.fsum(w * x**j for w, x in zip(a, r))


def variance(a, r, rho=0.0):
    """Input covariance rho**abs(i-j), unit variance; white input rho=0."""
    validate(a, r)
    if not -1 < rho < 1:
        raise ValueError('rho must be in (-1,1)')
    return math.fsum(w*v*(1+x*rho/(1-x*rho)+y*rho/(1-y*rho))/(1-x*y)
                     for w,x in zip(a,r) for v,y in zip(a,r))


def reference(a, r):
    validate(a, r)
    e = math.fsum(w*v*x*y/(1-x*y) for w,x in zip(a,r) for v,y in zip(a,r))
    return math.sqrt(e/(1+e))


def correlation(a, r, lag, rho=0.0):
    """Exact stationary correlation, including contemporaneous lag zero."""
    if not isinstance(lag, int) or lag < 0:
        raise ValueError('lag must be a nonnegative integer')
    q = variance(a, r, rho)
    c = math.fsum(w*(math.fsum(x**j*rho**(lag-j) for j in range(lag+1))
                       + x**lag*x*rho/(1-x*rho)) for w,x in zip(a,r))
    return c/math.sqrt(q)


def log_ratio(a, r, ref, j):
    if j == 0:
        return 0.0
    z = [math.log(w)+j*(math.log(x)-math.log(ref))
         for w,x in zip(a,r) if x > 0]
    m = max(z)
    return m + math.log(math.fsum(math.exp(t-m) for t in z))


def first_crossing(a, r, cap=10**9):
    """First lag with strict improvement; None if degenerate or beyond cap."""
    validate(a, r)
    if type(cap) != int or cap < 1:
        raise ValueError('positive integer cap required')
    if min(r) == max(r) or cap == 1:
        return None
    ref = reference(a, r)
    lo, hi = 1, 2
    while hi < cap and log_ratio(a,r,ref,hi) <= 0:
        lo, hi = hi, min(hi*2, cap)
    if log_ratio(a,r,ref,hi) <= 0:
        return None
    while hi-lo > 1:
        mid = (lo+hi)//2
        if log_ratio(a,r,ref,mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


def simulate(a, r, lag, seed, count=60000, burn=2000, rho=0.0):
    """Stationary Gaussian AR(1) input, deterministic seed, sample correlation."""
    validate(a, r)
    rng = random.Random(seed)
    state = [0.0]*len(r)
    x = 0.0
    inputs, outputs = [], []
    for i in range(burn+count+lag):
        x = rho*x + math.sqrt(1-rho*rho)*rng.gauss(0,1)
        state = [rate*s+x for rate,s in zip(r,state)]
        inputs.append(x)
        if i >= burn+lag:
            outputs.append(math.fsum(w*s for w,s in zip(a,state)))
    return statistics.correlation(inputs[burn:burn+count],outputs)


def main():
    a,r = [0.8,0.2],[0.4,0.95]
    ref = reference(a,r)
    cross = first_crossing(a,r)
    rows = []
    for j in (0,1,2,3,5,10,20,40):
        rows.append(dict(lag=j, mixture=correlation(a,r,j),
                         single=correlation([1],[ref],j)))
    simulations = []
    for rho in (0.0,0.8):
        for j in (1,10):
            for name,weights,rates in [('mixture',a,r),('single',[1],[ref])]:
                predicted=correlation(weights,rates,j,rho)
                measured=[simulate(weights,rates,j,s,rho=rho) for s in (11,29,47)]
                simulations.append(dict(rho=rho,lag=j,model=name,predicted=predicted,
                                        measured=measured,mean=statistics.mean(measured)))
    print(json.dumps(dict(weights=a,rates=r,variance=variance(a,r),reference=ref,
                          first_crossing=cross,white_correlations=rows,
                          simulations=simulations),indent=2))


if __name__ == '__main__':
    main()
