"""Innovation-based memory capacity for AR(1) input and readout noise."""
import math
from experiment import validate, variance


def innovation_kernel(a, r, lag, rho=0.0):
    """Coefficient of the unit-variance innovation at lag in the scalar output."""
    validate(a,r)
    if not isinstance(lag,int) or lag<0 or not -1<rho<1:
        raise ValueError('nonnegative integer lag and |rho|<1 required')
    # Direct sum avoids cancellation for r close to rho.
    return math.sqrt(1-rho*rho)*math.fsum(
        w*math.fsum(rate**j*rho**(lag-j) for j in range(lag+1))
        for w,rate in zip(a,r))


def innovation_capacity(a,r,lag,rho=0.0,noise_variance=0.0):
    if not math.isfinite(noise_variance) or noise_variance<0:
        raise ValueError('finite nonnegative noise variance required')
    return innovation_kernel(a,r,lag,rho)**2/(variance(a,r,rho)+noise_variance)


def total_capacity(a,r,rho=0.0,noise_variance=0.0):
    if not math.isfinite(noise_variance) or noise_variance<0:
        raise ValueError('finite nonnegative noise variance required')
    q=variance(a,r,rho)
    return q/(q+noise_variance)


def colored_reference(a,r,rho):
    """Match stationary variance using a single rate, for nonnegative AR(1) rho."""
    if not 0<=rho<1:
        raise ValueError('requires 0<=rho<1; negative correlations can be nonmonotone')
    q=variance(a,r,rho)
    if q==1: return 0.0
    lo,hi=0.0,max(r)
    for _ in range(64):
        mid=(lo+hi)/2
        if variance([1],[mid],rho)<q: lo=mid
        else: hi=mid
    return (lo+hi)/2
