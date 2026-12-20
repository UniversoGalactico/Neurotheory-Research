"""Sharp fixed-delay bound for normalized positive exponential mixtures."""
import math


def optimal_mixture(lag, q, max_rate=1.0):
    """Return (weights, rates) attaining maximal lag kernel at variance q.

    max_rate=1 means rates strictly below one; the optimum is still <1.
    This is a scalar white-input result, not a state/energy-budget comparison.
    """
    if not isinstance(lag, int) or isinstance(lag, bool) or lag < 1:
        raise ValueError('lag must be a positive integer')
    if not math.isfinite(q) or q < 1 or not 0 <= max_rate <= 1:
        raise ValueError('finite q >= 1 and max_rate in [0,1] required')
    if q == 1:
        return [1.0], [0.0]
    b = math.sqrt((q-1)/q)
    if max_rate < 1 and q > 1/(1-max_rate*max_rate):
        if not math.isclose(q,1/(1-max_rate*max_rate),rel_tol=2e-15):
            raise ValueError('variance is infeasible')
    b = min(b,max_rate)
    if b >= 1 or b <= 0:
        raise ValueError('rate is numerically unresolved')
    if lag == 1:
        return [1.0], [b]
    r = min(max_rate, math.sqrt((lag-1)/lag))
    if b >= r:
        return [1.0], [b]
    # a^2 = E / ||v(r)||^2, with v(r)=(r,r^2,...).
    a = math.sqrt((q-1)*(1-r*r))/r
    return [1-a,a], [0.0,r]


def bound(lag, q, max_rate=1.0):
    a,r = optimal_mixture(lag,q,max_rate)
    return math.fsum(w*x**lag for w,x in zip(a,r))
