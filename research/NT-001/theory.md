# NT-001 — Matched-variance memory crossover (v0.1)

Status: internally derived and checked; independent mathematical review and novelty assessment pending. This is a theorem about an idealized scalar linear system, not biological validation.

## Model and comparison

Let x_t be a zero-mean, unit-variance, temporally uncorrelated stationary input. Consider y_t = sum_{j>=0} k_j x_{t-j}, where k_j = sum_i a_i r_i^j, a_i>0, sum_i a_i=1, 0<=r_i<1, finite number of modes, and at least two distinct rates. Use 0^0=1. The observed scalar is the only readout. Each component can be realized as s_i(t)=r_i s_i(t-1)+x_t, y_t=sum_i a_i s_i(t). No bounded synapses, nonlinear learning or physical energy budget are modeled.

Define Q = Var(y_t) = sum_j k_j^2 = sum_{i,l} a_i a_l/(1-r_i r_l). Compare to the single exponential h_j=b^j with b=sqrt(1-1/Q). Its immediate impulse response and stationary output variance are identical to those of the mixture. This is not an equal-state-count or equal-computation comparison.

The delay-j correlation is C_j=k_j/sqrt(Q), and the optimal scalar linear regression explained variance is C_j^2 (including lag zero). Define D_j=h_j/sqrt(Q).

## Proposition P1: unique crossover

Let m=sum_i a_i r_i and R=max_i r_i. Then m<b<R. There is a finite integer J>=2 such that k_j<b^j for 1<=j<J except possibly one equality at J-1; k_j>b^j for every j>=J. At j=0 the responses are equal.

Proof:
1. For every j>=1, Jensen gives k_j>=m^j, with strict inequality for j=2 since rates are not all equal. Thus Q>1/(1-m^2) and b>m. Since k_j<=R^j and k_1<R, Q<1/(1-R^2), so b<R. In particular b>0.
2. Put f_j=k_j/b^j. By Cauchy–Schwarz, k_j^2<=k_{j-1}k_{j+1} for j>=1, so f_{j+1}/f_j is nondecreasing. All f_j are positive because R>0. Also f_0=1 and f_1<1.
3. Let A=sum_{i:r_i=R}a_i>0. Then f_j>=A(R/b)^j tends to infinity. Let J be the first integer with f_J>1. At the crossing f_J/f_{J-1}>1; subsequent ratios are at least as large, hence f_j>1 for all j>=J. Before J, no f_j exceeds 1. If f_j=1 at some j>=1 before J, its geometric mean ratio over steps 1..j is 1, while the first ratio is <1 and ratios are nondecreasing. Consequently the last ratio is >1 and the next f exceeds 1. Thus equality can occur only at J-1. QED.

Explicit sufficient upper bound: J <= floor(log(1/A)/log(R/b))+1, with exact real arithmetic. Floating-point rounding can affect equality near a crossing.

## Corollary P2: redistribution, not capacity creation

Sum_{j>=0} C_j^2 = sum_{j>=0} D_j^2=1 exactly. The current-input term is equal. For every cutoff L>=2, sum_{j>=L}(C_j^2-D_j^2)>0. For L=0,1 the difference is zero.

Proof: if 2<=L<=J, all removed terms at j=1..L-1 are nonpositive and the j=1 term is strictly negative; total difference is zero, hence the remaining tail is positive. If L>J, every remaining term is positive. This proves stochastic dominance of the delay distribution formed by squared correlations. Any bounded nondecreasing reward of delay has no smaller expected value for the mixture, by summation by parts; it is strictly larger if the reward increases at some L>=2. This trades recent recall for remote recall under the specified normalization, rather than raising aggregate scalar linear capacity.

Relationship to established work: the unit-capacity identity is a special case of known reservoir capacity results. The precise matched-variance crossing and tail ordering are derived here as a useful internal lemma; priority/novelty unverified. Multiscale memory itself is well established.

## Scope and adversarial checks

- Degenerate equal rates: both curves identical; no strict crossing.
- Temporal correlations: Q is no longer the squared kernel norm. Cov(y_t,x_{t-j}) is a convolution with input autocovariance; the unit-sum capacity identity for raw delays need not hold.
- Multiple observable states: with unrestricted linear decoding, the relevant capacity is the rank of the state covariance (for whitened input and linear stable filters), not one. Equal scalar variance is insufficient for comparing full-state access.
- Signed kernels, nonlinear dynamics, saturation, finite precision, input-dependent updates, neural activity, biological plasticity and metabolic cost are outside P1.
- A slow mode can make the relative gain enormous even when absolute correlations are negligible. Report absolute correlation and thresholded utility, not just ratios.
- A model with more latent states has a resource advantage; add equal state/bit/energy-budget competitors before making an engineering claim.

## Next questions

P3 (open here): characterize optimal mixtures for a specified reward distribution, fixed Q, number of states, maximum rate and quantized weights. Compare against unrestricted FIR kernels, single exponentials and coupled state systems. Determine whether constrained optima use few distinct modes. Prove or refute; do not label it a theorem.
P4 (open here): derive a resource-normalized version with independent observation noise and colored inputs, using whitened innovations to avoid double counting.
P5 (empirical, not started): identify datasets with known input events and measured synaptic/memory response; test out-of-sample predictive gain under parameter-count penalties.
