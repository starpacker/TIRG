# Scalar Hodge source and high-rank inverse-spectrum preflight

Original zero physical external field, continuous active stationary model, fixed cameras. No additional active movie acquisitions. This is a negative/partial improvement attempt, not a new population bound or Gate D PASS.

## Explicit scalar first Hodge potential

The existing matrix-free Hodge scalar h1 can be expanded directly in Gaussian Wick words at mass m_H=3.5. R0=-F0 C_H, F0 linear, C_H cubic. For output -i, R0 Wick ranks 0,2,4. R4 ordered coefficient = sum of f(i,j) over the four retained intermediate choices /24, R2 ordered coefficient = -c_L(f(i,a)+f(i,b))/2 + (1/2) sum_k f(i,-i-k)/q_k, R0 constant only uniform. Scalar h1 is the raising divergence of W=(-L_gamma+q_i)^-1 R0, so each momentum-zero Wick word coefficient is sum over distinct raising slots i of q_i times corresponding vector coefficient divided by total word rate, with matching multinomial multiplicity. This direct explicit expansion yielded 10799 nonzero invariant orbit words, rank masses at m_H as RMS [1.17384,.254613,.0447156]. Four independently chosen Gaussian fields reproduced the prior Jacobi scalar formula to 8.88e-16. Expansion replaces nested quadrature algebraically; not certified outward yet.

## Exact lower-rank scalar residual and signed rank7

The true passive scalar stationary error satisfies L_mu epsilon=r1=-C_H dot grad h1. Convert h1 Wick coefficients to comparison mass1.75 by variance-difference pair contractions, then apply the cubic C_H generator. Exact-in-algebra ranks1/3/5 masses .252916/.631493/.902024; rank7 Jensen .882770. Lower ranks produced via all retained contractions with exact momentum and spatial orbit counting. Scalar Poisson trial using all55 low odd invariant words+300 ranked degree5 words+one global h1 shape, Gaussian least squares on lower coefficients plus diagonal top Jensen penalty. Lower RMS1.33658→.185636, top Jensen .93956→.90736. Total conservative norm still too large. The fit is a numerical integration trial, not a physical model adjustment.

New signed rank7 norm enumerates sorted triple prefix and quadruple suffix with total momentum zero, then signed symmetrization over 35 partitions before squaring. It processed 112032328 unordered words in 2361188 spatial orbits in ~6 sec (4 threads; small finite cutoff). Fitted residual rank7 actual Gaussian RMS .563329 instead of Jensen .907358. Thus even exact-in-algebra signed full scalar L2 under prior physical comparison remains too loose (about 1.05), worse than existing .508 gradient projection bound. Do not promote new h trial. **Useful diagnosis**: weighted inverse Gaussian generator moments for the high-rank part are dramatically smaller: H^-1 norm .04195345 and H^-2 .00384413; lower part .01666921 and .00211273. Total Gaussian H^-1 ~.04515. The important next challenge is transferring this inverse-spectrum advantage to the actual Gibbs generator while preserving cancellation; naive scalar L2 pricing fails. 

## Source conditional uniform mode

Stationary integration by parts gives E_mu[R1 dot grad chi]=-E_mu[r1 chi], with chi the prior two-stage dual. Given nonuniform Y, exact conditional uniform z density proportional to exp[-z⁴/24 -(1+||Y||²/2) z²/2 - z ∫Y³/6]. Numerical 128-node integration followed by 8-node Lanczos quadrature reproduces represented moments through degree15 at max relative 1.34e-12. Same seed655 n32 scalar source raw RMS .025379, metric SE .004496, conditionally integrated RMS .024501, SE .004351. This limited improvement is worse than direct vector-source RMS .012046 on earlier n64. Preserve negative; no physical source certificate and no new active path.

Reproduce h1/r1 and exact top with provided C++ and Python files; raw intermediate data SHA256:
hodge_h1_orbit.dat 6f16fc6db9a051fa13910d942326764eadb6e3c0ce566b601ee51f6f0e3ee00a
hodge_r1_scalar_lower.dat 5297c0894ff45e941a01f2a692f3ccedd0513212f38c108570eb4d99e8741554
hodge_scalar_top_300.dat 86cad45124d667c2f48ebc9148557b3bb4c47eec52a114fa4c92925396181734
hodge_scalar_dual_fit_300.npz 4b0759925233f2f96508577d6f494b7c243e6d101b881141651cdf40615589bc
quartic_dual_source_uniform_conditional_202612270655.npz 0ca31b230febd6e7cee79f138334044553f8140d3cc9b83a1427d7ed6e014dbe

Next: target actual conditional semigroup difference M-M0 or exploit inverse-spectrum control with physical adjoint, rather than repeat undirected scalar source sampling. Earlier strict partial .160 remains valid and unchanged.
