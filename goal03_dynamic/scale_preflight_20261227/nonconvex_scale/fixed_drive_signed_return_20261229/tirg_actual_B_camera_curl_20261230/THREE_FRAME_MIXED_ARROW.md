# Actual fixed-drive original B-camera three-frame arrow: exact signed short-time coefficient
2026-12-30 Shanghai. Original continuous active R3 r=u=1,g=.02, original B camera a,b,c with c=a−b, original noisy movie. No new acquisition or detector selection. This advances the previous marginal-curl dichotomy by **eliminating the conditional-current cancellation Q_B exactly for a genuine multi-time statistic**. It proves a nonzero actual finite-drive short-time coefficient; the original fixed h=.004 still needs a propagation certificate.

## 1. An observable antisymmetric increment test
In the original engineering real cosine coordinates use i=a=(1,0,0), j=b=(−1,−1,0), c=(2,1,0). Let stationary latent readings indexed by real engineering time. Define
 A(t,s)=E[X_c(0)(X_i(−t)X_j(s)−X_j(−t)X_i(s))], t,s≥0.
Set
 Δ_h=A(h,h)−A(h,0)−A(0,h)
 =E[X_c(0){(X_i(−h)−X_i(0))(X_j(h)−X_j(0))
             −(X_j(−h)−X_j(0))(X_i(h)−X_i(0))}].
This is a statistic of three **original** frames, included in the original five-frame sequence. Reversing their order sends the statistic to its negative. It is not an additional physical observation. All three marked coordinates are distinct real modes and have zero mean by translation symmetry. For the original centered independent-in-time Gaussian additive detector noise, the expectation of the same cubic statistic of noisy readings equals Δ_h exactly: terms with one measurement error average to zero, two-error terms are constants times a zero-mean remaining coordinate (also zero if errors independent), and three-error terms have zero Gaussian odd moment. No new noise model or noise subtraction is assumed. Same-frame covariances need not be diagonal for this expectation argument.

## 2. Exact true mixed derivative with no weak-drive expansion
In the full actual stationary law use the reverse generator L* with drift b*=b−2v, physical velocity in engineering units v=b−∇logρ. The Markov full-state past and future are conditionally independent given the middle state, so
 A(t,s)=E[X_c{(P_t* X_i)(P_s X_j)−(P_t* X_j)(P_s X_i)}].
Differentiation at origin, justified by finite-R polynomial drift/moment and score cutoffs, gives
 ∂t∂s A(0,0)=E[X_c(b_i* b_j−b_j* b_i)]
 =2 E[X_c(b_i v_j−b_j v_i)].
Because X_c is independent of coordinate differentiations i,j, full stationary integration by parts gives
 E[X_c b_i v_j]=E[X_c b_i b_j]+E[X_c ∂j b_i].
Subtracting the two terms cancels the symmetric force product exactly, including all hidden-field and conservative contributions:
 **∂t∂s A(0,0)=2 E[X_c(∂j b_i−∂i b_j)].**
The original B direct curl calculation in the companion report gives ∂i b_j−∂j b_i=−.18√2(X_c+X_d), d=a+b=(0,−1,0). By exact translation invariance E X_c X_d=0. Use the existing *actual* fixed nonzero drive R3 static moment S_c≥.02005082 from the original shell certificate. Therefore
 **lim_{h→0} Δ_h/h² = 2·.18√2 S_c > .01020.**
The exact rational lower uses 1.4142<√2, giving .01020811307184. This is at the real nonzero g=.02, not [g] or [g²] derivative. It does not require knowing whether the latent marginal velocity vanishes: even if Q_B completely cancels its static curl, that correction is absent in the full three-time mixed derivative. This is a concrete way the movie may retain memory of hidden current rather than instantaneous Markov marginal drift.

The identity implies existence of sufficiently small positive h for which the *original B noisy movie* has strictly positive time-arrow KL at the real fixed drive. Indeed the displayed T_h is odd under reversal and has Δ_h≠0 expectation, so forward and reverse laws differ. A conservative quantitative moment inequality is I_B(h)≥(E T_h)²/E T_h²: apply Cauchy to (p−q)=(√p−√q)(√p+√q), use E_q T_h²=E_p T_h² and KL≥∫(√p−√q)². The original noisy polynomial test has finite moments, uniformly near h=0 by stationarity, so the small-h KL has a positive order-h⁴ lower. This is **not** certification at h=.004.

## 3. Exact finite-five-frame contrast that avoids a direct reverse-score propagation formula
For fixed h (the original one) choose the middle of the five frames so both time separations h and 2h exist. Define
 d_i^−=[4(X_i(−h)−X_i(0))−(X_i(−2h)−X_i(0))]/(2h),
 d_i^+=[4(X_i(h)−X_i(0))−(X_i(2h)−X_i(0))]/(2h).
Use the same cubic test
 T5=X_c(0)(d_i^- d_j^+−d_j^- d_i^+).
This is exactly odd under reversal of the original five frames, and expectation retains the same latent-to-noisy equality (coordinates distinct, centered detector errors). Its expectation tends to the identical >.01020 constant. It cancels the first time-step error of each semigroup by a fixed two-gap Richardson stencil; does not fit a new camera or choose a new h.

To pay finite h with forward operators only, use
 E[X_c(P_t*X_i)(P_s X_j)]=⟨X_i,P_t(X_c P_s X_j)⟩_ρ,
 hence mixed derivatives at any t,s can be written
 ∂t^m∂s^n ⟨X_i,P_t(X_c P_s X_j)⟩
 =⟨X_i,P_t L^m(X_c P_s L^n X_j)⟩.
This is an exact way to avoid inserting a passive or Gaussian approximation to the reverse active drift. The signed contrast keeps the i↔j antisymmetry. Polynomial generator applications at the origin can reuse the real finite-R Wick and static moment machinery, while the actual propagated remainder must be certified for both t,s∈[0,2h]. A simple L² product or absolute total-current bound may be too loose. At h=.004 the target is to bound |E T5−2·.18√2 S_c|<.01020 (or use signed one-sided residual), rather than the marginal-Q_B covariance. This is a new, lower-degree, **true finite-drive** potential certificate for B from the original frames. It is not an authorization for new movies, and must not be accepted on Taylor coefficients alone.

## Handoff
Agent3 owns actual fixed-h finite-drive arrow. The above short-time coefficient is an exact independent observable identity, not a replacement for the previously preregistered A/B tests. If a strict finite-h B bound is derived, its magnitude must still be compared with the actual A upper in the same physical protocol, and critical-scale Jp dominance/time matching must separately be established. Gate D OPEN.
