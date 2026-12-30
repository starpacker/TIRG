# Actual projected stationary score regularity and critical scaling-density criterion

Original finite Galerkin M1, fixed physical activity, zero uniform field, bounded mass window. Pure analysis. This removes an extra Fisher assumption from the actual critical-feedback threshold for any genuine critical family having a regular one-point scaling density in total variation. It does not prove that such a family exists, its marginal force D upper, or Gate D.

## 1. Full actual first and second directional density derivatives

In the real orthonormal Fourier coordinates, write dX=b(X)ds+sqrt(2/V)dW, stationary X. Choose any normalized real single Fourier direction e, constant zero mode included (the real sine/cosine test and its scaled derivative are uniformly bounded). On a fixed physical time interval [0,1], choose deterministic smooth theta with theta(0)=0, theta(1)=1. The translated process X+eps theta e has exactly the original initial distribution and time-dependent drift at state x
```
b_eps(s,x) = b(x-eps theta(s)e)+eps theta'(s)e.
```
Under the unshifted stationary law, use the usual finite-dimensional drift likelihood with adapted
```
u_eps=sqrt(V/2)*(b_eps(s,X_s)-b(X_s)),
L_eps=exp(integral u_eps dW - 1/2 integral ||u_eps||² ds).
```
Uniqueness/Girsanov gives E f(X_1+eps e)=E[f(X_1)L_eps]. In particular this changes a proof measure, not a physical trajectory request. At eps=0 define
```
u_1=sqrt(V/2)*(theta' e-theta Db(X)e),
u_2=sqrt(V/2)*theta² D²b(X)[e,e],
Z_1=integral u_1 dW,
Z_2=(integral u_1 dW)^2-integral ||u_1||² ds+integral u_2 dW.
```
Differentiating the likelihood gives the exact first/second integration by parts
```
E partial_e f=E f Z_1,
E partial_e² f=E f Z_2.
```
The signs of first derivative density score are treated separately below.

Justification: at finite R the SDE has polynomial drift with quartic confinement; localized drift likelihoods are valid by finite-dimensional weak uniqueness. The actual stationary quartic spatial moment tails used in D-B02 ROUND2_ZH and the archived conditional tail proofs give fixed-interval exponential integrability of V*integral(Q+1) at sufficiently small positive coefficient (Q=integral psi⁴). For small |eps|, the squared drift difference is bounded by C V eps² (1+Q), by the explicit polynomial expansion and bounded e, De, so Novikov holds. One may differentiate with a uniform small eps localization; polynomial stochastic integrands and exponential integrability (choose eps yet smaller for higher density moments) dominate first and second derivatives. Remove localization by the same stationary tails. Equivalently use the adapted Brownian control integration-by-parts proof with localized derivatives. No formal use of a path density on a continuum cutoff-free law.

The explicit b gives uniform probability moments of ||Db e||₂ for every fixed order, from bounded ||e||∞, ||De||∞, ||Delta e||₂, actual field L4 moments and derivative L2; D²b[e,e] has terms -P(psi e²)/3+2a P|De|² and is also uniformly bounded in every fixed probability moment. Hence BDG and Holder on the fixed interval give
```
[Z_1]_p <= C_p sqrt(V),  [Z_2]_p <= C_p V.
```
By conditioning on full endpoint, rho satisfies -partial_e rho/rho=E[Z_1|X_1] and partial_e² rho/rho=E[Z_2|X_1]. For a projected marginal X_S retaining e, the identical identities with conditioning on X_S hold; for a single coordinate density p, consequently
```
E_p |p'/p|^p0 <= C_p0 V^(p0/2)  (any fixed p0>=1),
||p''||_{L¹} <= C V.
```
The constants do not require volume-uniform slow mixing or a stationary density simulation. They use only fixed-time actual derivative moments. The second derivative is the density derivative, not an assumed pointwise Hessian bound on log rho.

## 2. Total-variation scaling already suffices for vanishing normalized Fisher

Let q be the original zero mode, mean m, S=Var q, chi=VS. Define the standardized density f_R(y)=sqrt(S) p_R(m+sqrt(S)y). The above actual inequalities imply
```
||f_R''||_1 <= C chi,
||f_R'/f_R||_{L^p0(f_R)} <= C_p0 sqrt(chi).
```
Suppose chi->infinity and the standardized densities converge in L1 (total variation) to some probability density f_*. No differentiability, bounded standardized Fisher, or logconcavity of f_* is assumed. Let smooth compactly supported probability mollifier K, K_eps(y)=eps^-1 K(y/eps). Then
```
||f_R'||_1 <= C eps ||f_R''||_1
 + C ||f_R-f_*||_1 / eps
 + ||f_* * K_eps'||_1.
```
The first term uses translation of f_R' and absolute integrals of f_R''. Also eps||f_* * K_eps'||_1 ->0 for every L1 f_*: kernel derivative has zero integral, so after rescaling use strong L1 continuity under translations and dominated convergence. Set eps=delta/sqrt(chi), delta>0 fixed, divide the inequality by sqrt(chi), and pass R->infty. The second and third normalized terms vanish; first is at most C delta. Let delta->0, obtaining
```
||f_R'||_1/sqrt(chi) ->0.
```
The standardized score divided by sqrt(chi) has bounded L^p0(f_R) for any fixed p0>2 and now vanishing L¹. Interpolation proves
```
u_R = I_m/V = (1/chi) integral (f_R'/f_R)^2 f_R ->0.
```
This is an actual implication of strong scaling-density convergence, not just a shape assumption. Weak convergence alone does not suffice (fine oscillations can survive weak convergence). If instead one knows that standardized total variation ||f_R'||_1 is uniformly bounded, the same conclusion follows immediately by interpolation, with no second-density-derivative step.

Therefore the existing real full-law force-floor certificate 76dc6cc applies automatically to any such bona fide one-point TV scaling family with chi diverging: liminf V E Var(b_q|q) >= .028801594 at tau>=-.234 (and the other archived mass windows). There is still no actual uniform upper on D, nor a proof that the original zero-field curves exhibit scaling-density convergence.

## 3. Joint marginal and independent time test
For a fixed finite band standardized per-coordinate, the two actual score estimates apply to each coordinate of the joint density, with L1 derivative in that coordinate over all retained coordinates (no marginal-current-zero assumption). If the joint standardized densities converge in L1 and each coordinate connected power V Var(X_j) diverges, apply the same convolution argument along coordinate j. Then the joint U_L/r in the exact low-band Fisher trace identity f045275 tends to zero. For growing bands one additionally needs uniform averaged L1 scaling/moduli; do not infer such regularity merely from fixed-dimensional convergence.

There is also a conditional dynamic test independent of the second-moment length. Stationarity of a real q process and its noise variance 2/V give E[(q_t-q_0)^2] <= 2 t² E b_q² +4t/V by Cauchy, where time is the physical s convention. Since V E b_q²=D+u_R, if this normalized quantity stays bounded then E[(q_t-q_0)^2]/S <= (2C t²+4t)/chi. In particular an e-fold correlation decay requires a physical time at least c sqrt(chi) on any chi-diverging sequence with bounded D. This does not determine z or prove the upper D bound; it is an honest independent slow-clock consequence if the specified actual force bound is closed.

No physical integrations, no change of frozen observation protocol, no confirmation access. The actual critical family and true predictable feedback remain unproved. Gate D remains INCONCLUSIVE.
