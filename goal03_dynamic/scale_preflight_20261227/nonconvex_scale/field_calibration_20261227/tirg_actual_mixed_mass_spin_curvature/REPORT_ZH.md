# Actual physical local mass–spin mixed response: exact short-time curvature, sharp-cutoff edges retained

Original finite real Galerkin passive μ (H=0), exact u>0, D, K=−9Δ, a_i=K_i+r. Active first tangent V=a V_J+b V_λ+H' e0, with V_J=−2P(φKφ), Vλ=−Pβ+2P(φKφ), β=9|∇φ|². a,b fix physical sign convention independently (a=b=1 gives V_J+Vλ=−β, reverse sign for parameterization λ=J=−g). Optional H' is first-order uniform field counterterm only if independently physical frozen calibration, never chosen by arrow. Let s true centered stationary first score and M=〈s,X0〉. Physical local mass–spin as in tirg_actual_mass_spin_finite_gap, distinct from diagonal mass normalization.

Use complex Fourier bilinear extension for transparent charge accounting; physical real/imag components follow by translation and reflection, no change of readouts. X_i=∫e_{−i}φ, C_{−i}=½∫e_i φ² potential mass perturbation, so ∇X_i=e_{−i} and ∇C=P(e_iφ). Let R_g(t) actual step derivative at active g of spin X_i to conservative perturbation +η C_{−i} of potential, starting original steady ρ_g. Let p(t)=∂_g R_g(t)|₀. Actual p(t) includes stationary score plus generator response. Exactly original h target not changed; below at t=0 gives derivatives, no h→0 substitution.

## 1. Exact first two time derivatives

R_g(t)=−∫₀ᵗ〈∇C,∇P_s^g X_i〉ρ_g ds.
Differentiate in physical g, actual finite-R response:
 p(0)=0,
 **p'(0)=−〈s,∇C·∇X_i〉=−M**,
 **p''(0)=−〈s,∇C·∇L X_i〉−〈∇C·∇V_i〉**.
Here g generator tangent linear as given, D unchanged. This first derivative independent of charge i comes from neutral product ∫φ=X0.

Let Q=I−P original sharp projection complement, Q3=∫φ³, Z=∫φ², ZK=∫φ Kφ. Define actual edge
 E_i=〈Q(e_i φ),Q(e_{−i}φ²)〉 (spatial bilinear),
 U_i=Σ_{p retained, p+i NOT retained}(K_p+K_{p+i})|X_p|²,
 B_i=Σ_{p retained,p+i NOT retained}|X_p|²,
 W_i=U_i+K_i B_i.
These are the actual missing shifted modes at the original physical cutoff; cannot smooth or ignore them. For i=0 all vanish. Score edge 〈s E_i〉 real by reflection invariance at baseline. Direct derivative
 ∇C·∇L X_i=−(K_i+r)X0−(u/2)Q3+(u/2) E_i.
Proof projection inner product P(e_iφ)·P(e_{−i}φ²)=Q3−E_i.

True shifted Fourier derivative of active vertex:
 ∇C·∇V_{J,i}=−2Σ_{p,p+i retained}(K_p+K_{p+i})|X_p|²
 =−4ZK−2K_i Z+2 U_i.
Because K_{p+i}=K_p+K_i+18 p·i and full summation p↔−p drops odd cross. For Vλ Fourier monomial coefficient (K_i+K_p+K_q)/2 for p+q=i, derivative yields
 ∇C·∇V_{λ,i}=Σ_{p,p+i retained}(K_i+K_p+K_{p+i})|X_p|²
 =2ZK+2K_i Z−W_i.
No Gaussian approximation. Uniform field derivative zero. Mean weak stationarity using LX0=−rX0−u Q3/6 and V0=(−2a+b)ZK+H' gives
 rM+(u/6)〈s,Q3〉=(−2a+b) E ZK+H'.

Combining:
 **−p''(0)=(2a−b) E ZK+2(b−a)K_i E Z+(2r−K_i)M−3H'
       +2a E U_i−b E W_i+(u/2)〈s,E_i〉.**
This is actual mixed physical mass–spin curvature, with true sharp boundary and centered score. Original chart a=b=1 simplifies to
 −p''(0)=E ZK+(2r−K_i)M−3H'+ E(U_i−K_i B_i)+(u/2)〈s,E_i〉.
Here E(U_i−K_i B_i)=Σ shifted-out (K_p+K_{p+i}−K_i)ES_p, nonnegative for sufficiently small i relative physical cutoff (but not all i), never silently removed. For zero i, **−p''(0)=(2a−b)E ZK+2rM−3H'** exactly, no edge. Even independently setting M=0 does not remove kinetic or moving field-counterterm term.

## 2. Consequence / remaining actual fixed gap

This identifies original mixed mass–spin physical source normalization more directly than diagonal mass covariance: at early time, one common field derivative, kinetic energy curvature, independent uniform field calibration, and actual sharp boundary score. Does not imply p(h) sign at h=.004. Need true finite-h remainder (high rates may scale R²), actual M and H' of correct independent protocol and signed 〈s,E_i〉. Uniform low-mode perturbation p(0) cannot be used as p_h by relabeling. A known nonzero p''(0) or a finite-R diagonal physical mass response does not certify Jp time-arrow dominance. This is exact actual u>0 fixed-cutoff algebra and no new acquisitions. Original fixed-drive critical-family Gate D remains unproved.
