# Actual R3 field-only mixed local mass–spin transient: strictly negative both camera modes at h=.004

Original actual true passive quartic Gibbs R3,r=u=D=1,H=0,N123. Actual conservative uniform-field drift V=e0 (first direction in independent physical calibration), local mass potential C=C_{−i}=½∫e_i φ² switched on, spin X_i (i=b,c). This is physical **field-only mixed mass–spin correction**, not original nonconservative pure J or β. No new physical acquisitions; actual independent physical frozen protocol unchanged.

Define p_h(e0)=∂_g∂_η E X_i(h) starting steady μ_g=Gibbs(U−g X0), then switch +η C into potential. True stationary first score s_H=X0/D. At g=0:
 p_h(e0)=−∫₀ʰ [〈s_H∇C,∇P_s X_i〉+〈∇C,∇D_s X_i〉] ds,
 D_s=∫₀ˢ P_{s-t} ∂₀ P_t dt (derivative of actual propagator).
Leading term exactly −h χ0, χ0=E X0²/D positive, since ∇C·∇X_i=X0. This field-only perturbation is equilibrium (no arrow itself), but physical mixed local mass–nonzero spin response can be nonzero, contributing to independent field compensation of active direction.

## 1. Exact finite-time remainder, no h→0 substitution

For i≠0, ∂₀ X_i=0. Actual passive Dirichlet contraction and semigroup integral give
 ||∇(P_s X_i−X_i)||₂≤s ||∇L X_i||₂.
Then
 ||D_s X_i||₂≤∫₀ˢ||∂₀(P_t X_i−X_i)||₂dt≤s²||∇L X_i||₂/2.
Hence, by actual Gibbs IBP in second term and Cauchy:
 **|p_h(e0)+h χ0|≤(h²/2)||s_H∇C||₂||∇L X_i||₂+(h³/(6D))||L C||₂||∇L X_i||₂.**
This is a true original-time remainder, not extrapolating a short-time sign or using Gaussian data. Complex neutral bilinear pairing bounds use true complex norm and conjugation as needed; real cosine/sine equivalent by symmetry.

## 2. Actual no-data moment/norm bounds at R3

Reuse strict previous original passive field/mass certificate:
 z_+=Σ(K+1)^-1=4.1677953822, q4_+≤40.580442943, χ0≥1/(1+z_+/2)>0.3242649, χ0≤1. Define z2=Σ(K+1)^-2≈1.1338173389.
Actual ∇C=P(e_iφ), norm²≤Z (|e_i|=1). Brascamp-Lieb Var(X0²)≤4 E X0²≤4, Var Z≤4Σ E X_k²/(K_k+1)≤4 z2. Cauchy covariance gives E X0² Z≤z_++4√z2. Thus
 **||s_H∇C||≤sqrt(z_++4√z2)<2.904.**
Since ∇L X_i=−(K_i+1)e_{−i}−(u/2)P(e_{−i}φ²),
 **||∇L X_i||≤K_i+1+½√q4_+**, <22.186 for b K18, <49.186 for c K45.
Bochner for complex C: Hess C=P M_{e_i}P has HS²≤N, ||∇C||²≤Z. Actual Hess U≤82I+(u/2)P Mφ² P, full pointwise φ²≤N Z by basis Cauchy, so
 ||L C||²≤N+82 z_++(N/2)q4_+; **||L C||<54.42**.
These are actual conservative moments, no Gaussian dynamics. All constants verified by exact rational squared inequalities in verify.py.

At h=.004:
 b remainder <0.000528304, c remainder <0.001171241. Leading hχ0≥0.0012970596. Therefore strict actual original one-frame field-only mixed response:
 **p_h(e0;b)<−0.0007687, p_h(e0;c)<−0.0001258.**
Also finite two-sided lower p_h(e0)>−h−error (using χ0≤1). This is a true independent mixed local mass–spin response with uniform conjugate field direction; both original nonzero spin modes now strictly sign-certified in this physical component. It is not the full active J response.

## 3. Physical field-only compensation vs coordinate invariant

If physical field calibration adjusts H' so M(Vcal)=0, H'=−M(V0)/χ0, actual mixed response p_h(Vcal)=p_h(V0)−M(V0)p_h(e0)/χ0. Our bound gives actual correction factor p_h(e0)/χ0 around −h:
 |p_h(e0)/χ0+h| ≤error/0.3242649.
Combined with exact Γ_i from coordinate shift, 
 |p_h(e0)/χ0+Γ_i(h)|≤ error/χ_min + (h−Γ_i lower),
 making true finite-R discrepancy between field-only physical compensation and full coordinate-invariant response explicitly bounded; does not force it zero.
Remaining p_h(V0) for active V0=J or β and its true signed magnetization M(V0), hidden cutoff score, b,c movie bilinear coupling and critical scale. No Gate D pass, no physical integrations.

Independent audit tightened ∇L X_i norm by expanding squared norm (cross exactly a_i EZ by |e_i|=1):
 ||∇L X_i||² ≤ a_i²+a_i z_++q4_+/4. This gives conservative L_b=21.23,L_c=48.15. Same rigorous remainder replay yields **p_h(e0;b)<−0.0007915, p_h(e0;c)<−0.0001504**, with upper error bounds 0.000505539 and 0.001146571 respectively. These supersede the rougher sign margins above. No change of observable, h or physical sign.
