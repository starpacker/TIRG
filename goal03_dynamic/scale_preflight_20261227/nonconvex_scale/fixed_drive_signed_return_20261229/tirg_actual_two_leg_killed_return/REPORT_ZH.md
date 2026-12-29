# Original fixed-drive M1: isolate both low triad legs before common-mass and signed propagation cancellation

Actual original zero-field 3D M1, engineering K=9|k|², g=s*.02(R/3)^(-1/2), u=R/3, true stationary fixed positive or negative arm. Original b=(1,1,0), c=(1,2,0), d=c-b=(0,1,0), k=b+c=(2,3,0). d visible in B; k retained only R≥4, not observed. All calculations at finite original drive, no weak-g expansion, no new camera or physical trajectory. Use active vertex +g P(9|∇φ|²) sign convention here, reverse signs consistently if the tangent is opposite. Define real neutral triads Z_-=Re(X_d X_b bar X_c), Z_+=Re(X_k bar X_b bar X_c), powers S_i=|X_i|².

## 1. Exact independent bare power directions and low coordinate change

Actual quadratic Fourier drift, preserving all other terms, gives sum-leg contributions
 (LS_b,LS_c,LS_k)_+ = 36g(8,5,−3) Z_+.
Difference leg from d=c−b:
 (LS_b,LS_c)_- =36g(2,−1) Z_-.
These rows follow directly from −18g p·q for a distinct pair p+q=mode, then 2 Re product for power. Define **f=5 S_b−8 S_c, q=S_b+2 S_c**. This is just an invertible test basis, determinant18; no detector or budget changes. Then bare sum leg is zero in Lf and bare difference leg zero in Lq, while respective other leg has same coefficient 36g*18=648g:
 L f = -V f + A_f +κ Z_-, 
 L q = -V q + A_q +κ Z_+,  κ=648g.
Here V=u Σ_{p∈H}|X_p|² common high-frequency mass part as in collaborator TIRG_Phase03_signed, H chosen disjoint from fixed low modes; every other physical term (quartic cross mode, remaining quadratic legs, diffusion, linear drift, actual cutoff) is retained in A_f,A_q by exact subtraction. In particular these residuals are not assumed small.

The original raw signed power response F(τ)=E[S_b(0)S_c(τ)−S_c(0)S_b(τ)] equals (1/18) F_{f,q}(τ) exactly. This is a natural two-arm decomposition in which bare hidden sum and visible difference return occupy different low predictor directions. Rank-one cancellation of their diagonal self returns does not establish absence of mixed feedback.

## 2. Exact original-time killed semigroup identity joins the two legs with a common scalar weight

Let P_t true full stationary nonreversible Markov semigroup, G_t=P_t^{L−V}1=E_x exp(−∫₀ᵗ V(X_s) ds), actual common high mass killing, 0≤G_t≤1. For any f with Lf=−V f+B_f,
 **P_τ f=f G_τ+∫₀^τ P_{τ-t}[G_t B_f+2∇f·∇G_t]dt.**
This is exact Duhamel from (∂_t−L)(fG_t)=−G_t B_f−2∇f∇G_t, not treating future-weighted Brownian integral as martingale. Fixed τ=nh mathematically allowed, domain polynomial/localization as previous.

In signed F, common scalar part f q G_τ−q f G_τ cancels pointwise, leaving
 **18 F(τ)=κ∫₀^τ [〈f,P_{τ-t}(G_t Z_+)〉−〈q,P_{τ-t}(G_t Z_-)〉]dt
 +∫₀^τ [〈f,P_{τ-t}(G_t A_q+2∇q·∇G_t)〉−〈q,P_{τ-t}(G_t A_f+2∇f·∇G_t)〉]dt.**
All pairings under true same-arm stationary μ; actual P is not replaced by adjoint or Gaussian, G is the same in both terms. This is the joint visible-hidden signed return quantity, including true low residual feedback and shared high mass gradient. It avoids separately taking large absolute norms of two common killing paths. Existing energy ∫(||∇G||²+μ(VG²))≤1/2 holds. The signed pair involving Z_+,Z_- still needs source-specific weighting relative to pJ; no subpower field normalization presumed. Original nonzero modes and actual h unchanged.

## 3. Paired nonlinear low normal form, exact quadratic dispersion rather than arbitrary denominator

Write active hidden sum forcing −54g X_b X_c and visible difference +54g X_c barX_b. With common linear/quartic mass m_H=r+V/2 (the factor1/2 converts power damping V into amplitude damping),
 LX_k=−(K_k+m_H)X_k−54g X_b X_c+R_k,
 LX_d=−(K_d+m_H)X_d+54g X_c barX_b+R_d,
 L(X_b X_c)=−(K_b+K_c+2m_H)X_bX_c+R_+,
 L(X_c barX_b)=−(K_b+K_c+2m_H)X_c barX_b+R_-.
R all exact remainder, including actual quartic projections/other active legs; cross Itô covariation of distinct b,c linear modes zero. Since actual K_k−K_b−K_c=+54 and K_d−K_b−K_c=−54, defining U_k=X_k+g X_bX_c,U_d=X_d+g X_c barX_b gives exact
 (L+K_k+m_H)U_k=R_k+g R_+−g m_H X_b X_c,
 (L+K_d+m_H)U_d=R_d+g R_-−g m_H X_c barX_b.
Thus both bare kinetic mismatches cancel with the SAME coefficient g (no division by bare r or critical resonance). Unpaid common mass term is explicit; if r_R cancels mean high quartic mass, do not assume fluctuations small. This uses precisely original quadratic dispersion, not altered counterexample.

In the two real triads, both corrections are identical:
 Re(U_k barX_b barX_c)=Z_++g S_b S_c,
 Re(U_d X_b barX_c)=Z_-+g S_b S_c.
Their difference invariant while their sum receives 2g S_b S_c. Actual curl involves Z_++Z_-; so even this exact dispersion identity does NOT give free sum cancellation. It gives a concrete shared visible product term that can be priced under the actual noisily observed direction and isolated from hidden normal form residual; any claim of pJ must also pay joint low return.

This report establishes exact fixed-drive structural cancellations (basis, common mass, bare kinetic vertex) and their precise surviving signed residual. It doesn't assume r_R positivity, Gaussian dynamics or invert private hidden distribution. No new physical integration, no confirmation, no Gate D PASS.

Independent audit PASS. With ~tilde Z_j built from U_j, substitute into §2: the bare pair is
 κ∫[〈f,P(G ~tilde Z_+)〉−〈q,P(G ~tilde Z_-)〉]
 **−648g²∫〈4S_b−10 S_c,P(G S_bS_c)〉.**
Thus shared visible product remains in physical signed pair (f−q=4S_b−10S_c), not automatically canceled. Its sign under actual feedback must be priced with the other A_f,A_q and conditional gradients; it is even under field inversion. The exact marked score map of U_j includes a detector contact derivative because U_j contains visible X_b X_c (unlike raw hidden X_k); retaining the explicit correction or its complete product-rule derivative is necessary. No claim of automatic J² deletion.
