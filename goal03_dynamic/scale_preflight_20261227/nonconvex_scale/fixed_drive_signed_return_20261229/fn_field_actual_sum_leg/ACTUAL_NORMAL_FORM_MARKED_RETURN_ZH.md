# Actual paired normal-form hidden mark and signed killed return (audit addendum)

Audit root `tirg_actual_two_leg_killed_return/REPORT_ZH.md` passed: f=5 S_b−8 S_c, q=S_b+2 S_c, determinant18; selected drift coefficient κ=648g, active sign convention +gPβ. Exact P_τ f=fG_τ+∫P_{τ-t}(G_t B_f+2∇f·∇G_t) dt, shared killing G=P^{L−V}1. Both normal form coefficients +g verified: U_k=X_k+g B_k, B_k=X_b X_c; U_d=X_d+g B_d, B_d=X_c conjugate(X_b). A common amplitude mass m_H=r+V/2 yields (L+K_j+m_H)U_j=R_j+g R_Bj−g m_H B_j for j=k,d. Actual residuals retained. No new physical integration.

## 1. The visible common product does not cancel in the actual signed return

Let tilde Z_k=Re(U_k conjugate(X_b X_c)), tilde Z_d=Re(U_d X_b conjugate(X_c)). Both equal Z_j+g S_b S_c exactly. In the signed pair from the killed return theorem, substitute these definitions BEFORE norms:

κ ∫₀^τ [〈f,P_{τ-t}(G_t Z_k)〉−〈q,P_{τ-t}(G_t Z_d)〉]dt
=κ ∫₀^τ [〈f,P_{τ-t}(G_t tilde Z_k)〉−〈q,P_{τ-t}(G_t tilde Z_d)〉]dt
 −648g² ∫₀^τ 〈4S_b−10S_c,P_{τ-t}(G_t S_b S_c)〉dt.

This is exact finite g, original τ=nh. The explicitly visible correction is order g² in the coefficient, not automatically order Jp. It is field-inversion-even and not forbidden by camera spatial symmetry. Other exact residual A_f,A_q and the normal-form low feedback may cancel it; this algebra itself proves neither absence nor nonzero net competitor. Importantly the cancellation in Z_k−Z_d is not the actual signed pair with distinct f,q.

## 2. Marked detector contact term when adding visible polynomial

The hidden mark detector formula of ACTUAL_HIDDEN_MARKED_DETECTOR_FEEDBACK_ZH.md uses matrix A(X_k) linear in hidden mode and D_i A=0 for camera b,c coordinate tents. For U_k, this property fails. Let A linear with common g-independent coefficients; state variation at selected exposure τ is e_i. Exact integration by parts for a mark A(U_k) now yields

E[ℓσ Σ_i A_{ji}(U_k) I_i f(Y)]
= E[ℓσ Σ_i ((∂_i A_{ji}(U_k)) f(Y)+A_{ji}(U_k) σ_noise,i^{-1}∂_{ki} f(Y))].

Derivative ∂_i A(U_k)=g A(∂_i B_k), g=σ g0 on each physical arm; for U_d likewise using B_d. Subtracting the full marked formula for g B_k cancels contact term exactly and restores original hidden-mode identity. Omitting contact term when treating U_k as a hidden coordinate is invalid despite algebraic coordinate change. Actual camera variables unchanged throughout. Conditional mark decomposition E[ℓσ U_k|Y^B]=E[ℓσ X_k|Y^B]+g0 E[ℓ B_k|Y^B] has explicit observable-product correction, latent B_k not equal to raw noisy product; independent detector moments may provide unbiased polynomial tests but not a new hidden observation.

## 3. True low conditional feedback of paired normal forms at fixed h

Use full exact posterior messages F_± for original Y^B as defined in ACTUAL_HIDDEN_MARKED_DETECTOR_FEEDBACK_ZH.md, physical arm σ and playback ε. At any open interval between exposures, M_j(t)=E[ℓσ U_j(X_t)|Y^B] obeys exact forward Doob equation

M'_j=E[ℓσ(−(K_j+m_H)U_j+R_j+g R_Bj−g m_H B_j −(1−ε) vσ·∇U_j+2∇log F_+·∇U_j)|Y^B].

No clipping or autonomous low Markov closure. Reverse equation is negative reverse generator with F_-; average to obtain exact

M'_j=E[ℓσ(ε vσ+∇log F_+−∇log F_-)·∇U_j|Y^B].

The common second-order generator cancels and current/message difference survives. Here ∇U_j=e_j+g∇B_j, including true low feedback (and ∇B_j in observed b,c modes). Integrate on actual .004 gaps; conditional paths continuous at exposures. The marked covariance itself remains weighted by actual posterior labels. This identity prices no ratio absent a bound on the joint conditional current/message difference and initial mark. Unlike a high-shell truncation, the q=b+c leg is low for every sufficiently large R, so fixed spectral high attenuation cannot remove it. Bare mass residual explicitly remains in first equation; don't assume physical mass calibration cancels pathwise fluctuations.

Exact partial result only; original fixed-drive critical Jp and Gate D remain unresolved. No physical acquisitions.
