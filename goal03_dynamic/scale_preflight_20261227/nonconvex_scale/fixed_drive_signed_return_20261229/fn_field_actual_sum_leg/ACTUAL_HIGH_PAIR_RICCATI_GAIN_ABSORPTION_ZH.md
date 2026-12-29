# Actual same-sign high-pair Riccati: absorb kinetic-to-low innovation exactly, retain true nonlinear residual

Original M1 fixed physical sign σ, engineering D=1, actual stationary low-history filter π as in tirg_actual_filter_hidden_pair_riccati and prior true shell contraction. H outer shell disjoint all low modes including zero and chosen fixed q; L all remaining coordinates. Use one real normalized low Fourier coordinate e_i (nonzero charge q, cosine or sine), h_i=⟨e_i,φ_H²⟩ ordinary high pair. No conditional Gibbs, no physical data. Physical envelope r≥−R², K*=9R², actual g=.02 sqrt(3/R), u=R/3, β=9P|∇φ|². All identities same actual arm.

## 1. Exact low physical drift absorption in conditional gain

β_HH,i=⟨e_i,φ_H Kφ_H⟩−K_i h_i/2 by Fourier product rule, K=−9Δ. Let R_K=⟨e_i,φ_H Kφ_H⟩−K* h_i. Actual high-only generator at fixed low x:
 L_H h_i=−(2r+2K*)h_i−2R_K+R_NL,
 R_NL=−(u/3)⟨e_i,φ_H P_Hφ³⟩+2σg⟨e_i,φ_H P_Hβ⟩.
Nonzero q diffusion trace zero (complete sine/cosine shell), high gradient energy EΓ(h_i)≤C R from actual full radial moments. This is exact full-state drift; no high approximation.

The actual low observed physical-coordinate drift is
 b_i=−(K_i+r)X_i−u C_i/6+σg(β_HH,i+β_rest,i), C_i=⟨e_i,φ³⟩,
where β_rest all other active pairs. Substitute fraction θ∈[0,1] of −2R_K using this exact b_i (retain remaining fraction to preserve kinetic damping):

L_H h_i=−κ_θ h_i−(2θ/(σg))b_i+R_θ−(2θ/(σg))(K_i+r)X_i,
κ_θ=2r+2(1−θ)K*+θ K_i,
R_θ=−2(1−θ)R_K+R_NL−(θu/(3σg)) C_i+2θ β_rest,i.

Last displayed X_i is known under actual low history so conditional covariance with h_i exactly zero. With θ=1/2, κ_θ≥7R² under stated r envelope. Other θ available without altering physical dynamics.

True stationary Riccati equality for scalar h: 0=2 E Covπ(h,L_Hh)+2 E Γ_H(h)−.5 E||Covπ(h,b_L)||². Let a=Covπ(h_i,b_L) vector, a_i its same physical observed coordinate. Substitution and square completion yields

**κ_θ E Varπ(h_i)+(1/4)E||a+(4θ/(σg))e_i^coord||² = E Γ_H(h_i)+4θ²/g²+E Covπ(h_i,R_θ).**

Here e_i^coord is unit vector in real low coordinate i, not spatial e_i(r). This is exact *signed* absorption of part of kinetic pair residual through actual innovation gain, not absolute energy bound of b_L: cross term in Riccati is 2θ/(σg) E a_i, and 1/4 shifted square adds exactly 4θ²/g². Cost O(g^-2)=O(R), same as actual gradient forcing scale. If remaining genuine signed covariance E Covπ(h,Rθ)≤CR (or ≤δ κθ EV with δ<1), then desired E Varπ(h)=O(R^-1), and gain norm²≤O(R) by triangle since shift norm² O(R). No such residual bound proved. This improvement applies true same-sign filter (full low history), not instantaneous camera cut.

## 2. Exact additional conditional scalar mass from low zero mode

C_i includes 3⟨e_i,φ_L φ_H²⟩=3X0 h_i + other nonzero low transfer charges (real zero mode e0=1, actual observed low history includes X0 in analytic filter). Thus amplified quartic term in Rθ includes −θu X0/(σg) h_i, a conditional deterministic coefficient times h_i. Can move it *exactly* into signed effective random damping κθ+θu X0/(σg) inside E[κ_eff Varπ h]; remaining C_i terms include pure-low known term (zero covariance), other low-high pair transfers and pure high cubic. No assumption actual X0 sign same σg pointwise or κ_eff>0: stationary sign estimator does not prove this, and low distribution can vary. This is one further precise common mass term, not a new fee from absolute C_i.

## 3. Remaining obstacle, not paid by pointwise high state contraction

For conditional independent copies x,y of high state at fixed low history, write δ=x−y,z=x+y, h_i=xᵀ M_i x. Then h_i(x)−h_i(y)=〈M_i z,δ〉, and L_H h differences include 2(〈M_i x,b_H(x)〉−〈M_i y,b_H(y)〉). True contraction bounds only δ·(b_H(x)−b_H(y))≤−Λ||δ||²; in covariance of quadratic h the direction is M_i z, indefinite nonzero transfer, not δ. Thus the existing trace contraction gives no sign of Cov(h,Rθ) for remaining kinetic charge variation, quartic and active low feedback. Even PSD quartic Hessian does not supply positivity of two distinct projected directions. Actual high field moments bound these terms absolutely but not at O(R) covariance scale; low-history conditional mean variance also remains when returning to noisy B cut. Exact above square removes one genuine feedback piece, but the required limiting coefficient E Covπ(h,Rθ) (or the version after conditional X0 shift) is unpaid. No conditional Gibbs or uniform active filter gap asserted. No new integrations or Gate D pass.

## 4. Coercive low zero-mode square (root improvement independently verified)

R_NL contains additional −u X0² h_i from hidden projection of 3 X0² φ_H. More generally its 3φ_L²φ_H contribution contains scalar −u Z_L h_i (Z_L=∫φ_L²≥X0², actual full low history known). Combine amplified C_i zero term −θu X0/(σg) h_i and full scalar −u Z_L h_i. The resulting conditional effective damping
 κ_eff=κθ+u Z_L+θu X0/(σg)
 ≥κθ+u(X0+θ/(2σg))²−u θ²/(4g²).
Choose θ=1/4, r≥−R². κθ≥11.5 R²+K_i/4, exact u/g²=R²/.0036, loss uθ²/(4g²)=4.3402777778 R². Thus **κ_eff≥7.1597222222 R²** independent of zero-field sign or amplitude. Gain-square cost 4θ²/g²=208.3333333 R. Exact stationary identity after subtract both scalar terms from Rθ is
 E[κ_eff Varπ h]+¼ E||a+(4θ/(σg))e_i^coord||²=E Γ(h)+4θ²/g²+E Covπ(h,Rθ^rem).
This provides actual coercive scalar damping even at negative bare r and unknown low zero sign; if signed remainder ≤CR, target O(R^-1) follows. No mass approximation. Rθ^rem excludes both zero/low scalar terms, but contains all other genuine terms.

## 5. Full conditional tensor sign of low² quartic, fixed-charge obstruction

At fixed low history, linear mixed quartic force from 3φ_L²φ_H is −A_L Y with A_L=(u/2) P_H M_{φ_L²}P_H symmetric PSD, Y=x_H. For full quadratic tensor Q=YYᵀ, drift part −A_L Q−Q A_L. Its conditional Frobenius covariance trace is exactly −2 Eπ Tr[A_L(Q−πQ)²]≤0, genuine sign for the whole tensor under any conditional distribution. But for single nonzero-charge h_i=Tr M_i Q, conditional covariance involves −Eπ[〈M_i,δQ〉〈A_L M_i+M_i A_L,δQ〉], δQ=Q−πQ, not necessarily negative. Scalar zero-charge part A_L=(u/2)Z_L I is diagonal in every tensor direction, already absorbed above. Nonconstant low transfer mixes charges; cannot transfer aggregate sign to one fixed camera charge without actual signed covariance across other directions. Similarly amplified pure-high cubic from low observation combines with R_NL as −∇U4·∇(h_i+2θX_i/(σg)), but conditional h is indefinite quadratic; Hessian monotonicity in δY does not determine its covariance with this mixed gradient. These are true original physical residual conditions, no abstract substitute model or fake Gibbs. Exact eigenshell K*=9|p|² removes R_K identically, but within one shell p+r=q requires 2p·q=|q|²; odd |q|² e,c impossible and cross-shell pairs not covered. No proof of actual full Rθ^rem sign or critical Gate D.
