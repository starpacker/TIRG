# Actual low-mode normalized Fisher/growing moments: avoid dividing the conditional-current coefficient, use safe (K+r) inverse

Integrate collaborator's true single-mode conditional high Ward with the mass-free growing tilt. Original M1, actual fixed sign σ, stationary law ρ, complex observed mode k with power S=|X_k|² and mean P. True radial marginal w(S), λ(S)=−w'/w, physical radial current v_S=2Re( Xbar_k v_k ) (v=b−∇logρ), E[v_S|S]=0. Real diffusion convention L f(S)=2S f''+(2+2Re Xbar b) f', matching original normalized Fourier coordinates. Let H any analytically selected safe high subset disjoint k with K_H+r≥cR², no actual change of cutoff.

Take A=Yᵀ(K_H+r)^−1 Y (real high coordinate vec), true hidden-only observable. Then
  LA=2Tr(K_H+r)^−1−2Z_H−(u/3)C_H+2σg U_H,
  C_H=〈(K_H+r)^−1Y, P_H φ³〉, U_H analog β.
In contrast to A=K^-1, the bare r A drift is exactly included in −2Z_H, no need estimate it separately. Let bar denote true conditional expectation given S, let C_v(S)=Cov(A,Re Xbar v_k|S). Since Γ(A,S)=0, product stationarity gives E[LA|S]=−L_S bar A+w^-1(w C_A)' with C_A=Cov(A,2Re Xbar b|S), L_S=2S∂²+(2−2Sλ)∂. The true conditional score derivative (phase fixed by translation; A independent of observed radius) gives C_A−2S bar A'=2 C_v. Therefore all scalar thermal conditional-variance and conservative phase compensation terms cancel exactly:
  **bar Z_H=Tr(K_H+r)^−1−(u/6)bar C_H+σg bar U_H−w^-1(w C_v)'.**
No global current norm, no conditional Gibbs, no coefficient sign or denominator assumption. More generally all hidden integration-by-parts laws valid at fixed R with localization; boundary terms in the following weighted identities justified by actual finite-R tails and truncated powers.

The exact low nonlinear restoring λ can be written K_k+r+(u/2)bar Z_H+R_rem(S), where R_rem retains every other low/nonconstant/active phase term. Define F(S)=K_k+r+R_rem+(u/2)[Tr(K_H+r)^−1−(u/6)bar C_H+σg bar U_H]. Then
  **λ=F−(u/2) w^-1(w C_v)'**.
Even if a pointwise equation is rearranged as (1−(u/2)C_v)λ=F−(u/2)C_v', denominator might vanish. Do not divide it. Use weak integration directly.

## 1. Exact centered relative Fisher ledger with no denominator

For x=S/P, ν=S w/P true size-biased law, Eν λ=1/P by stationary marginal virial. Real pair Fisher I_pair=E[Sλ²], relative P I_pair=1+P² Var_ν λ. Put rλ=λ−1/P. Multiply the signed weak relation above by S rλ and integrate:
  **E[S rλ²]=E[S rλ F]+(u/2)E[C_v(rλ+S λ')].**
The apparently dangerous C_v λ² factor cancels exactly by weighted integration by parts; no need prove 1−u C_v/2 positive. Low constant F terms vanish (E[S rλ]=0). Conditional derivative λ' only appears in this genuine residual current pairing, not an arbitrary full-field score norm. If derivatives are not square-integrable use localized weak form and record boundary terms; this is not yet a bound. The target P I_pair=R^{o(1)} from collaborator triangle criterion now equivalent to small weighted combination of actual nonlinear radial F and conditional current flux, rather than full score Fisher CR.

## 2. Exact growing moment tilt equation, no derivative of conditional current required

For any integer j≥1 (including j=ceil(logR)−1), m_j=E x^j, integration of the same Ward gives
  **E[x^j P F]+(u j/2) E[x^(j−1) C_v]=j m_{j−1}.**
This eliminates C_v' and all deterministic high trace / bare mass contributions after subtracting the j=0 identity E[P F]=p(0) (p=x density) and multiplying by m_j. Explicitly
  E[(x^j−m_j) P F]+(u j/2) E[x^(j−1) C_v]=j m_{j−1}−p(0)m_j.
Here F retains the direct uP self quartic slope plus actual phase/nonlinear hidden corrections (the exact completed-square analysis in fn_tail_actual_growing_moment remains valid); only true current covariance in high-energy flux is additional. No unpriced m₂ or forced moment order 2j. The actual tilted current estimate required is |E_j[C_v/x]| (with E_j=x^j/m_j), not whole current L². The high potential force terms within F require true signed conditional weighted moments; the global quartic-force action envelope pays only absolute coarse. Choosing the safe kinetic inverse removes bare rA exactly but does not make C_H or U_H vanish.

This is an exact actual physical conditional high Ward useful for either projected marginal Fisher or growing normalized detector moments; no positive power has been established for the remaining actual tilted conditional covariance. It does not replace the original noisy film or prove critical scale. No data, confirmation, Phase04, Gate D still open.
