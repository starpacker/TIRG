# Original M1 hidden-leg angular positive-square ratio: exact weighted static and directional Fisher criteria

Original two-hidden-leg formulas in collaborating report TIRG_Phase03_angular.md, §1–6 (R≥4, original hard cutoff). No new data, no normalized detector-tail assumption, no physical calibration change. This lane addresses only its conditional positive-feedback criterion g_R² Q1/Q0≤R^{−β}, not the other signed terms in the whole movie.

## 1. Exact reduction to two true weighted observables

Use b,c,d=b+c,e=c−b, W=S_b+S_c, D=S_b−S_c, H=S_d+S_e, y=(y_b,y_c)=Mx with T_d v=X_d conj(v), T_e v=conj(X_e)v. G=|y|² and J_y=|y_b|²−|y_c|². The collaborator's nonnegative square is

  T0=WG+D J_y=2 S_b|y_b|²+2 S_c|y_c|².
  
Q0=E T0, Q1=E H W G. Let A0=E WG and define actual nonnegative static polynomial tilted law

  ν0=(WG/A0)μ,  C_ang=T0/(WG)=1+(D/W)(J_y/G) ∈[0,2]

on WG>0 (arbitrary elsewhere). Then exactly

  **g_R² Q1/Q0 = .0012 E_{ν0}H / (R E_{ν0} C_ang).**

This sharply weakens the need for all standardized moments: a sufficient pair is E_ν0 H≤C R^{1−δ} and E_ν0 C_ang≥c R^{−γ} with δ>γ. In particular **a necessary condition for every β>0 version of (13) is E_ν0 H=O(R^{1−β})** since C_ang≤2. An unweighted E H sublinear is not itself sufficient: the weight WG correlates visible powers and the same hidden legs. Conversely one does not need all normalized moments if this precise weighted hidden mean and balance can be proved.

Equivalent actual ν1=(H W G/Q1)μ gives Q0/Q1=E_ν1[C_ang/H]. A single actual event under ν1 with H≤R^{1−β−γ−δ}, C_ang≥R^{−γ} and probability ≥R^{−δ} suffices (fixed factors). The event formulation demands joint balance and hidden suppression, not marginal smallness.

For explicit angular geometry let

  ℓ_c=X_d+conj(X_e) X_c/conj(X_c),
  ℓ_b=X_d+X_e X_b/conj(X_b),  U_c=|ℓ_c|², U_b=|ℓ_b|².

Then |y_b|²=2 S_c U_c and |y_c|²=2 S_b U_b. Hence

  T0=4 S_bS_c(U_b+U_c), WG=2W(S_c U_c+S_b U_b);
  2 min(S_b,S_c)/W≤ C_ang≤2 max(S_b,S_c)/W.

An extreme visible imbalance can make C_ang small even with no hidden phase cancellation. Conversely phase alignment can modify the WG-weighted imbalance, so treating the two powers as interchangeable is not valid.

## 2. Actual volume tails survive all required polynomial tilts, but only coarse H/R

The collaborator's genuine score small-ball applies to |X_b|, |X_c| and Δ=||X_d|−|X_e||:
   Pr(one of these <η/R) ≤ Cη.
For Δ use fixed slice of X_d and the larger real/imaginary coordinate as in their proof. On the common good event of probability bounded below using η sufficiently small,
  S_b,S_c≥η²/R², H≥Δ²≥η²/R²,
  |y_b|²≥2S_cΔ², |y_c|²≥2S_bΔ².
Therefore actual Q0≥cR^-6, Q1≥cR^-8, A0≥Q0/2≥cR^-6. Also EV=E[S_b S_c]≥cR^-4.

The actual full field quartic energy has volume exponential tail Q4/R² from root. WG≤4 H W²≤C Z³, HWG≤C Z⁴, V≤Z²; Z²≤Q4. All three nonnegative polynomial tilts above have finite-power normalization lower. Multiplying by any log-growing power of H/R or W/R costs only poly(R)*poly(Q4/R²)^(O(logR)) in the exponentially rare full-energy region, hence remains exp(-cR³). In particular for n=ceil(logR),
  ||H/R||_{L^n(ν0)}+||W/R||_{L^n(ν0)}
   +||H/R||_{L^n(ν1)}+||W/R||_{L^n(ν1)}=O(1),
and the same under νV=(V/EV)μ and W² tilt. This establishes without all normalized moments the true polynomial-weight localization needed to avoid the rare full-field energy blob issue. But it gives only E_ν0 H=O(R), not required sublinear weighted H.

For example if H concentrates at a fixed physical fraction of R under WG-weight, volume tails are fully satisfied while necessary condition in §1 fails. The low score only prevents extremely small absolute amplitudes, not macroscopic coherent low modal power or visible imbalance.

## 3. Exact directional hidden Fisher lower for the positive square

For i=b,c, let q_de be the four real engineering coordinates of X_d,X_e, (complex X=(q1+iq2)/sqrt2). In real representation ℓ_i=L_i q_de with a 2×4 partial isometry L_i=(I,O_i)/sqrt2, L_i L_iᵀ=I₂. Here O_b is rotation by 2θ_b (θ_i=arg X_i), O_c is rotation by 2θ_c followed by reflection, from the formulas for ℓ. The zero-amplitude phase ambiguity is null in the smooth actual law and weighted V.

Write s=∇logρ actual stationary score and v=b−s actual stationary current. Using actual hidden-coordinate integration by parts only, V depends on visible b,c and L_i only on their phases, so

  E[V ℓ_i·(L_i s_de)] = − E[V tr(L_i L_iᵀ)] = −2 EV.

Define the true tilted directional Fisher
  F_i=E_νV |L_i s_de|².
Cauchy then gives E_νV|ℓ_i|²≥4/F_i and hence

  **Q0≥16 EV (F_b^-1+F_c^-1).**

No Gibbs, angular independence or lower phase density. This yields a concrete weaker *sufficient* upper

  **g_R² Q1/Q0 ≤ C/R · [E(H²W²)/EV] /(F_b^-1+F_c^-1).**

For example if one proves F_i≤P_H^-1 R^{o(1)} for at least one i and E(H²W²)/EV≤P_H² R^{o(1)} with a genuine physical P_H≤R^{1−δ}, it pays the criterion without all standardized moments. More generally directly test the product of the observed static weighted moment ratio and harmonic directional Fisher.

Actual current input available so far: each fixed real low score has ||s_j||_p≤C_p R for every fixed p. Since EV≥cR^-4 and ||V||_2≤CR², the tilted density V/EV has L²≤CR⁶, L¹=1. Interpolate to L^{1+ε} and use arbitrarily large fixed Hölder exponents for the score; yields F_i≤R^{2+o(1)}. Thus Q0≥c EV R^{-2-o(1)}, a scale-aware refinement of finite-power small-ball but not a power-improving ratio. Actual volume tails under W² tilt give E H² W² ≤ C R² E W², still too coarse. Neither bound says the ratio is large in the true law; only the present controls do not pay it.

### Exact physical restoring trace of this Fisher

Let P_i=L_iᵀ L_i, and w₁,w₂ the corresponding two physical real field row directions in the d,e subspace. The actual low-leg phase geometry gives pointwise
  
  w₁(r)²+w₂(r)² = 2+2 cos(2i·r+2θ_i).

For i=b this uses d−e=2b and the linear O_b; for i=c uses d+e=2c and the reflected O_c. K trace on the rank-two projector is K_d+K_e (each mode has trace weight 1). Since P_i and V are independent of hidden d,e under differentiation,

  E_νV[(L_i s_de)·(L_i b_de)] = −E_νV tr(P_i D_de b_de).

With b=−KX−rX−u P_R φ³/6+σgβ, β=P_R |∇φ|², the quartic Hessian trace along these rows is u[Z+Re(e^-2iθ_i(φ²)_{2i})]. The active derivative identity 〈w,Dβ w〉=∫∇φ·∇(w²)=∫(Kφ)w² gives the actual active trace 2 K_{2i} Re(e^-2iθ_i X_{2i}) (set missing out-of-cutoff Fourier coefficients to zero). Therefore the exact directional Fisher ledger is

  **F_i=K_d+K_e+2r
      +u E_νV[Z+Re(e^-2iθ_i(φ²)_{2i})]
      −2σg K_{2i} E_νV Re(e^-2iθ_i X_{2i})
      −E_νV[(L_i s_de)·(L_i v_de)].**

The last actual projected score-current pairing cannot be deleted by total solenoidality (P_i projects only hidden directions and depends on low phase). Active trace is genuinely O(1) since 2i fixed and g_R E_νV sqrt(Z)=O(1). The large bare+thermal mass and charge-matched high pair must be combined under **this visible-power product tilt**; the remaining signed directional score-current pairing, not full current L², is the precise nonequilibrium debt. No field calibration automatically provides this under the original zero-field physical family.

One may reuse the true high charged inverse-kinetic Ward (fn_tail_actual_tilt_transport) for the high part of this trace with weights V and V e^-2iθ_i. Its score-current cost involves
  
  C_q(V)=E_νV[A_q e^-2iθ_i (v_{S_b}/S_b+v_{S_c}/S_c−2i v_{θ_i})]
  
for q=2i and the radial factors alone for q=0. These are actual fixed low current rows, not total EPR. V e^-2iθ_i is polynomial (S_i cancels the phase singularity), and E_νV[1/S_b]=E S_c/EV, similarly c. Centering A_q conditional on *both* b,c is not automatically permitted: single-coordinate marginal radial/angular current vanishes but the joint four-dimensional visible conditional current may not. The diagonal thermal corrective terms, low/intermediate part and original physical edge remain.

## 4. An auxiliary static obstruction respecting actual known energy/score scales

This is not a true M1 invariant law or a physical counterexample. It shows logical insufficiency of those generic static size controls alone.

Take each of the four b,c,d,e complex modes independently with positive smooth radial density proportional to exp[-R³(S_i/R−a_i)²], a_i>0 fixed, a_d≠a_e. Then S_i/R concentrates at a_i with deviations O(R^-3/2); phases uniform. Every real coordinate score has all fixed L^p norms O(R): derivative 2R²(S_i/R−a_i) q_i has exactly that scale. The four-mode field's quartic norm has true volume exponential upper tail at scale R².

For all other retained modes choose an independent smooth-gradient auxiliary high Gibbs law with U_H=(R²/2)Z_H+(R/24)Q4_H (same real Fourier dimensions, not actual M1 drift). Relative to its independent Gaussian mass reference the normalizing expectation ≥exp(-C R³) by Gaussian E Q4_H=O(R²) and Jensen. Hence actual auxiliary Q4_H/R² volume exp upper; same full field upper by quartic triangle. Its total Fisher EΔU_H=O(R⁵), and each fixed-coordinate score obeys all fixed moments O(R) by Gibbs IBP:

  E |∂_j U_H|^(2m)=(2m−1)E[|∂_j U_H|^(2m−2) ∂_{jj}U_H],
  ∂_{jj}U_H≤CR²+CR Z_H,

so Hölder and radial moment bound prove ||∂_j U_H||_{2m}≤C_m R. Thus even global quartic volume tails, total Fisher and all true-style fixed score small-ball envelopes do not exclude this purely static fixture.

On its positive-probability typical 4-mode event, W,H~R, Δ²~R, so T0~R³ and WG~R³, H W G~R⁴. Upper scales similarly by the volume tails. Consequently Q0=Θ(R³), Q1=Θ(R⁴), and g_R² Q1/Q0=Θ(1), not R^-β. This does not obey original M1 stationary drift identities; it identifies precisely why they must supply additional actual *weighted low-modal static suppression*, not merely stronger global tails or fixed-score bounds.

**Status:** exact weighted necessary and sufficient forms, actual polynomial-tilt volume envelope, directional hidden Fisher lower and physical restoring-trace identity established. No actual positive-power ratio for original M1 demonstrated. Remaining critical-scale E_ν0 H and angular overlap, or weighted Fisher and H²W²/EV route, require real static correlations. Even paying this criterion would sign only the specified group in (12), not whole F or Gate D. No physical acquisition.
