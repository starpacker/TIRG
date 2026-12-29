# Auxiliary unprojected quartic transport: exact first score and divergent second-score integral at nodal surfaces

This is a mathematically explicit caution on extrapolating the verified original finite Galerkin R3–R6 weak large-amplitude coefficients to R→∞. It is **not** another physical simulator, original fixed-drive critical solution, or claim that the actual finite-cutoff second score diverges. The original finite-cutoff transport proof remains valid at each fixed R. We examine the tempting formal operation of first removing the Fourier projector in its leading homogeneous quartic gradient flow, then integrating that flow to infinite transport time.

Use unprojected smooth periodic real field φ, K=−Δ (fixed physical gradient normalization immaterial), β=|∇φ|², V_J=−2φ Kφ, V_λ=−β+2φ Kφ, G4=(u/6)φ³. Write the deterministic quartic flow
  φ_t=φ/(1+c t φ²)^(1/2), c=u/3,
which is pointwise because only G4 is kept in this auxiliary leading transport. Define S_V=∫₀∞〈V(φ_t),G4(φ_t)〉dt wherever convergent. This is the same formal first homogeneous score transport as finite cutoff, but now without projector.

## 1. Exact continuum first-score transport for smooth fields

Set W(φ)=∫φ|∇φ|². Its variational gradient is V_λ by periodic integration by parts. Since ∇φ_t=(1+ctφ²)^(-3/2)∇φ,
  ∫₀∞ φ_t³ |∇φ_t|² dt = (2/(7c)) φ |∇φ|² (including zero φ by continuity).
Consequently
  **S_β=W/7, S_J=−8W/7, S_λ=W.**
The second relation uses ∫φ⁴Kφ=4∫φ³|∇φ|², and S_λ is also exact gradient potential response. This differs from the finite-cutoff generic statement that projected S_J need not be a gradient score; it shows why removing the projector *before* the transport integral changes structural conclusions. It gives no actual detector exponent.

## 2. Explicit failure of the naive unprojected second-score integral at regular nodes

Let A=φ Kφ and B=|∇φ|². For β direction, ∇S_β=(2A−B)/7, j_β=(8B−2A)/7. Then
  〈j_β,∇S_β〉=(1/49)∫(18AB−8B²−4A²).
At auxiliary quartic flow time t, write x=ctφ², exact chain rule gives
  B_t=B(1+x)^−3,
  A_t=A(1+x)^−2+3 x B(1+x)^−3.
Thus the integrand's B² coefficient is (54x−8−36x²)(1+x)^−6. The formal second homogeneous score is Q_β=−∫₀∞〈j_β(φ_t),∇S_β(φ_t)〉dt. For a regular sign-changing nodal surface this need not converge. One explicit smooth periodic test is φ=cos θ extended trivially in the other two coordinates; near each regular zero φ≈±z, B has positive limit and A=O(z²). Rescale z∼t^−1/2. The B² leading signed spatial integral is a positive constant times
  t^−1/2 ∫₀∞ x^−1/2(54x−8−36x²)/(1+x)^6 dx.
Let I0=B(1/2,11/2)>0 the Euler beta integral. Exact ratios I1/I0=1/9, I2/I0=1/21 yield
  coefficient = (54/9−8−36/21) I0 = **−(26/7) I0**, strictly negative.
The A B and A² contributions are lower order near the regular nodes (A=O(z²)); away from nodes all terms decay faster. Thus the integrated spatial source is asymptotic to a strictly negative constant times t^−1/2, and its integral diverges to −∞. The formal Q_β is +∞. Pure J has j_J=−j_β and ∇S_J=−8∇S_β, so its auxiliary source is 8 times the same, also divergent. This conclusion uses a concrete smooth single cosine, not the much rougher limiting quartic minimizer with cusp at its nodes.

## 3. Implication, limited to the proof method

At finite Galerkin, projection smooths nonlinear products in the deterministic gradient flow; finite-dimensional quartic coming-down and derivative control make the genuine S,Q transport integrals finite. The explicit continuum calculation shows the bounds cannot simply be declared uniform when replacing finite Galerkin by pointwise quartic flow. It rules out that particular uncontrolled interchange (UV projector removal then infinite homogeneous transport time), and identifies nodal gradient layers as a real nonuniformity mechanism. It does NOT prove actual Galerkin Q_R diverges, since convergence of the projected flow over the relevant growing times must still be controlled. It also does not establish any actual critical typical-amplitude J² lower from the finite-box far-ray coefficients. A critical proof must retain kinetic/UV feedback or pay the actual cutoff-dependent transport bounds.

No change of the original protocol, no physical acquisition or confirmation. Gate D remains open.
