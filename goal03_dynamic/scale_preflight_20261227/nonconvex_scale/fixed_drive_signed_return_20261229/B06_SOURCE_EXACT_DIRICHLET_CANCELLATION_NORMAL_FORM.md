# B06 — exact hidden-source normal form: remove a volume-order Dirichlet contribution without a Gaussian law
2026-12-30. Original continuous active zero-field M1, fixed physical a. Valid for every finite original sphere, in bounded mass windows with uniform fourth spatial moment. An actual structural cancellation at the spectral-power level, not a closure of the negative-mass growth debt.

## 1. Construct explicit hidden Poisson polynomial with uniform actual gradient energy
D₀=1/V is diffusion; D_sp=∇/R is spatial derivative. Write q,η,m, H_m=aG−mA/6−C/18 as before. Nonzero real/complex Fourier modes have physical stiffness h_k=9|k/R|². Set arbitrary fixed comparison mass ℓ>0 (or the actual Λ if uniformly bounded above and away from zero), w_k=h_k+ℓ. Define a mathematical Gaussian algebra with covariance D₀/w_k and symmetric OU differential operator S_g=−D₀Δη+Wη·∇η, W diagonal w_k, not an assumption on actual μ. For α_k=a|k/R|²−m/6, β=−1/18, choose the hidden polynomial
 g₂=Σ_{k≠0} α_k |η̂_k|²/(2w_k),
 g₃=β Σ_{k+l+n=0, nonzero} η̂_k η̂_l η̂_n/(w_k+w_l+w_n), g=g₂+g₃.
The OU operator gives S_g g=H_m−E_g H_m exactly: the quadratic trace is a constant, and every internal contraction in the neutral cubic would force the remaining momentum to be zero, which is excluded. No weak-drive or density comparison enters this polynomial identity.

We have a genuinely uniform *actual* gradient bound. For g₂, ||∇η g₂||₂≤max_k |α_k|/w_k ||η||₂, with bounded ratio. For g₃ let T_t=e^(-ℓt)e^(9tD_sp²), the ordinary torus heat semigroup (on the already retained modes). Then g₃=β∫₀∞∫(T_tη)³dt, and
 ∇η g₃=3β∫₀∞ T_t Π_H[(T_tη)²]dt .
The ordinary heat semigroup is an L4 contraction before the e^(-ℓt) factor, and Π_H only applied as an L² projection. Therefore ||∇g₃||₂≤|β| ||η||₄²/ℓ. The inherited true radial E∫ψ⁴=O(1), and bounded m, imply
 **D₀ Eμ||∇g||²≤C/V**.
This does not require strong convexity of the actual stationary measure or a Poincare bound, and the proof does not use an L4 norm of the sharp Fourier projection.

## 2. Actual Dirichlet identity and spectral cancellation
Let f_η=−∇η logρ of the actual stationary law, S_op=−D₀Δ+D₀ f·∇ its symmetric generator, A_op=v·∇ skew. Define the actual directional scalar
 R_g=(D₀ f_η−Wη)·∇η g .
Since g independent of q, **S_op g = H_m−E_g H_m+R_g**. Center by the actual mean:
 δH_m=S_op g−δR_g .
For any real scalar X, P(X)=||(1-time-unit exponential past filter of δX)||₂²=⟨δX,(1−L)⁻¹δX⟩. The real actual symmetric-resolvent bound is P(S_op g)≤⟨S_op g,(1+S_op)⁻¹S_op g⟩≤⟨g,S_op g⟩≤C/V. Thus using triangle and reverse triangle of the stationary filter norm,
 **|√P(H_m)−√P(R_g)|≤C/√V.**
In particular 1+V P(H_m)≍1+V P(R_g) uniformly. This eliminates the entire explicit quadratic and cubic source OU-Dirichlet contribution at the correct volume floor with no Gaussian approximation to actual moments.
The separate signed static response also simplifies exactly:
 C_H=E[W₀ δH_m]=−E[W₀ δR_g], W₀=q−m,
 since E[W₀ S_op g]=D₀ E[∇W₀·∇g]=0 (disjoint coordinate directions). Here W₀ is scalar, distinct from the matrix W above. Thus the same directional actual stationary relative-score contraction R_g contains both the anomalous static and filtered-power debts. Under the round5 equivalence χ≍1+V P(H_m), showing P(R_g)=O(1/V) alone excludes susceptibility divergence in its reported mass window, even if full density χ² relative to Gaussian is huge.

## 3. Explicit polynomial nonlinear remainder, no actual score required if time changes of g can be bounded
Use ℓ=Λ=τ+z/6, z=E∫ψ². Agent3's verified recovery lower uniform in the full −.234≤τ≤0 window (τ≥−.25) permits this smooth comparison uniformly away from zero. Actual hidden nonlinear force
 N_H=Π_H[a|D_spη|²−(ψ³−3zψ)/18],
 b_H=−Wη+N_H.
Then D₀ f_η=v_H−b_H implies R_g=A_op g−N_H·∇g. Equivalently
 **δH_m=−L g+δ(N_H·∇g).**
This is an exact polynomial nonlinear normal form, with known Fourier weights and no stationary score density needed in its coefficients. It isolates true signed quartic/quintic products from the bare quadratic and cubic source. It does not justify dropping them.

For actual g, d g=L g ds+√(2D₀)∇g·dB, exponential integration gives U_{Lg}=δg−U_g−N_g with E N_g²=D₀ E||∇g||²≤C/V. Hence
 |√P(H_m)−√P(N_H·∇g)|≤||δg−U_g||₂+C/√V,
 where ||δg−U_g||₂²=∫ ω²/(1+ω²)dν_g is the **actual** high-frequency portion of g. If near a candidate critical family g can fluctuate but only at ω→0 with ω²-weighted variance o(S), then the entire source's growth must be in that explicit nonlinear pairing. Equally, a direct bound of the two terms by C/V pays the full source without full-score estimators. Neither is currently proved.

## 4. Actual source gradient cannot vanish uniformly
Independently, ∂_i² H_m=2α_i plus a cubic term linear in η; its true expectation is 2α_i by translation (Eη=0). Integration by parts with true negative score f_i gives E[∂_i H_m f_i]=2α_i. Therefore
 E||∇ηH_m||²≥Σ_{i≠0}4α_i²/I_i.
The actual directional Fisher upper I_i/V≤C holds uniformly in bounded τ from the existing true estimates. Because a≠0 fixed and the nonzero ball's distribution of |k/R|² has strictly positive variance (Riemann limit E r²=3/5,E r⁴=3/7, variance 12/175), for any m the sum Σ α_i²≥c V for sufficiently large R. Hence
 **c≤E||∇ηH_m||²≤C**,
 where the upper follows directly from its quadratic/cubic derivative and actual fourth moments. This guarantees the true source has a nondegenerate Dirichlet noise-energy floor E(H_m S_op H_m)≍1/V, independent of possible critical amplification. It does not itself lower or upper its integral spectral power at the critical scale, since time correlations and antisymmetric current matter.

## Concrete next task
Bound the actual volume-weighted residual P(R_g) or the explicit polynomial nonlinear pairing plus high-frequency g. The new exact cancellation is useful because it controls the leading source with the correct volume floor *without* a full-density comparator, uniform Poincare inequality or assumed critical shape. The remaining scalar is generated entirely by actual interaction/relative score, including old histories; a thin-shell conditional variance alone cannot pay it. No new observations, no protocol change, Gate D OPEN.
