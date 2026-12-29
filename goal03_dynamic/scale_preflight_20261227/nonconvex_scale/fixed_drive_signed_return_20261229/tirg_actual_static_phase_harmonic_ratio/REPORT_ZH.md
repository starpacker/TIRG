# Exact actual static detector harmonic selection: hidden marked imaginary phase versus B drive posterior

Original B single noisy frame Z=(Y_e,Y_b,Y_c) at stationary real cut, circular Gaussian noise, nonzero e,b independent and c=e+b. Hidden k=b+c, I_+=Im(X_k barX_b barX_c). Mixed stationary signs s fair, original field inversion swaps s, spatial reflection conjugates every Fourier mode, translation symmetry exact. This source-level identity applies globally in observed angle, not only near visible origin. It does not determine the actual dynamical full-film covariance.

Define actual directly measured cut posterior p0(z)=E[s|Z=z], and actual (analytically hidden) marked phase mean j0(z)=E[s I_+|Z=z]. Both are functions of the same noisy B cut, not hidden-field posterior. Their regularity at fixed R follows Gaussian smoothing of actual finite moments. Use polar magnitudes r=(|Y_e|,|Y_b|,|Y_c|) and invariant angle θ=arg Y_e+arg Y_b−arg Y_c for nonzero amplitudes. Independent e,b translation phases let these describe every invariant of a stationary one-frame B value.

p0 is odd under global field sign (s flips), even under spatial conjugation. Global field sign sends θ→θ+π. Thus for actual r,
  p0(r,−θ)=p0(r,θ), p0(r,θ+π)=−p0(r,θ).
In contrast s I_+ is even under global inversion (both s and cubic I_+ flip) and odd under spatial conjugation. Hence
  j0(r,−θ)=−j0(r,θ), j0(r,θ+π)=j0(r,θ).
No Gaussian stationary model assumed; Gaussian detector preserves both physical transformations. Consequently
  **p0 contains only cos[(2n+1)θ] harmonics; j0 only sin(2nθ) harmonics.**
At every fixed r, smoothness and these symmetries imply exact angular factors (with removable values at symmetry zeros):
  **p0=cosθ U_R(r,cos 2θ), j0=sin(2θ) Z_R(r,cos 2θ),**
real functions U_R,Z_R. Proof: p0 has zeros at θ=π/2 mod π by its symmetries. Divide by cosθ; quotient is even π-periodic, depends only cos2θ. Similarly odd π-periodic j0 vanishes at θ=0,π/2 mod π, divide by sin2θ. Smooth division legitimate at simple trigonometric zeros under smooth numerator. No statement that U_R nonzero; it can have additional zeros or sign changes. Exact global phase selection is consistent with the degree8 static latent marked phase onset proved separately (noise can mix amplitude degrees but not these harmonics).

## Direct relative detector criterion, not hidden state norm
For any point where U_R≠0,
  |j0|=2|sinθ| |Z_R/U_R| |p0|.
Thus if one proves on the actual critical family a true weighted observation angular nondegeneracy ratio
  ∫ |p0|² |Z_R/U_R|² dP_Z ≤ R^{o(1)} ||p0||²
with proper treatment of possible zero sets (j0 must vanish where p0 does), then ||j0||₂≤2 R^{o(1)}||p0||₂≤2 R^{o(1)}p_B. Alternatively estimate |Z_R|≤C_R |U_R| in typical angular/amplitude region plus the true relative tail. This is a precise physical source-to-visible comparison that can control the STATIC sign-weighted hidden phase component without illegitimately replacing full hidden d by measured p_B. It is not generic consequence of parity: U_R may be small or zero while Z_R nonzero (their phase harmonic sectors differ). The actual weighted visible angular Ward gives a route to p_B nondegeneracy but no pointwise U_R bound yet. Strong sign-information in hidden path says nothing about this ratio.

For full movie, choose gauge using the central B frame, with additional relative phases/increments across frames. Reversal-odd marks then also require actual history; static selection is not automatically valid for all conditional window weights. The earlier diagonal history theorem isolates that extra increment debt. The current identity concerns actual same-frame static mark only, and is compatible with actual hidden conditional covariance obstacle. No extra observation, no gate modification or PASS.
