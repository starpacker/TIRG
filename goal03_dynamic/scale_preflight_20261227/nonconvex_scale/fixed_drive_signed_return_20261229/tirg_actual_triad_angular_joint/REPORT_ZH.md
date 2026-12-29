# Original M1 joint angular coordinates: both direct two-power and hidden-triad propagation remove common critical mass

Source-only fixed-drive algebra in original M1, R≥4 where b,c,d=c−b,k=b+c retained; no detector, parameter, timesteps or gates modified. Use four complex coordinates and their eight real orthonormal quadratures x=(x_b,y_b,...,x_k,y_k), S_i=(x_i²+y_i²)/2, X_i=(x_i+iy_i)/√2 (choice of sign in y immaterial if original Z conventions retained). D=1 so Γ=∇·∇, U=∑_{i=b,c,d,k} S_i=|x|²/2. The high common scalar term acts on these quadratures as −(r+V/2)x·∇_x; choose H disjoint from these modes. All non-common quartic terms, kinetic terms, remaining active triangles and interactions with other modes stay in exact residual L0=L+(r+V/2)x·∇_x, including dynamics of all outside modes. No smallness assumed for residual.

## 1. Exact angular generator on selected true degrees of freedom

For any homogeneous polynomial P(x) of degree d, set Y=P/U^{d/2}. Euler gives x·∇Y=0, Γ(U,P)=d P, Γ(U,U)=2U and Γ(U,Y)=0. Direct chain rule yields, for U>0,

  L Y = U^{-d/2}(L0 P − (d/2) P (L0 U)/U) + d(2−d) Y/(2U).

Thus common bare mass and high scalar damping cancel identically in each Y even if r+V/2 is negative, random, or near critical cancellation. For homogeneous harmonic P in the selected eight real coordinates (all triad polynomials are harmonic, as three distinct complex modes each enter linearly), diffusion Δ_x contributes exactly

  Δ_x Y = −d(d+6) Y/(2U).

In particular the d=3 triad ratios have angular diffusion drift −27 Y/(2U). This is genuine instantaneous positive angular diffusion on the 7-sphere, not necessarily a uniform spectral gap of the actual projected process; U remains stochastic and the angular drift remains coupled to outside degrees of freedom. Powers themselves contain trace; their centered angular harmonics have d=2.

The ratio W=S_b+S_c divided by U and each S_i/U are bounded, and all Z_±/U^(3/2) are bounded by 3^(−3/2) via the product bound |Z_±|≤sqrt(S_b S_c S_{k or d}) and AM–GM. Their gradients cost at most C U^−1/2. Work with a cutoff near U=0 first; fixed R eight-dimensional smooth marginal has local integrability of U^−p for p<4 where density bounded, so first and second angular generator identities hold weakly under standard polynomial tails. This does not establish R-uniform inverse-moment estimates for this small set of fixed modes.

## 2. Joint physical triad system after removing critical mass

Define Z_+=Re(X_k barX_b barX_c), Z_−=Re(X_d X_b barX_c), ZΣ=Z_++Z_− and ZΔ=Z_+−Z_−; Y=Z/U^(3/2). Previous **actual** generator formula
  L Z = −A0 Z−(3/2)(2r+V) Z + R0 + (0,−108g S_b S_c)^T,
where A0=[[126,54],[54,126]] and R0 contains all non-common terms except the explicitly displayed observed product; in particular R0 is NOT the earlier residual that included −3rZ. Write L U=−(2r+V)U+B_U (B_U includes all non-common drift and diffusion). Then exactly
  L Y = −A0 Y + U^{-3/2} R0 +(0,−108g S_b S_c/U^(3/2))^T
        −(3/2)(B_U/U)Y −(3/2U)Y.
The naked direct observed product still cancels in the sum equation. No bare r or V remains. Its normalized difference-channel absolute source ≤27 |g| sqrt(U), using S_b S_c≤U²/4. The additional B_U/U is true angular/radial feedback with diffusion contribution 8/U; combining the two diffusion terms gives −27/(2U)Y as above. The pointwise active kinetic mixing e^{-tA0} is not claimed to commute with feedback B_U or the nonlinear residual. This exact system provides a way to attack the *critical mass-cancellation* obstruction which invalidates simply taking the preceding killed estimates as bounds on full F.

## 3. Link to original signed B observable, limitation

True F_bc=E[W_0 W_h(R_b(0)−R_b(h))], W=S_b+S_c, R_b=S_b/W. Re-express W_t=U_t(S_b/U+S_c/U)_t, so F equals U0 Uh times a bounded antisymmetric angular observable of the selected original modes. No new observations, hidden k retained only as analytical coordinate. Radial amplitudes cannot be removed from the true detector law. Their coupled propagation and actual signed current/bridge messages are still needed; in particular replacing U by mean or assuming angular independence would be an unjustified step. The full third conditional K and low feedback not yet bounded, and no Jp or Gate D PASS follows.
