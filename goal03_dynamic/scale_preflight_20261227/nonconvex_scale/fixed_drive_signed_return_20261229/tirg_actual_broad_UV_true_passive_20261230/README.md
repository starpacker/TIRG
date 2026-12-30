# First gate: actual driven high band versus actual interacting passive Gibbs at nonzero background
2026-12-30. Same original upper band H: .5≤|k|/R≤1, τ∈[−.234,0], a=.18√3. The constant remaining background is held at x, |x|≤1.4. **True stationary driven high law versus true interacting passive high law**, not passive Gaussian replacement. Both restricted laws use the same physical noise. Define F_a(x)=a E_a G−E_a(xA/6+C/18), and F_0(x)=−E_0(xA/6+C/18). For all sufficiently large R,
\[
 \boxed{F_a(x)-F_0(x)>.0015 \qquad (|x|\le1.4).}
\]
Since passive sign reversal maps x→−x, F_0 is odd. Thus the actual clamped active even source [F_a(x)+F_a(−x)]/2>.0015 across the entire interval, not merely at x=0.

## 1. True passive comparison
Y is the interacting stationary high Gibbs field at x. Its density relative to the centered Gaussian OU on H with quadratic operator 9 κ²+τ is the log-concave quartic tilt exp(−V∫(x+Y)^4/72). Translation invariance and no zero mode imply E Y=0. Hargé's centered convex domination theorem (DOI 10.1007/s00440-004-0365-8) therefore bounds all convex moment functionals of Y by those of the Gaussian. In particular E||Y||²<.74, E|DY|⁴≤5(.429)²/3, using the radial integral from 043c5c0. These bounds do not assert that the passive law is Gaussian.

For the needed lower bound, use integration by parts in each orthonormal real Fourier coordinate Y_i. E[Y_i ∂_i U]=1/V, E[(∂_i U)^2]=E ∂_i²U/V, so E Y_i²≥1/(V E∂_i²U). The Hessian expectation is 9κ_i²+τ+(x²+E||Y||²)/6 by translation invariance. Since τ≤0, E G_Y≥V⁻¹∑_H (9+[(x²+.74)/6]κ_i⁻²)⁻¹. Jensen's inequality plus n>3.65 and mean κ⁻²→12/7<1.74 imply E G_Y> .610² uniformly on |x|≤1.4 for sufficiently large R. This is an *actual passive* lower, not the OU value n/9.

## 2. Actual nonlinear active comparison
Couple active y and passive Y by identical noise. w=y−Y, z=x+(y+Y)/2, X²=E||w||², K²=E||Dw||², Q⁴=E||w||₄⁴, Z²=E∫z²w². The quartic secant gives the exact same energy inequality as 043c5c0, except that the source forcing is now just a|| |DY|² ||₂ (no Gaussian cubic residual). X≤2K. Therefore
\[
 D_*=(.348+.465 Q+.156 Q^2)K-8.064K^2-Q^4/72\ge Z^2/6.
\]
Q<1.65 and K<.225 as verified by rational inequalities. The triangle inequality gives E G_y≥(.610−K)² and (E||z||²)^{1/2}≤√(x²+.74)+K≤1.644+K. Moreover
\[
 |E\int[(x+y)^3-(x+Y)^3]|\le 3\sqrt{6D_*}(1.644+K)+Q^2 K/2
\]
by the exact cubic difference 3z²w+w³/4. Consequently 18(F_a−F_0) is at least the simultaneous interval margin used in check.mjs. 371250 exact rational boxes: 269375 infeasible, 101875 bounded; minimum lower .02797913328>.027, so F_a−F_0>.0015. No new physical integrations were used in this proof.

## 3. Scope
This rules out a vanishing even generated field anywhere in a broad *clamped* high-sector comparison over |x|≤1.4. The original full stationary conditional law is not the clamped law; the actual lower-sector complement, time-history conditioning, and mixed cubic terms remain unbounded. It is not a full-field critical-point exclusion and does not establish Gate D. The separately authorized original R4 finite-burn static development preflight is not used here.
