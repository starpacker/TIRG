# Fourth-order observable: original Galerkin defect is genuinely signed
2026-12-30. Companion to 4db8978 (exact second-order gradient cancellation). The next polynomial term cannot eliminate the residual active channel by a formal unprojected Cole–Hopf calculation. This is a deterministic exact original-band counterexample to a sign inequality, not a claim that actual invariant paths concentrate here. No sampling.

## 1. Exact fourth-order identity
Set c=a/9 and add c³ M4/24, M4=∫η⁴, to the hidden observable f=cA/2+c²C/6. With P_H the original nonzero-mode projection, Q_hi=I−P_H−P_0, direct Itô gives
$$
 L M_4=-108\int\eta^2|D\eta|^2-4\tau M_4
 -(2/9)\int(P_H\eta^3)(q+\eta)^3
 +4a\int(P_H\eta^3)|D\eta|^2+12(n_H/V)A .
$$
The third-order explicit gradient channel in H_m+Lf is a c² ∫(P_Hη²)|Dη|²/2. Adding the fourth-degree observable cancels the unprojected η² gradient term but leaves precisely
$$
 -\tfrac{a c^2}{2}\mathcal E_H(\eta)
 +\tfrac{a c^3}{6}\int(P_H\eta^3)|D\eta|^2,\quad
 \mathcal E_H(\eta)=A G+\int (Q_{hi}\eta^2)|D\eta|^2 .
$$
First term is still order a³; second order a⁴. It is an original Galerkin commutator including the missing zero mode. It is not necessarily a favorable dissipative correction even for real fields.

## 2. Exact adverse example within the original sphere
Embed the one-dimensional field in the original 3D periodic sphere by using only x1. For n≥1, R=5n, k=4n, P(x)=∑_{j=-n}^n e^{ijx} is real, and η=P cos(kx). Fourier support lies in the original sphere (frequencies ±k+j). Normalize all integrals by Haar measure; D=∂_x/R. P² has degree 2n, so the sideband centered at 2k of η² lies strictly above R whereas the baseband is retained. Thus
$$
 A=\tfrac12\int P^2,\quad
 G=\tfrac{1}{2R^2}\int[(P')^2+k^2P^2],
 \quad Q_{hi}\eta^2=\tfrac12 P^2\cos(2kx).
$$
Orthogonality of disjoint harmonics gives exactly
$$
 \int (Q_{hi}\eta^2)|D\eta|^2
 =\tfrac{1}{8R^2}\int[P^2(P')^2-k^2 P^4].
$$
For n=2, R=10, k=8, ∫P²=5, ∫(P')²=10, ∫P⁴=85, ∫P²(P')²=52. (The coefficients of P² are 5−|j| for |j|≤4, giving the latter two moments by Parseval.) Hence A G=33/8, the high contribution=−1347/200, and
$$
 \boxed{\mathcal E_H(P\cos8x)=-261/100<0.}
$$
In contrast η=cos8x at the same R gives A G=4/25, high contribution=−2/25, so E_H=2/25>0. Both are real polynomial fields in the same original sphere, zero mean, unchanged gradient normalization. Scaling amplitudes by any positive constant preserves the signs, so simple radial magnitude envelopes cannot by themselves assign the commutator a definite sign.

More generally N=2n+1, ∫P⁴=(2N³+N)/3, ∫P²=N, and ∫P²(P')²≤n²∫P⁴ because P² has bandwidth 2n. Hence for carrier k=4n, the high contribution is at most −15n²∫P⁴/(8R²), while AG≤17n² N²/(4R²). The ratio of the adverse high contribution to AG grows linearly in n. A bound based only on A G is impossible at all R. The actual Q4 moment controls amplitude of this channel and rules out extrapolating this adverse family to stationary typicality; it does not prove its sign.

## 3. Physical meaning and scope
The exact cubic observable removed the leading two explicit gradient-energy channels. Continuing one more Taylor order produces a true spectral-projection debt, not a full nonlinearity elimination. Any argument for vanishing real active current that simply performs an unprojected scalar transform and asserts a gradient flow loses this signed channel. To finish the original proof one must bound its actual connected overlap or time correlation (or retain it explicitly in the polynomial residual), not discard it by positivity. This does not settle criticality, current power or Gate D. No altered dynamics/confirmation acquisitions.

Reproduction: all finite example numbers follow by integer Fourier coefficients. CHECK.json preserves the exact arithmetic.
