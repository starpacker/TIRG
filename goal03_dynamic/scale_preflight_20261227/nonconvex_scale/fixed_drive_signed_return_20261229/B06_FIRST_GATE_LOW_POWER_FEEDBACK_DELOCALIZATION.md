# First gate: direct low-mode feedback cannot stay on finitely many critical Fourier modes
2026-12-30 14:54. Motivated by the actual R4 signed ledger 0e5c276, not a new physical acquisition. The dominant positive feedback is from hidden quadratic power. At the outer mass endpoints, observed total loop gain is .09575 and .07889, whereas any genuine continuous candidate with strictly positive bare restoring ℓ needs loop gain→1. This theorem identifies how the existing low-mode feedback would need to reorganize at larger R.

For actual p_k=|ψhat_k|², W=q−m, S=E W² and A_L=Σ_{k∈L}p_k for any selected nonzero set L, use G_L=Σ κ_k² p_k. Exact identity:
```
B_AG(L)= a Cov(q,G_L)/S - Cov(q,q(A_L-EA_L))/(6S)
       = sum_{k∈L} [(a κ_k²-m/6) Cov(W,p_k)/S - Cov(W²,p_k)/(6S)].
```
No independence or reversibility. Let r_k=sqrt(Var p_k), M4=E W⁴/S². Direct Cauchy gives the actual population bound
```
|B_AG(L)| ≤ Σ_{k∈L} [|a κ_k²-m/6|/sqrt(S) + sqrt(M4-1)/6] r_k .
```
Thus for any candidate S→0 with bounded M4 and m, the total rms power in a collection of modes must be at least order sqrt(S) if that collection is to retain order-one feedback. This is a **signed physical loop gain requirement**, not an assertion about abstract high-field variance.

If in addition the actual critical low-mode powers obey the ordinary finite-size scaling bound E|ψhat_k|⁴ ≤ C S² on a selected set (e.g. the fixed first few integer shells with power comparable to the q mode), then r_k≤sqrt(C)S, and |B_AG(L)|≤C' |L| sqrt(S). In particular every finite number of such modes, or even o(S^(−1/2)) modes, gives vanishing feedback. A true critical cancellation consistent with positive ℓ cannot remain concentrated in finitely many such critical modes.

More generally suppose the actual low spectrum in a finite-size critical sequence has a uniform bound P_k=V E p_k≤ C / κ_k^(2−η) (0≤η<2) for κ_k>0, with uniformly bounded fourth-to-second-square ratio. Since lattice count in a shell grows as n², sum over 0<κ≤δ gives
```
Σ r_k ≤ C'' δ^(1+η)
```
for δ≥1/R, with an exact lattice-shell upper (number of integer points of radius j to j+1 bounded by C(j+1)^2 via disjoint cubes). Hence |B_AG(κ≤δ)| ≤ C''' δ^(1+η)/sqrt(S). At finite-size scaling S~R^(−(1+η)), physical low cutoffs δ=o(R^−1/2) give vanishing contribution. Thus signed feedback supporting a genuine fixed point must come from a growing longer-wavelength collection outside that shrinking band, or from the remaining physical C and broad-band feedback. No claim that actual M1 satisfies scaling or that the remaining feedback is small.

## Direct use
R4 data places nearly all observed B_AG in recorded |n|≤3; the two first shells alone contribute .02272 at τ=−.234 and .01477 at τ=−.15625. In a real critical sequence, if these finitely many shells retain ordinary bounded normalized moments, their current feedback cannot simply survive as a nonzero limiting return. Compare the actual signed remainder, same integer-shell contributions, whole low Fourier band and total B0/ℓ in matched higher sizes. The required true inequality for no-go is uniform B0≤(1−ε)ℓ for the full original model, not just this selected set. Conversely actual criticality requires B0/ℓ→1 and independent physical ξ divergence. Existing finite-R run does not establish either. This analysis identifies precisely why more UV-only estimates cannot settle the first gate.
