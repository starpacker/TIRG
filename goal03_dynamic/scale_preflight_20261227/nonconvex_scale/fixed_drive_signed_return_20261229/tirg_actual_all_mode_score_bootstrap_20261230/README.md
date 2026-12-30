# First gate: full original active field, all-mode Fisher bootstraps actual energy bounds
2026-12-30. This is the **full interacting original zero-field stationary law**, including low/high cross interactions; NOT a clamped high band, Gaussian law, weak-drive approximation, or independently calibrated field. Only deterministic arithmetic, no new acquisitions. At fixed drive a=.18√3 and sufficiently large R:
| physical mass window | true EG | true √EQ upper | connected nonzero EA lower | actual high-band EG_H lower |
|---|---|---|---|---|
| τ∈[−.234,0] | .353<EG<.526 | 8.125 | .745 | .3257 |
| τ∈[−.30,0] | .3429<EG<.553 | 9.230 | .715 | .317 |

Here A=∫(ψ−q)², Q=∫ψ⁴, G=∫|Dψ|², H=.5≤κ≤1. In the first window this is >45% improvement over the inherited strict .243 gradient lower and implies G_H/G>.619 in the actual *unclamped* model. It also tightens actual I_q/V<1.37 from 1.6. The existence of a divergent susceptibility is still not resolved.

## 1. Actual directional path Fisher for every real Fourier coordinate
Use the same adapted controlled-path terminal integration-by-parts theorem as 760439c. For normalized real sin/cos basis e of frequency κ=|k|/R and λ=9κ²+τ, b'e=−λe−Π(ψ²e)/6+2aΠ(Dψ·De). Let Λ_e=−E⟨e,b'e⟩, B_e=E||b'e||². Translation and cubic symmetry of the unique finite-volume stationary law give Λ_e=λ+EZ/6. In bounding the residual squared norm, drop the orthogonal projector only *after* grouping the thermal and active pieces. Translation gives E[ψ² Dψ]=(1/3) D Eψ³=0, so the residual cross expectation vanishes; cubic symmetry gives E[D_iψ D_jψ]=δ_ij EG/3. Therefore
\[
 B_e\le \lambda^2+\lambda EZ/3+EQ/36+(4a^2/3)\kappa^2 EG.
\]
This is full actual field expectation, not conditional independence. With the deterministic optimal scalar time-control θ from 760439c, the exact actual Fisher inequality is
\[
 I_e/V\le(\Lambda_e+\sqrt{B_e})/2.
\]
Integration by parts for the true density (or the same path identity with g=ψ_e−Eψ_e) gives the connected frequency variance lower \(V\operatorname{Var}(\psi_e)\ge1/(I_e/V)\).

## 2. Self-consistent radial score bounds
Let x≥√EQ be a deterministic cap, t≥−τ, n_R=N/V. The actual radial identity and original sharp-band integration by parts imply
\[
 9 EG\le n_R+(t+(a/2)\sqrt{EG})\sqrt{EQ}-EQ/18
 \le n_R+\tfrac92(t+(a/2)\sqrt{EG})^2.
\]
Indeed |E∫ψ|Dψ|²|≤(1/2)√(EQ EG). This optimizes the quartic term jointly rather than losing one G by fixed Young. Exact rational endpoint/monotonicity checks yield EG<.526 at t=.234 and EG<.553 at t=.30, using n_R<4.189 eventually. For bootstrap of x also retain the simpler c x_actual²−t x_actual−n_R+8 EG≤0, c=1/18−a²/16.

For κ≥.25, λ≥0 in both mass windows. The Fisher bound, λ≤9κ² and EZ≤x imply
\[
 I_e/V\le L+\frac{a^2 EG}{27},\quad L=9\kappa^2+x/6.
\]
This uses sqrt(L²+u)≤L+u/(2L), u=(4a²/3)κ² EG. Bound the additive fee strictly by .0021. For κ<.25 use λ²≤(9κ²)²+t², so an additional t²/(4L) is sufficient, yielding all-mode fees .013 at t=.234 and .019 at t=.30 for the chosen x caps. No assumption of a positive bare low-mode mass.

## 3. Exact arithmetic
By the actual connected covariance lower for each mode, summing over original sphere gives as R→∞
\[
 \liminf EG\ge4\pi\int_0^1\frac{r^4}{9r^2+x/6+d(r)}\,dr,
\quad
 \liminf EA\ge4\pi\int_0^1\frac{r^2}{9r^2+x/6+d(r)}\,dr.
\]
EA excludes q and all nonzero Fourier means vanish by translation; zero mode contributes no gradient. For high H restrict each integral to [.5,1]. The code computes left Riemann lower sums of increasing integrands on each constant-fee part, 65536 intervals, integer outward rounding, 4π>12.566368. Use the strict integral lower in the radial inequality repeatedly. Starting at inherited x=9.51 for t=.234: .3404→8.299, .35135→8.148, .3528→8.128, .353→8.125. Starting x=12.72 from radial alone for t=.30: .315→9.584, .3398→9.270, .3425→9.235, .34289→9.230. Positive residuals and increasing quadratic verified exactly. The final finite-R claims hold eventually by strict Riemann margin. At t=.234 use improved x in directional zero-mode estimate to obtain I_q/V<1.37.

## 4. Consequence for the first gate
The actual UV power cannot vanish or be treated as a fictitious Gaussian term; a EG_H>.1015 throughout the shallower window. The actual full stationary q drift satisfies 18a EG=18τ E q+E q³+3E(qA)+EC, C=∫(ψ−q)³. Any sequence with m=Eq→0 and S=Var q→0 must have Eq³=o(1) and E(qA)=o(1) by the bounded actual fourth moments. Thus such a putatively unshifted continuous critical candidate requires liminf EC≥18a·.353>1.980. This is a strict finite UV bias/cubic cancellation *requirement*, not exclusion of an emergent shifted critical point: microscopic odd moments can be nonzero even if infrared symmetry emerges. More generally actual EA>.745 raises the direct R7 restoring contribution; with a bounded standardized fourth moment and S→0, ℓ≥τ+.745/6+m²/6+o(1). The unproved signed hidden conditional response still can cancel the restoration. No Gate D PASS or claim of a uniformly bounded χ here. New authorized R4 finite-burn observations are not used in this proof.
