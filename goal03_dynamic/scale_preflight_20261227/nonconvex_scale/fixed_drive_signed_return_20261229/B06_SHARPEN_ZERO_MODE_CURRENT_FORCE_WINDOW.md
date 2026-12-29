# B06 — improve the actual zero-mode current square from V⁻⁸ to V⁻⁵
2026-12-29. Original fixed physical drive, zero field, bounded τ, same moment/Fisher envelopes as B06_POLYNOMIAL_ACTUAL_ZERO_MODE_CURRENT_LOWER.md (4e3f0e73bdff76d8c69eab5f3d18e0e93e4c604d). All proof and analysis only.

## 1. Exact dichotomy by the true b_q energy
Write f_q=−∂qlogρ, c_q=I_q/V, Λ=−E∂q b_q=τ+E∫ψ²/6. The true current v_q=b_q+f_q/V obeys
 E v_q²=E b_q²+c_q/V−2Λ/V.
This uses E[b_q f_q]=E∂q b_q=−Λ, not an affirmative sign assumption for v_q. Since Λ has a uniform upper Λ_max in this window, if V E b_q²≥2 max(Λ_max,0)+1 then E v_q²≥1/V. This branch already proves a stronger lower bound. Otherwise
 V E b_q²≤C_b
 uniformly, *without* assuming conditional mean stationarity or small current.

## 2. Expand the slice interval in the complementary branch
Use the previous exact slice-matched comparison and compact weak residual identity (2). In the lower-force branch select the q slice with an additional smooth cutoff
 ζ_*(η)=χ₁(∫η⁴/K₀) χ₂(V b_q(q_*,η)²/L₀²)
 where both χ are 1 on [0,1] and zero on [2,∞), nonnegative. Markov with VE b_q²≤C_b and Cauchy using E G²≤M prove that the G-weight lost from excluding |b_q|>L₀/√V is ≤sqrt(M C_b)/L₀, hence can be made less than g₀/8. Together with the earlier quartic and q cutoffs, choose fixed K₀,L₀,M₀ so E[G ζ_q(η)1_{|q|≤M₀}]≥g₀/2. There exists q_* in that range with ∫ζ_* G ρ(q_*,η)dη≥g₀/(4M₀).
The cutoff ζ_* is held fixed as a function of η in the continuity test at every q. It is not a conditional measurement or a change in the physical experiment.

Now choose ℓ=V⁻¹/². On the cutoff support |b_q(q_*,η)|≤√2 L₀/√V, and ∂q b_q=−τ−q²/6−A/6=O(1). Thus |b_q(q,η)|=O(V⁻¹/²) on the entire slice interval, so V∫ b_q dq=O(1) and the comparison ratios E(q)/E(x) stay uniformly bounded. This enlargement uses actual drift concentration ensured by the exact energy dichotomy; not a guess about critical shape.

## 3. Pay the increased derivatives
The same f=w ζ_*/E, now w(q)=−φ'''((q−q_*)/ℓ), satisfies the exact identity
 2|a|ℓ⁴ (∫φ) ∫ζ_* G ρ(q_*,η)dη ≤ E[|v_q|K(q,η)]
 with K as previously defined.
On the cylinder supporting the new test:
- As before ||b_H||, ||∇η χ₁||=O(√V), and Δη χ₁=O(V).
- ||∇η b_q(q_*,η)||=||a∇ηG−q_*∇η A/6−∇η C/18||=O(1) by the L4 cutoff. Δη b_q=O(V) from original trace counts. The derivative of the scalar function χ₂(V x²/L₀²) is O(√V), its second derivative O(V), uniformly on its support. Thus ||∇η χ₂||=O(√V) and Δη χ₂=O(V^{3/2}). Product cutoff has those same upper orders.
- ∇ηlog E=O(Vℓ)=O(√V), Δηlog E=O(V²ℓ)=O(V^{3/2}), ∂qlog E=V b_q=O(√V), ∂q²log E=O(V). Also w'=O(√V), w''=O(V).
- E and 1/E are O(1) where ζ_* or its derivatives are nonzero. Hence ||∇η f||=O(√V), Δη f=O(V^{3/2}), ∂q f=O(√V), ∂q² f=O(V). Actual b_H·∇η f=O(V), b_q∂qf=O(1), D₀Δf=O(√V). It follows ||Lf||∞≤C V and K≤C V ℓ=C√V.

Substitute the slice lower bound into the exact pairing: E|v_q|≥c ℓ⁴/√V=c V⁻⁵/². Squaring gives E v_q²≥c² V⁻⁵. Combined with the high-force branch of §1:
 **Eρ v_q² ≥ c_* V⁻⁵ = c_* R⁻¹⁵ under the original fixed nonzero drive on the bounded mass window, sufficiently large R.**
The result is independent of whether the system actually reaches a critical point. It is strictly stronger than the previous V⁻⁸ square lower. Constants depend on the fixed physical drive and mass window but not R. No claim of optimal exponent. The L1 bound V⁻⁵/² holds in the low-force branch; retain V⁻⁴ in general from the previous proof.

## 4. Gate scope
This is a nontrivial polynomial lower bound on true zero-mode stationary probability velocity, obtained using the nonlinear quartic coupling, the original active shift invariance and the moment envelopes. It does not constrain the sign of the actual B₀ cancellation, prove ξ or relaxation divergence, give the directional inverse-energy upper for B07, or transfer to a finite noisy movie. Those remain distinct. In particular the exponent 15 is only an extremely conservative microscopic lower-bound exponent, **not** the desired information exponent. Gate D OPEN.
