# B06 — polynomial lower bound on actual zero-mode current with no density derivative
2026-12-29. Original M1, fixed nonzero physical a, zero field; all real Fourier coordinates in the original cutoff ball. Builds on f7b8e1bb68341ca0cbcab23d304ea8a155dba51e. No new trajectories, no confirmation, no weak-drive or comparator. The bound is deliberately weak in R but polynomial, and is on actual microscopic current (not on camera information).

## 1. Weak residual identity without a reference density-derivative bound
Use V=R³, physical diffusion D₀=1/V, q,η,U,G as in the companion nonvanishing proof. Fix a real q_* and a positive ℓ. Define
 E(q,η)=exp{−V[U(q,η)−U(q_*,η)−a(q−q_*)G(η)]},
 ρ₀(q,η)=ρ(q_*,η) E(q,η).
ρ₀ is just a slice-matched comparison, not an invariant probability law. Its zero-coordinate current vanishes; its hidden current V_H0=aB_H−a q∇G−D₀∇ηlog[ρ(q_*,η)exp(VU(q_*,η)−aVq_*G)] has divergence residual
 L^†ρ₀=−ρ₀ P₀(q,η), P₀ a polynomial of degree≤3 in q, with unique cubic coefficient aVG/3 as proved in the companion theorem.

Let φ be a nonnegative smooth bump with compact support in (0,1), ∫φ>0, w(q)=−φ'''((q−q_*)/ℓ), and ζ(η)≥0 a smooth compact cutoff. Take the *explicit* test f(q,η)=w(q) ζ(η)/E(q,η). It depends on model parameters and physical potentials, not on derivatives of the true stationary density. Since f ρ₀=w ζ ρ(q_*,η) and the first three moments of w annihilate every degree≤2 polynomial,
 **∫ ρ₀ Lf=−2aV ℓ⁴ (∫φ) ∫ ζ(η) G(η) ρ(q_*,η)dη.**       (1)
All integrations are over a compact cylinder for the test. The original stationarity gives ∫ρ Lf=0.

On q∈[q_*,q_*+ℓ], the exact actual marginal-current ODE in q is
 ∂q(ρ/ρ₀)=−V v_q ρ/ρ₀.
Integrate it from q_* at fixed η to obtain
 ρ₀(q,η)−ρ(q,η)=V∫_{q_*}^q v_q(x,η)ρ(x,η) E(q,η)/E(x,η) dx.
Substitution into (1) and Fubini give a direct actual current pairing, with no differentiation of v_q:
 **2|a|ℓ⁴ (∫φ) ∫ζ G ρ(q_*,η)dη ≤ E_ρ[|v_q| K(q,η)]**,  (2)
 where K(x,η)=1_{q_*≤x≤q_*+ℓ} ∫_x^{q_*+ℓ}|Lf(q,η)| E(q,η)/E(x,η)dq, zero outside the cutoff's support. More precisely the signed version uses Lf without absolute values and retains the sign −2a. It is valid for any smooth stationary density positive on this cylinder. No assumption of lower bound on the density in high dimension is needed.

## 2. Uniform polynomial bound under inherited physical moment envelopes
Take the original fixed-drive family on a bounded τ interval. Use the already established original-model moment/Fisher envelopes (see D-B06 worker FEEDBACK_ZH.md and Agent3 recovery.md): uniform E∫ψ⁴≤M, g=EG≤M_g, I_i/V≤C_F for all real Fourier mode directions. These follow from the bounded mass radial quartic and directional Fisher bounds; no critical scaling assumed. For the nonzero Fourier directions, stationarity integration by parts gives Var ψ_i≥1/I_i and translation symmetry gives zero mean. Consequently
 EG≥(1/(C_F V)) Σ_{i≠0}|k_i|²/R² ≥g₀>0 for all sufficiently large R
 by the original 3D ball Riemann count. Also G²≤(∫ψ²)²≤∫ψ⁴. Jensen gives E|q|⁴≤M and E∫η⁴≤16M. For large fixed K₀,M₀, let ζ(η)=χ(∫η⁴/K₀) with χ smooth, 0≤χ≤1, equal to 1 on [0,1], zero on [2,∞). Cauchy and Markov imply E[ζ G 1_{|q|≤M₀}]≥g₀/2, choosing constants independent of R. Hence for some q_*∈[−M₀,M₀],
 ∫ ζ G ρ(q_*,η)dη≥g₀/(4M₀).
This is only an analysis slice; no conditioning or alteration of the physical protocol.

Now take ℓ=1/V. On the cutoff's support ∫η⁴≤2K₀ and q stays bounded, hence |b_q|=|−U_q+aG|≤C independently of R. It follows that E(q,η) and its inverse are bounded by e^C on the interval, as is the ratio in (2).

We verify the required uniform Lf price. On this cylinder:
- N=#B_R=O(V). By Cauchy in the original Fourier ball, ||η||_∞≤√N ||η||₂=O(√V), and similarly the scaled spatial derivative ||D_sp η||_∞=O(√V). Therefore ||η³||₂ and |||D_spη|²||₂ are O(√V) using the cutoff's L4 bound and ||D_spη||₂≤||η||₂. The original hidden drift ||b_H|| is O(√V), including the actual projected active term, and the scaled Laplacian is bounded.
- ∇ηζ=O(√V), Δηζ=O(V). In fact ∇η∫η⁴=4Π_H η³, Δη∫η⁴=12(N−1)∫η² because the real nonzero Fourier basis squared sums to N−1. The second derivative term of the scalar cutoff is bounded by O(V) too.
- ∇η log E=O(1) because only q²A/12, q C/18 and a qG vary in η with q and Vℓ=1; ∇ηA,∇η C,∇ηG are bounded in L² on the cutoff. Δη log E=O(V): ΔηA=2(N−1), ΔηG≤2(N−1), Δη C=0 by the zero spatial mean and the constant basis-square sum. ∂q log E=V b_q=O(V), ∂q² log E=V ∂q b_q=O(V).
- w=O(1), w'=O(V), w''=O(V²). Therefore |b·∇f|≤CV and D₀|Δ f|≤CV. All cutoff derivatives vanish outside the closed compact support, and constants do not depend on N beyond the displayed powers.
Thus ||Lf||∞≤C V and K≤C uniformly, since its integration length is ℓ=1/V. All estimates concern the actual deterministic M1 drift and the test, not stationary density derivatives.

Combining (2) with the slice lower bound proves
 **E_ρ|v_q| ≥ c V⁻⁴ and E_ρ v_q² ≥ c² V⁻⁸**
 for fixed a≠0 on any bounded τ window with the cited moment/Fisher envelopes, at sufficiently large R. Equivalently R^-12 for L1 and R^-24 for the square. Constants depend on a, mass window and cutoff bump, not on R; the local pairing (2) is sharper and explicit. The powers are not claimed optimal. The proof distinguishes nontrivial current in the original interacting zero-coordinate from a generic nonzero total current or a first-order drive expansion.

## 3. Scope
This is a constructive polynomial nonvanishing theorem for a microscopic velocity in the original fixed-driven interacting family. It does **not** give the negative inverse-norm upper needed for the B06/B07 slowdown criterion, the covariance cancellation B₀=Λ, a lower noisy camera KL, or two critical exponents. The cameras do not directly read all hidden fields or the witness; the test must not be substituted for the original five-frame movie. A scale-useful strengthening would enlarge ℓ using the actual q-drift concentrated window and bound the same weighted kernel with signed cancellations, paying the actual low-history correction. Finite positive drive g_R stays the original physical drive and the confirmation set stays sealed. Gate D OPEN.
