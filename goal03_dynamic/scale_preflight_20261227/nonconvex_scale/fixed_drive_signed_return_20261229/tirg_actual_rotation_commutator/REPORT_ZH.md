# Original M1 exact rotational Ward for reached radial messages: remove whole spherical quartic mass, including outside-coordinate force

Source-only theorem, actual original active M1, D=1, normalized torus, physical g fixed. Select n=4 (b,c real quadratures) or n=8 (b,c,d,k when k=b+c retained). Let x be these real orthonormal coordinates, y all outside coordinates, U=|x|²/2, φ_L=Σ_i x_i e_i, φ_H=Σ_j y_j e_j. Each Fourier pair retained in x has one sine and one cosine, hence Σ_i e_i(z)²=n pointwise, including normalized torus. No rotation is made in simulator; rotations below are analytic derivatives on original state.

## 1. Exact spherical average of actual passive potential

Let H=½〈φ,(K+r)φ〉+(u/24)∫φ⁴ (plus original constant if any). For fixed U,y, average over the sphere in x. The elementary exact sphere moments are
  E_sph φ_L=E_sph φ_L³=0,
  E_sph φ_L²=2U,
  E_sph φ_L⁴=12n U²/(n+2).
Thus
  **H_rad(U,y)=H_H(y)+(r+Kbar)U+(u/2)U∫φ_H²+[un/(2(n+2))]U²,**
where Kbar=n^−1Σ K_i and H_H is the actual passive potential restricted to outside coordinates. H_an=H−H_rad. This removes the entire angle-independent quartic mass, not merely a selected high shell. In particular mixed quadratic anisotropy is exactly
  (u/4) xᵀ M(y)x, M_ij=∫φ_H²(e_i e_j−δ_ij), tr M=0.
Every entry involves only a fixed finite list of nonzero Fourier charges: the spatial zero mode of φ_H² cancels identically. This is not a bound on the remaining nonzero charges. Other anisotropy includes trace-free K, ∫φ_L φ_H³, ∫φ_L³ φ_H and the sphere-centered pure φ_L⁴, all retained.

## 2. Actual rotation differential, including original outside force

For Ω_ij=x_i∂_j−x_j∂_i, Ω U=0 and [Ω,Δ_{x,y}]=0. Its derivative matrix is constant skew. Consequently for any C² potential V (including its dependence on all y),
  [Ω,∇V·∇]=∇(Ω V)·∇.
For example, write Ω=a·∇, Da skew; ∇(Ω V)=(Da)ᵀ∇V+Hess(V)a, identical to the Lie bracket Hess(V)a−Da∇V. Hence [Ω,∇H_rad·∇]=0 **in full state space**: the outside-force terms produced by U∫φ_H² commute too. This is stronger than dropping common damping only in low-coordinate instantaneous generator. For exact original drift L=Δ−∇H·∇+g β·∇,
  **[Ω,L]=−∇(Ω H_an)·∇+g[Ω,β·∇].**
At any fixed R the actual stationary time reverse uses ρ, L†=Δ+(∇H−gβ+2∇logρ)·∇. Let ℓ=logρ+H (no weak expansion), then
  **[Ω,L†]=−∇(Ω H_an)·∇−g[Ω,β·∇]+2∇(Ωℓ)·∇.**
All actual log-score angular response remains; only the exact radial part of passive mass cancels. Because Ω kills every radial scalar, radial part of ℓ also disappears in this commutator.

One can analogously split β into its rotationally equivariant and non-equivariant parts by analytical spherical group averaging, with equivariant part commuting. We do not assume the remaining active bracket small or replace it by its average.

## 3. True reached radial messages, no explicit radial forcing and no diffusion commutator

The actual P_t and stationary P†_t preserve the original full dynamics; for either and a radial endpoint test U:
  **Ω P_t U= ∫₀ᵗ P_{t-s}[Ω,L] P_s U ds,**
and same with † and L†. Derivation by differentiating P_{t-s} Ω P_s U; domain can first be localized, then use finite-R polynomial moments, standard smooth semigroup weak formulation, or finite regularized times. This is exact for the endpoint total W=S_b+S_c by choosing n=4. The n=8 U is an analytic four-mode endpoint, not an extra detector; n=8 formula can also apply to angular test endpoints with initial term P_t ΩW rather than zero. All common mass cancellation remains true whichever endpoint chosen.

For any angular R (x·∇R=0, e.g. R_b=S_b/W for n=4), the Euclidean rotation sum identity
  Σ_{i<j} (Ω_ij f)(Ω_ij R)=|x|² Γ_x(f,R)−(x·∇f)(x·∇R)=2U Γ(f,R)
gives a concrete reached-angular message representation. Thus Γ(P_t W,R) can be rewritten using only **rotational commutators sourced by anisotropy and active non-equivariance**, with no radial mass OR diffusion commutator, in actual semigroup. Same for P† with the directional log-score term. In the signed weighted angular bridge, combine these actual expressions before estimating rather than charging both huge isotropic masses separately.

The remaining technical task is to bound the fixed nonzero charge M matrix, cubic anisotropy, active curl, directional score and propagated low feedback in the signed bridge. Previous high conditional moment bounds under bounded u do not directly apply to physical u_R≈R/3; no uniform negative power for these actual remainders is claimed. This exact rotational reduction does not prove Jp domination, θ, or Gate D. No new integrations or confirmation use.
