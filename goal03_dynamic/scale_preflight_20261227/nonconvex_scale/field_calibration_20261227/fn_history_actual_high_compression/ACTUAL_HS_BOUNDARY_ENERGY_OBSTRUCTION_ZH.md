# 真物理 high Gibbs：HS boundary trace 的具体能量障碍与真 resolvent 待付项

数学-only，继承 `ACTUAL_HS_SHIFT_BOUNDARY_LOCALITY_ZH.md`。Actual even translation-invariant high conditional Gibbs at x_low=0, scaled ψ=y/√R, V=R³, ũ=u/R positive bounded away from0 and ∞ as physical u=R/3, r̃=r/R² bounded, high Hessian ≥c V. No Gaussian Wick, no samples. This is not a counterexample to the specific Poisson solution; proves current general gap+energy assumptions do not force weighted boundary traces small.

## 1. Uniform actual directional variance (upper AND lower)

On high coefficient space ψ, U=V[<ψ,(K'+r̃)ψ>/2+ũ∫ψ⁴/24], K'=K/R². By actual BL/strong convexity, Var<d,ψ>≤||d||²/(cV). Translation invariance gives E ψ(z)²=E||ψ||²=O(1), evenness Eψ=0. For arbitrary real unit d,

    E∂_d²U = V[<d,(K'+r̃)d>+(ũ/2)∫Eψ² d(z)²] ≤ C V.

Integration by parts gives E[<d,ψ> ∂_d U]=1 and E(∂_d U)²=E∂_d²U, so Var<d,ψ>≥1/(CV). Thus actual covariance matrix lies between c'/V and C'/V times identity. This uses finite actual quartic confining tails and genuine high gap; not passive Gaussian substitution.

## 2. Explicit actual field vector with nonvanishing boundary trace and bounded all existing energy prices

Fix nonzero low shift a. Let B_+= {k in H: k+a outside H} near outer physical cutoff; for fixed primitive/nonprimitive a actual lattice-line count gives b_+=Θ(R²) (outer ball loss, shell includes boundary). Take real projection B=B_+∪(−B_+), rank b=Θ(R²), and define

    w_B(ψ)=sqrt(V/b) P_B ψ.

It is a gradient of an even quadratic functional, odd under ψ→−ψ, translation-equivariant, and is a legitimate smooth form-domain test. On μ, ||w_B||² bounded above and below by actual covariance matrix bounds. Its D energy

    E<w_B,D w_B> = V^-1 E||∇_ψ w_B||_F²
       + E<w_B,(K'+r̃) w_B>+(ũ/2) E∫ψ²|w_B|²

is O(1): first term=(V/b)b/V=1 exactly, second bounded, third by strong convex subGaussian concentration of each linear point functional. Indeed Eψ(z)^4≤C, E|w_B(z)|^4≤C uniformly (complete Fourier kernel size and scale); integral normalized volume. Same gives global vector Lp norms bounded for any fixed p using Jensen.

Set ζ=Q M_{e_a} w_B, the leaked shifted boundary field. It contains an actual complex Fourier subset of B of cardinality≥b_+; covariance matrix lower bound therefore E|ζ(z)|²≥c0 uniformly, by translation invariance. Its fourth moment bounded (real/imag linear components). Even scalar ψ(z) marginal is logconcave and has variance≥c1, hence P(|ψ(z)|≤δ)≤Cδ. Elementary proof: density even logconcave with maximum M, first t where f(t)=M/2 has t≤1/M from normalization; logconcavity yields f(s)≤M2^{-s/t} for s≥t, hence variance≤C/M² and positive variance bounds M. (Strong logconcave smooth marginal suffices.) Consequently

    E[|ζ|² 1_{|ψ|≤δ}] ≤ (E|ζ|⁴)^1/2 P(|ψ|≤δ)^1/2 ≤C√δ.

Choose δ>0 fixed small so RHS≤c0/2; Eψ²|ζ|²≥δ² c0/2 at all spatial points. Therefore

    ũ E∫ψ²|Q M_{e_a}w_B|² ≥ c*>0

for this sequence on the **actual** nonGaussian Gibbs. It meets uniform D energy, parity, translation-equivariance, vector moments, explicit physical high gap, yet its weighted boundary leakage does not vanish. This disproves any inference from just these properties to boundary locality. It is NOT the actual w=D^-1∇Z; indeed source overlap <w_B,∇Z>=2 sqrt(V/b) E||P_Bψ||²=O(sqrt(b/V))→0. Must use actual operator/source coupling rather than dimensional boundary arguments.

## 3. Exact specific mass-Poisson boundary energy identity

For real actual w=D^-1 g, g=∇Z0=2ψ (or complex shifted quadratic gradient source, taking real parts), let E_B be lost-boundary projection (can use symmetric B for real field). D0=−L_ψ/V+K'+r̃ commutes with E_B; only positive multiplication cψ² couples modes. Test D w=g against E_B w:

    E_Bnergy := V^-1 E||∇_ψ(E_Bw)||_F²
              + E<E_Bw,(K'+r̃)E_Bw>
              +(ũ/2) E∫ψ²|E_Bw|²
       = E<E_Bw,g> − (ũ/2) E∫ψ² (E_Bw)·((I−E_B)w).

Source term O(sqrt(b/V))=o(1) by actual quadratic source boundary variance and ||w||≤C. Same for cubic source via earlier BL boundary gradient estimate (projection of ∇C is Fourier quadratic coefficients). Therefore a sufficient (and via this energy balance, essentially necessary for full boundary energy vanishing) condition is

    negative part of E∫ψ² (E_Bw)·((I−E_B)w) = o(1).

This is a signed quartic boundary/bulk cross correlation of the **specific** Poisson-gradient solution, not generic field concentration. It may be negative because orthogonality is unweighted L², not weight ψ². Formula gives exact target and shows how an actual proof could close: demonstrate asymptotic weighted block decoupling on this response direction, not all vector fields. The same identity for P_B z. Shifted weighted trace requires Q M_a w (phase shift of boundary field); multiplying by unit modulus preserves spatial weight for one-direction leakage, so estimates on exact lost subset give the earlier criterion.

For mass source g=∇Z0, w=∇Φ, −L_ψ Φ=V(Z0−EZ0), exact derivative identity from Witten commutation. Thus negative cross term is a mixed split gradient of actual scalar mass Poisson solution. Finite susceptibility V Var Z controls its total D energy only. Standard radial SD says E(ZK+rZ+uQ4/6−n)F=E y·∇F; applied to Φ or derivatives it connects full mass response moments but introduces differentiated potential/cross terms, and does not sign this specific split. No established estimate of the required negative part. In particular energy-domain counterexample above prevents a proof ignoring the actual equation.

This is concrete unresolved condition, not proof that actual w trace fails. No physical locality, no Jp scaling, no Gate D claim. No new samples.
