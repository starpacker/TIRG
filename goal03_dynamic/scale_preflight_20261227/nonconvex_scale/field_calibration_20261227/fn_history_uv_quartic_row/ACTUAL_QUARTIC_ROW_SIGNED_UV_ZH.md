# Actual quartic Jacobian high-row: uniform signed/negative-Sobolev alternative without local sixth

范围：原 actual stationary sharp spherical Fourier Galerkin、固定物理 drive，既有 actual radial/gradient/potential 矩。数学 smooth reference tensor only, not changing physical projection. No new physical sample, no confirmation, no true Q2 inverse or Gate D claim. Goal is exact uniform physical-scale estimate without assuming ball Lp multiplier.

## 1. Independent audit of root ACTUAL_LIE_HODGE_RESIDUAL_AND_UV_MOMENTS

Let actual w=∇logρ, v=b−w, δρ=weighted de Rham adjoint. δρv=0. With (dv)_ij=∂i vj−∂j vi,
(δρ dv)_j=−Δvj−w_i ∂i vj−(∂j w_i) v_i
=−L† vj−(Db v)_j because L†=Δ+(w−v)·∇ and Db=Dw+Dv. Correct exterior signs and Q1*=L†+Db. Q1 L Lie on covectors=L+Db^T; Q2=L+Db^T ω+ωDb (covector antisymmetric), de Rham commute; true ρ adjoint δρ Q2*=Q1*δρ, so −Q1*v=δρ db. All inverse/semigroup need domain/finite-time tails as stated. Residual of S_G solves −Q1*(v−δρS_G)=δρ(db+Q2*S_G). Since S_G linear, Q2*−Q_G2 produces physical reverse drift δb−2v and full actual Dδb compositions. Correct; Gaussian reference inverse not true.

Deterministic gradient estimate: M=∇φ⊗∇φ, div(|∇φ|²∇φ)=∇φ·[div M+½∇tr M]. For Fourier q aligned axis1, Frobenius operator M↦Mq+(tr M)q/2 has squared norm 11|q|²/4 (first component coefficients1.5,.5,.5; transverse1). M bandwidth2R, hence A∇=∫|∇φ|⁴≤sqrt(B∇)sqrt(11 Kmax A∇) by periodic IBP; divide yields A∇≤11Kmax B∇. Thus actual stationary gradient and potential estimates O(R⁵) correct under provided |r|,|H| physical bounds and E Z=O(R), trace Δ_U=TrK+rN+(uN/2)||φ||₂². No Gaussian measure assumed. Finite stationary moment justification via Lyapunov/cutoff required and separately established.

Smooth reference high active Jacobian proof: in fixed p row, high q shell |p−q|≥ηR; θ factors (symmetric smooth in p,q,p−q) remove a sharp intermediate sum, high denominators ≳η²R². Symbol scaled derivatives on compact set bounded, absolute Fourier expansion, no sharp Lp projector. Fixed-p inner S order0 multiplier ratio (Kp−K_(p−l))/(a_p+a_(p−l)+a_l) decomposes −½ plus at-most-linear over shifted massive quadratic; shifted heat resolvent on double torus has Lp-bound using ∫dt e^-ct gradient heat L1 kernel with t^-1/2 near0. Correct; nontrivial uniform active high-row ℓ2 bound. Smooth θ omitted forcing (1−Θ)db accounted. No errors found within stated scope.

Critical unresolved step: E||Pφ³||₂²=O(R³) DOES NOT imply E||φ³||₂²=O(R³), since sharp P orthogonal only on L2 and high harmonics of φ³ can be lost. I did not obtain proof or a deterministic bandlimited counterexample to the hoped-for inequality ||φ³||₂≲||Pφ³||₂. Do not assert failure of that stronger inequality without counterexample; no sufficient general argument found. Local stationary test ∫φ⁴ gives projected cubic gradient exactly, not full sixth (and higher local polynomial test gives cross pairing of various projections without established sign). A crude legitimate Bernstein upper is E∫φ⁶=O(R^{9/2}) from Q moment below and smooth reproducing kernel ||φ||6≲R^{1/4}||φ||4; not enough. General 3D ball Lp multiplier cannot be assumed. A short literature search did not supply the requisite exact inequality, so do not cite an unsupported one.

## 2. Available actual stationary moment E Q^{3/2}=O(R³)

Let Q=∫|φ|⁴, Z=||φ||₂². Since φ=Pφ, Q=〈Pφ³,φ〉. Thus Q²/Z≤||Pφ³||² (zero at Z=0). Hölder
 E Q^{3/2} = E[(Q²/Z)^{3/4} Z^{3/4}]
 ≤(E||Pφ³||²)^{3/4}(E Z³)^{1/4}=O(R³).
This was root's actual stationary conclusion, reused not newly claimed. It is exactly sufficient for mixed products controlled by three L4 factors in spatial L4/3. No pointwise L6 assumption needed.

## 3. New uniform true high-row L4/3 and signed test bound

Actual quartic Jacobian D b_Q on Fourier is −(u/2) (φ²)_(p−a). Write S^sm=Θ S_G reference only, physical unchanged. For fixed low p and high q (|p−q|≥ηR), define F_R(q)= algebraically preconditioned row
 [(D b_Q) S^sm+ S^sm (D b_Q)^T]_{p q}/D_pq,
 D_pq=a_p+a_q+a_(p−q).
Here transpose means actual real orthonormal Jacobian (complex Fourier reflected convention). As in root smooth active-symbol proof, extend q to full lattice using a smooth high plateau ζ(q/R) equal1 on desired high shell (R large fixed p). Do not apply sharp outer projector in Lp. In first product, choose three input legs ℓ1+ℓ2=p−a, ℓ3=a−q; a elimination, all θ factors compact; scaled symbol after extracting u|g|/R² is smooth with fixed derivative bounds (on compact, D_pq and inner denominator ≳cη R²). The input support |ℓ_i|≤R set by φ, not extra sharp multiplier. Fourier series of smooth scaled 9-dimensional symbol has absolutely summable coefficients uniformly (integrate >9 derivatives), each term acts by 3 spatial translations and product (q orientation/modulation from p is unitary on Lp). Thus output inverse-Fourier function obeys
 ||F_R||_{L^{4/3}(space)}≤C_{p,m,η,θ} (u|g|/R²) ||φ||_4³.
No L6 enters; same proof as original L6→L2 bound except choose 1/4+1/4+1/4=3/4.

Second product S^sm (D b_Q)^T: the low-index inner denominator may be small; isolate order0 multiplier M_{p,R}(ℓ)=(Kp−K_(p−ℓ))/(a_p+a_(p−ℓ)+a_ℓ) with smooth θ factors from S. Fixed p,m shifted heat-kernel argument gives ||M_{p,R}φ||4≤C_{p,m,θ}||φ||4, including −1/2 constant. Rest high q denominator and smooth scaled factors as first. Again true output L4/3 bound. This route does NOT split off a full sharp constant Pφ³ and so avoids shifted boundary loss p≠0 entirely in its stated weaker norm. No sharp Lp.

Taking actual stationary E,
 E||F_R||_{4/3}² ≤ C (u²g²/R⁴) E Q^{3/2}
 = O(R²·R^-1·R^-4·R³)=O(1).
Here F_R is the full smooth extension; physical high row equals its restriction. For every random dual row Ψ(q) supported in original desired high shell (complex bilinear/reflection as appropriate),
 |EΣ_q F_R(q) overline{Ψ(q)}| = |E∫F_R(x) overline{Ψ(x)}dx|
 ≤ C (E||Ψ||_4²)^{1/2}.
The sharp outer projection is dropped exactly by pairing with supported Ψ, not applied in L4/3. This proves rigorous **actual signed uniform** residual payment for every uniform-L4 dual row, sufficient whenever actual inverse/Poisson pairing yields that space. It is not an unweighted row L² norm.

Concrete actual test class: Ψ=S^sm_{G,pq} restricted by compatible smooth high q plateau, then ψ(x) = modulation/conjugation of g M_{p,R}φ with smooth order0 multipliers, so E||ψ||4²≤C g²(EQ)^{1/2}=O(1). If additionally sharp outer q restriction is required, do NOT infer ||P_shell ψ||4≤C: instead use Ψ smooth plateau supported entirely inside desired shell and original W_R, with θ q factor already zero outside; select exact support without sharp multiplication, or price using weighted norm below. Thus actual signed overlaps with admissible smooth reference row / smoothly rate-damped reference row have uniform bound. Any arbitrary true-resolvent dual test needs its own spatial regularity proof.

## 4. Stronger weighted ℓ2 estimate with extra rate power

For η(q) in physical high shell, choose smooth frequency reproducer with radius 2R. Standard Nikolskii (convolution kernel L^{4/3}, derived by smooth Fourier scaling) gives ||η(x)||4≤C R^{3/4}||η(q)||₂. No ball Lp statement (input already bandlimited, reproducer smooth). D_pq≥cη R², so for α≥0,
 ||D_pq^-α η||_{L4}≤C R^{3/4−2α}||η||₂.
Apply duality for each X (then square expectation) to F_R in L4/3 and η of unit ℓ2 supported physical shell:
 E||D_pq^-α P_shell F_R||₂² ≤ C R^{3/2−4α}.
 α=3/8 yields O(1), i.e. actual quartic high residual already preconditioned one D^-1 can be controlled in additional weak Fourier rate norm D^-3/8 (spatial H^-3/4).
 α=1/2 yields O(R^-1/2), vanishing. This is true actual ρ expectation uniform bound. It says if actual inverse or signed projection has at least this extra rate-weighted spatial regularity relative to root algebraic preconditioner, full local sixth moment can be bypassed. Without it, cannot infer unweighted L² row bound, nor uniform low-mode current H^-1, true time normalization, any θ.

Equivalent formulation: row dual actual condition E sum_q D_pq^{3/4}|Ψ_q|²≤const suffices, or a bona fide uniform L4 bound without weight. Existing true passive Poincare/Bochner and Gaussian rate denominators cannot be transferred to actual steady Q2 inverse by assumption; if one builds an actual test with true signed energy providing additional half power, this specific residual no longer bottleneck. For unrestricted physical H^-1 tests, only ℓ2 control of ∇f alone may hold, so stronger sixth or other route still necessary. Low-shell and actual tangent-flow/terminal terms remain open.

## 5. No-go on existing assumptions alone, next actual proof

Sharp projection controls cubic only in W_R. For arbitrary bandlimited φ, frequencies up to3R appear in φ³. Constant term at p=0 may exploit Pφ³ exactly but shifted boundary p≠0 introduces a thickness |p| shell; bounding its Fourier coefficients by ||φ||_3³ and counting O(R²) loses scale. No proof that these components or bilinear Jacobian symbols vanish or can be uniformly controlled in raw row L2 through E Q^{3/2} alone. Our smooth trilinear L4/3 route bypasses this only for signed/weighted tests; no claim it proves full local sixth. Need prove actual inverse row dual ≥3/8 extra rate regularity, or independently obtain local sixth via true stationary moment/other deterministic coercivity. Active stationary density unknown, no equilibrium substitution or LSI guess. Retain no actual strict Gate D.

Addendum: root subsequent ACTUAL_WEIGHTED_POTENTIAL_MOMENTS_AND_QUARTIC_ROW_ZH.md establishes actual E Q²=O(R⁴) and E Q^{3/2}=O(R³) with weighted moment proofs, plus partial shifted boundary progress. The above weak signed estimate can use either route to Q^{3/2}; the stronger Q² moment does not by itself give local sixth. Actual Q2 inverse, requisite dual regularity, low shell and terminal still unpaid.
