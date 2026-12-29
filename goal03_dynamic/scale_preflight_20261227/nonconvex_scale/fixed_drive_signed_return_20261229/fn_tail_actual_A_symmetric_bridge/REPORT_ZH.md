# Original R3 A hidden q symmetric finite-gap bridge: actual score-free comparison and missing off-block row

No new physical trajectories. Original passive Gibbs r=u=1, q=2b=(2,2,0), F=X_aX_c, G=X_b², h=.004. Actual semigroup error upper bound, not Gaussian prediction or finite-gap sign. Static determinant and correlated skew arm certified independently by root; symmetric arm unresolved.

Let V be J, λ or combined physical V_J+Vλ (actual drive orientation has overall minus). D=(A s)/2, As=δμV. Exact bilinear form without unknown score:

    B_D(f,E)=⟨f,D E⟩=(1/2) Eμ[V·∇(bar f E)].

## 1. Exact error decomposition

Set trial rates ℓ=K_q+2.5=74.5, λ_F=59, λ_G=41 (not actual eigenvalues). For f=X_q and E=F/G set R_f=(A−ℓ)f, R_E=(A−λ_E)E. Actual defects δ_f(t)=P_t f−e^(−ℓt)f=−∫₀ᵗe^(−ℓu)P_{t−u}R_f du and analogously δ_E(s). The insertion error consists of two one-arm and one mixed defect. Exact score equation and Hölder give

    |B_D(δ_f,E)|≤( ||VE||₂||∇δ_f||₂ + ||V·∇E||₂||δ_f||₂ )/2.

Mixed bound uses ||V||₂ (||δ_f||₄||∇δ_E||₄ + ||∇δ_f||₄||δ_E||₄)/2. Actual convex Gibbs Lp and gradient contraction follow Hess U≥I; dropping damping gives ||δ(t)||p≤t||R||p and ||∇δ(t)||p≤t||∇R||p. Normalized integral along t+s=h has one-arm factors h/4, mixed h²/12.

## 2. Directed norm ledger

True μ/γ≤9.665, Gaussian comparator s_k=(K_k+2.5)^−1 already certified (not actual latent law). Exact ordinary→Wick conversion of polynomials of degrees≤4 by all opposite-charge contractions (double contractions once). L² Gaussian sum ∏m_i!s_i^m_i; vector sum and homogeneous degree n Gaussian L⁴≤3^(n/2)L². Directed rational square-root guards. check.py prints exact rational fees and displays. Force coefficient −(K_p+K_l) for J; 9p·l+K_p+K_l for λ; 9p·l for combined. Coefficients combined *before* squaring; no independent force cancellation assumption.

| Physical source | F normalized error | G normalized error |
|---|---:|---:|
| J | .542405 | .803831 |
| λ | .390615 | .576398 |
| J+λ | .203075 | .302922 |

Combined source F one-arm fees .084144 and .108781 plus mixed .010150; G .136247 and .152190 +.014487. Still larger than actual static negative margins .01673969 and .000640942, respectively. Even if only E evolves (q fixed in rank-one insertion), fees .108781/.152190 too large. No sign follows; upper prices, not measured or actual large errors.

## 3. Exact targeted alternative (correlated symmetric response, not global score norm)

For fixed q, d_E(t)=B_D(q,P_t E), exact reversible propagation:

    d_E(t)=e^−λ_E t d_E(0) −∫₀ᵗe^−λ_E u ⟨P_{t−u}(Dq),R_E⟩du.

For r≥0 set r_u=r exp[−(λ_F−λ_G)u], H_r(u)=R_G−r_uR_F. Then

    d_G(t)−r d_F(t)=e^−λ_G t[d_G(0)−r_t d_F(0)]
       −∫₀ᵗe^−λ_G u ⟨P_{t−u}(Dq),H_r(u)⟩du.

Only missing one-leg error is single signed cross-resolvent in charge q even parity. Use actual even 23-quadratic block and (I−Π) symmetric-source row Dq, not merely generator residual. This response is score-free: (1/2)E[V·∇(bar q P_v H_r(u))]. At v=0 explicit degree≤6 stationary polynomial; combine coefficients before true Gibbs degree-six IBP, retaining quartic Ward controls. Not paid by existing quartic ledger. Two independently evolving legs also require odd-q row ⟨P_v(DE),R_q⟩ and mixed off-block.

Physical projected two-insertion term uses common middle K(b)=⟨q,P_b q⟩/P_q²≥0. At a+c+b=h integrand is K(b)[d_F(a) τ_G(c)−τ_F(a)d_G(c)] up to overall orientation, τ_E=⟨q,T P_t E⟩. Separately signed full-h integrals cannot be multiplied to infer sign over simplex. Sufficient: pointwise common ratio separator for d and τ at all t∈[0,h], consistent signs, swapping a,c under symmetric simplex measure; or directly integrate coupled residual with actual middle kernel. Root's new correlated full one-insertion skew integral is not that pointwise ratio certificate or full second-order A response. Off-q complement, stationary second score and endpoints remain unpaid.

No new samples, protocol changes, confirmation, or git push. Reproduce python -B check.py (existing source-only passive ledger; no physical integration). Gate D unchanged.
