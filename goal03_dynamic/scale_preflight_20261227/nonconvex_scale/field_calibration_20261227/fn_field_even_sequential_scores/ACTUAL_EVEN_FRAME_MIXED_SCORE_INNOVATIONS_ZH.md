# 真固定驱动 even b,c 五帧：实际 sequential filter tangent 与 mixed-square-root 观测创新

Pure mathematics, original h=.004, five frames Y_0,…,Y_4, original detector, even b,c powers/characteristic readout. λ,θ exact stationary homotopy in `fn_field_actual_even_mixed_homotopy/ACTUAL_EVEN_MIXED_HOMOTOPY_Hellinger_ZH.md`: ρ_{σλ}=ρ_s(1+σλd), b=D∇logρ_{σλ}+θ(λV_s+σV_a)/(1+σλd), original at (1,±1), pure-odd edge λ=0 and reversible θ=0. For even Y, sign mixture equals either sign-arm observation; can fix +σ in formulas (or carry static label in latent filter). All conditional likelihoods actual intermediate law, no Gaussian substitution of path, no physical integration, no 512 replays or confirmation. Need finite-R tangent/domain and endpoint integrability as previous report; not assume critical uniform.

## 1. Sequential actual likelihood tangent: normalized filter only

Let π_k^- predictive probability law of hidden full X_{t_k} given observed y_{<k}, π_k^+ posterior after y_k. Same original independent detector across frames, density g_k(y|X) with no λ,θ dependence; for fixed history/observations suppress parameters. Transition K=P_h^{λθ}, true finite-time Markov kernel on latent state. Define signed measure tangents π_a=∂_a π, a=λ,θ, mixed π_{λθ}=∂λ∂θ π at fixed numerical observation history. Normalized π mass1 ⇒ each tangent and mixed tangent mass0. Initial π_0^-=ρ_{σλ} actual stationary, π_{0,λ}^-=σρ_s d, π_{0,θ}^-=0, π_{0,λθ}^-=0.

For k≥1 actual prediction and exact tangent propagation:
    π_k^- = π_{k−1}^+ K,
    π_{k,a}^- = π_{k−1,a}^+ K + π_{k−1}^+ K_a,
    π_{k,λθ}^- = π_{k−1,λθ}^+ K +π_{k−1,λ}^+ K_θ +π_{k−1,θ}^+ K_λ +π_{k−1}^+ K_{λθ}.
At k=0 and later observation, ℓ_k=π_k^- g_k(y_k) actual per-frame likelihood. Define **conditional first and mixed density scores**
    s_{a,k}=(π_{k,a}^- g_k)/ℓ_k,
    z_k=(π_{k,λθ}^- g_k)/ℓ_k.
These use normalized tangent, so **E[s_{a,k}|Y_<k]=E[z_k|Y_<k]=0** by ∫dy g_k=1, no independent-frame assumption. Mixed log-likelihood score is z_k−s_{λ,k}s_{θ,k}, whose conditional mean is minus c_k=E[sλ,k sθ,k|hist]. Explicit update:
    π_k^+ = g_k π_k^-/ℓ_k,
    π_{k,a}^+ = g_k π_{k,a}^-/ℓ_k −s_{a,k}π_k^+,
    π_{k,λθ}^+ = g_k π_{k,λθ}^-/ℓ_k −sλ,k g_k π_{k,θ}^-/ℓ_k
                  −sθ,k g_k π_{k,λ}^-/ℓ_k +(2sλ,k sθ,k−z_k)π_k^+.
Every term preserves zero mass by direct integration. No dividing by bare hidden density ratio from original law; actual observed ℓ positive due detector. Small ℓ may still cause large conditional scores; weighted likelihood moments not assumed.

## 2. True fixed-h latent kernels and interval path-score form

As earlier b derivatives A=∂λ b, v=∂θ b, C=∂λθ b, define differential insertions Lλ=A·∇, Lθ=v·∇, Lλθ=C·∇. True Duhamel at fixed h (not time Taylor):
    K_a=∫₀ʰ P_{h−t} L_a P_t dt,
    K_{λθ}=∫₀ʰ P_{h−t} L_{λθ} P_t dt
     +∫_{s,t≥0,s+t≤h} [P_{h−s−t} Lλ P_s Lθ P_t +P_{h−s−t} Lθ P_s Lλ P_t] ds dt.
All left/right semigroups actual intermediate; no clamped invariant replacement. These formulas may be established smooth compact in finite-R then localized; exact conditional filter mixed score instead of global semigroup L² bound.

Equivalently when tangent measures AC, write latent normalized posterior tangent densities u_{a,k}=dπ_{k,a}^+/dπ_k^+, u_{λθ,k} same. On segment k≥1 from previous hidden posterior, path first scores M_{λ,k}, M_{θ,k} are true martingale integrals over h with zero initial drift sensitivity (previous posterior sensitivity carried in u). Actual segment mixed density score B_k=Mλ Mθ+∂λ Mθ, where quadratic variation cancels as prior full path mixed martingale (with C insertion). Then the exact per-frame innovations are
    s_{a,k}=E[u_{a,k−1}(X_{t_{k−1}})+M_{a,k}|Y_≤k],
    z_k=E[u_{λθ,k−1}(X_{t_{k−1}})+u_{λ,k−1} Mθ+u_{θ,k−1} Mλ+B_k|Y_≤k].
Conditional on past actual Y, path expectation is actual predicted state with detector. Thus source contains propagated hidden tangent **and** new reached mixed bracket, not just fresh frame martingale. After observing y_k, tangent density u_a^+ = u_a^-−s_{a,k}; mixed density u_λθ^+=u_λθ^-−sλ,k uθ^-−sθ,k uλ^-+2sλ,k sθ,k−z_k. Hidden residual is centered, but may persist to later frames. This provides operational conditional quantity for mathematical proof, does not prescribe simulation.

## 3. Orthogonal innovations for exact observed mixed square-root score

Let S_{a,<k}=Σ_{j<k}s_{a,j}, S_a=Σ_{0}^4 s_{a,k}. Actual full observed density p=Πℓ, p_a/p=S_a, p_{λθ}/p=Z. Product differentiation exact:
    Z=Σ_k J_k,
    J_k=z_k+ S_{λ,<k}s_{θ,k}+S_{θ,<k}s_{λ,k}.
Each J_k conditional mean0, so actual observed **mixed density score** is martingale sum: ||Z||₂²=Σ E J_k² when finite. No global latent mixed score moment or independent frames. For mixed square-root amplitude derivative prior homotopy uses Z−½ Sλ Sθ. Since Sλ Sθ=Σ(sλ,k sθ,k+Sλ,<k sθ,k+Sθ,<k sλ,k), define centered innovations
    M_k=z_k−½sλ,k sθ,k+½Sλ,<k sθ,k+½Sθ,<k sλ,k+½ c_k,
    c_k=E[sλ,k sθ,k|Y_<k].
Then E[M_k|hist]=0 and exact
    **Z−½ Sλ Sθ =Σ M_k−½ Σ c_k**.
Predictable conditional covariation Σ c_k cannot be omitted or assumed independent of future martingale increments. Therefore
    ||Z−½ Sλ Sθ||_{L²(p)} ≤ (Σ E M_k²)^(1/2)+ ½||Σ c_k||₂.
This bound uses only five actual observed innovations and their predictable conditional mixed covariation; if integrability fails use explicit infinite fee. Previous square-root endpoint rectangle then pays
    √H_even ≤½∫₀¹∫₋¹¹ [√Σ E M_k²+½||Σ c_k||₂] dθdλ.
No endpoint density ratio or global path Fisher. It is not full KL unless conditional saturation tail separately paid. Minimal sufficient direction-wise actual norm per intermediate law above; easy but stronger interface if each z_k=O(p_R J_R) L2, sλ,k=O(p_R) L4, sθ,k=O(J_R) L4 then finite-frame mixed cost O(p_RJ_R), preserving source normalization. Can instead pay mixed products and signed M_k directly; no requirement independent errors or global score budget. Actual ∂λ,∂θ amplitudes must be tied to independently physical p_R,J_R, not define them by observed innovation.

## 4. Exact even b,c special cancellations and exact remaining frame fees

Original measured power from circular complex Gaussian detector has g(y|X_i) depending only on S_i=|X_i|² (noncentral exponential/χ² kernel); if corrected gain gives complex variance ν, g(r|S)=ν^-1 exp(−(r+S)/ν) I_0(2√(rS)/ν), r≥0. Thus power frame invariant under sign inversion and independent phase rotations of each readout, ∇_X g radial only on visible b,c. Actual initial stationary πρλ differs by odd σλd and is θ-independent, so **entire initial even observation ℓ0 independent of λ,θ, sλ,0=sθ,0=z0=c0=M0=0** for all λθ. Initial *hidden* πλ^+ odd generally nonzero; cannot drop it from prediction. Sensor full raw complex phases do not inherit all this cancellation (raw sign translation special A separate).

At λ=θ=0 reversible even generator DΔ+D∇logρ_s·∇ commutes field inversion. ∂λ b|0=Dσ∇d and ∂θ b|0=σV_a are even vector fields, so their operator insertions map even tests to odd. Detector even, base predicted/posterior measures invariant. Initial λ tangent odd, θ zero; propagate via parity ⇒ all first-order tangent measures odd, **sλ,k=sθ,k=0 at every frame at (0,0)**, but mixed tangent even, not generally zero. At this corner M_k=z_k, c_k=0; mixed square-root norm² precisely ¼Σ E z_k². This is exact mixed weak derivative at actual parity reference, no assumption it transfers to original fixed-drive endpoint. Extended λ negative: ρ_{σ,−λ}=ρ_{−σ,λ}, v_{σ,−λ}=−v_{−σ,λ}; even observation p_{−λ,θ}=p_{λ,−θ}; simultaneous parity selection does NOT force mixed source vanish. At λ=0 pure odd entire movie p_{0,θ}=p_{0,−θ}; θ derivatives at θ≠0 can be nonzero (odd in θ). At true λ=1 no extra per-frame zero follows merely from power parity.

Direct insertions on bare g_k use radial source components, so if f(Y_k) characteristic of power then L_a E[f|X] involves only visible radial source. But true P_t g and propagated π tangents generally depend on all hidden modes/inter-shell currents; L_a P_t g not radial and memory of earlier frames nontrivial. Thus precise unpaid new fees are actual z_k and conditional cross-products in M_k,c_k from predicted filter tangents, particularly hidden odd first-order residual u_a and their cross with reached generators. Old static eigenshell KL and single conditional H^-1 comparison don't bound this nonlinear filter transport; clamped shell ν may not equal actual high conditional with low flux. No inference of uniform pJ or Gate D. No physical acquisition.
