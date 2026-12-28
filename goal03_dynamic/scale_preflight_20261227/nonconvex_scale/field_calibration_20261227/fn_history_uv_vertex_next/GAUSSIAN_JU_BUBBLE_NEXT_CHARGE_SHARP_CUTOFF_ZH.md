# Gaussian normal-ordered J–u bubble：扣除局域 φ² 后的 external-charge 依赖与 sharp cutoff

数学-only，继承 `NORMAL_ORDERED_J2U_LEADING_UV_GRADIENT_MATCH_ZH.md`。固定正 Gaussian mass r，K_p=9|p|²，q_p=K_p+r，s_p=1/q_p。取外部固定 low charges a=ℓ+m；R→∞，fractional shell H={αR≤|p|≤R}, 0<α<1。只分析 high bubble **瞬时 time-integrated coefficient**，不等同完整 finite h memory、actual interacting u=1 或临界 RG。No new physics.

## 1. Exact kernels simplify, and two external-charge channels

Outer J inner D (D=−:φ³:/6) 的 per ordered high pair p+q=a coefficient

    c_JD(p,q;a)=½(K_p+K_q)(s_p+s_q)/(q_p+q_q)
               =½(s_p+s_q)−r s_p s_q.

Outer D inner J，outer remaining low ℓ，pair p+q=m coefficient

    c_DJ(p,q;m)=[(K_q+K_m)s_q+(K_p+K_m)s_p]/(q_p+q_q)
               =2/(q_p+q_q)+(K_m−r)s_p s_q.

Both symmetric in p,q, at m=a=0 both equal c0(p)=K_p/(K_p+r)². Define C_JD(a), C_DJ(a) by respective exact high-pair mask sums. Effective low ordered bilinear vertex is C_JD(a)+½[C_DJ(ℓ)+C_DJ(m)] after sym in two incoming low legs. Thus leading local piece at all charges zero is 2Σ_H c0(p)=2Σ_H1/K_p+O(R^-1), φ² gradient, exact true finite-u field redundancy previously proved; it is not bare λ.

## 2. Sharp boundary leading |a| depends on which high mask is physically retained

Use shell lattice-line counts (primitive vector a decomposition): outer loss #{p∈B_R:p−a∉B_R}=π|a|R²+O(R), inner loss at radius αR =π|a|α² R²+O(R). Each lost/gained strip thickness O(1), weight c0(p)=1/(9R²)+O(R^-3) outer, 1/(9α²R²)+O(R^-3) inner. Therefore weighted losses individually π|a|/9+O(R^-1). Uniform for fixed a, fixed α. Beyond boundary, c_JD/c_DJ−c0=O(R^-3) pointwise odd first-order p·a plus O(R^-4). Sum odd term over symmetric full H exactly zero; deleting O(R²) boundary terms costs O(R^-1), and even residual over O(R³) terms also O(R^-1). Thus both kernels have same leading surface result:

* **both legs in H** (actual conditional elimination of a high pair within one shell): domain D_both(a)=H ∩(a−H). Lose outer strip and inner strip, so C(a)−C(0)=−2π|a|/9+O(R^-1).
* **one specified leg H, other in full ball B_R**: lose only outer strip, C_1(a)−C_1(0)=−π|a|/9+O(R^-1).
* **at least one leg H, both in B_R**: exact symmetric-kernel inclusion–exclusion C_union=2 C_1−C_both. Thus inner gain cancels weighted outer loss at O(1): C_union(a)−C_union(0)=O(R^-1). This was the mask used for full high-loop bookkeeping in prior report; it includes cross-interface pair with one retained low-ish leg, unlike clamped both-high elimination.
* **full ball with only outer cutoff**: the outer high-strip part of charge difference contributes −π|a|/9+O(R^-1). Total full-ball difference also contains finite low/intermediate momenta (r fixed), which are not bounded by the UV asymptotic and may alter/cancel that contribution. Do not claim complete full-ball nonlocality from outer strip alone.

After combining orientations, both-high shell surface vertex is

    −(2π/9)( |a| + (|ℓ|+|m|)/2 ) + O(R^-1).

Outer-only high strip has half this coefficient. Both orientations have same sign, so no cancellation across J,D orientations. The |charge| is nonanalytic at continuum zero and corresponds sharp-boundary fractional momentum, **not** bare smooth derivative λ operator. It is mask-generated: disappears at O(1) in at-least-one mask by boundary inclusion–exclusion (not because of physical parity). Even the nonanalytic vertex here is only instantaneous bubble, not necessarily whole physical observable after other shells/memory.

## 3. Subleading analytic derivative bulk and why it does not uniquely fix λ coefficient

For fixed p in symmetric H, let K=K_p, d=K_a−18 p·a, q=a−p. Taylor with r fixed and |p|~R:

    c_JD(p,a−p)−c0(p)=−d/(2K²)+d²/(2K³)+O(R^-5)+terms odd O(R^-5),
    c_DJ(p,a−p)−c0(p)=−d/(2K²)+d²/(4K³)+K_a/K²+O(R^-5)+terms odd O(R^-5).

More precisely r-dependent corrections of linear term O(R^-5), fixed a terms O(R^-6); the displayed d² includes odd cubic cross O(R^-5), irrelevant after symmetric sum. Remainder O(R^-5) uniform high shell, sum O(R^-2). Symmetric cubic lattice shell gives exact angular second moment Σ(p·a)² f(|p|)=|a|²/3 Σ|p|² f(|p|) by coordinate sign/permutation. Hence **fixed-domain bulk** analytic difference is

    JD: (K_a/6) Σ_H K_p^-2 + O(R^-2),
    DJ: (5K_a/6) Σ_H K_p^-2 + O(R^-2),

where Σ_H K^-2=(4π/81)(α^-1−1)/R+o(R^-1). Combined symmetric bulk vertex:

    [K_a/6 + 5(K_ℓ+K_m)/12] Σ_H K^-2.

Existing bare λ and J convention: Vλ convolution coefficient +(K_a+Kℓ+Km)/2 (gradient), VJ coefficient −(Kℓ+Km). Thus this **bulk-only fixed-p** derivative analytic piece decomposes into λ_eff=(1/3)Σ_H K^-2 and J_eff=−(1/4)Σ_H K^-2. It does contain the gradient derivative λ structure, as well as J. Relative to leading local φ² coefficient O(R), this analytic derivative bulk is O(|a|²/R²) suppressed.

BUT full mask boundary error at next order already O(R^-1), exactly comparable to these coefficients; even if leading |a| surface cancellation occurs for union mask, this does not give a unique analytic O(R^-1) vertex. Indeed expand instead in centered k=p−a/2 (K=9|k|², δ=K_a/4, B=9 k·a):

    c_JD≈1/K−2r/K²−δ/K²+B²/K³, angular external term K_a/(12K²),
    c_DJ≈1/K−2r/K²+3K_a/(4K²), angular external term 3K_a/(4K²).

Formal centered-domain bulk now λ_eff=(1/6)Σ K^-2, J_eff=−(7/24)Σ K^-2; differs because shifted domain/centered lattice contributes at same subleading order. This is not contradiction: neither bulk-only decomposition is the complete coefficient at sharp boundary. Need actual weighted second-order lattice/interface terms and mask-consistent definition to assign unique λ,J. Further, finite-time memory first duration moment of this J–u bubble summed over fractional shell also O(R^-1), so a fixed-h effective derivative operator cannot be obtained solely from instantaneous kernel at that order.

## 4. Physical conclusion

* Generated leading local φ² coefficient O(R) does not identify independent RG p_R, because at true u>0 it is exactly field-redundant in original nonzero Fourier camera.
* Sharp both-high shell has a nonanalytic surface charge term O(1), no across-orientation cancellation, incompatible with a bare λ derivative form; in full at-least-one bubble high mask this O(1) surface cancels by inclusion–exclusion.
* Analytic bulk derivative structure occurs only at O(R^-1), includes λ and J directions, but its full coefficient is not certified until next-order boundary and memory are paid. No proof that surviving physical derivative p dominates J², no transfer to actual u=1/nonGaussian from this reference.

This audit preserves all mask distinctions; no new samples, no Gate D PASS.
