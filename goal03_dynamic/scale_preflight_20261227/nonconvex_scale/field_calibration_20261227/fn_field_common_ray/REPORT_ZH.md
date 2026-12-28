# Actual A/B 同一局部 visible ray 的 current 与独立 physical mass/field response 非零重合

原 actual continuous stationary R3–6, same physical drive / original A/B cameras / original detector, no new physics. **定性 finite-R common local direction；仍是 far-tail existence + sufficiently-short-gap current，不是原 h=.004 finite movie、typical-field、统一幅度或 RG。** 避免误把不同极端方向的两个非零陈述拼接为共同证据。下一阶段明确转向 typical-field。

## A: exact common slice, distributional current caveat paid

Use actual A pure high c cosine ray and e(s)=e_c+s e_b, s small (b original conjugate equiv). fn_history_tail_a_projection/ACTUAL_TAIL_LIPSCHITZ_A_GRAPH_ZH.md proves actual conditional projected current t^-1 c_A(t e)→V1_A(e) in distributions on visible e away0, V1=(DB−D²χ3)_LH ξ0−∇_Lχ2 continuous. Its graph one-form β_e and scalar C(e)=χ2(x̄(e))+½ d_H^T H_HH^-1 d_H satisfy **β_e−d_e C=w·V1** pointwise by implicit minimizer derivative and chain rule (not only under null hypothesis):
 d C(w)=J_w·∇χ2+ξ0·(D²χ3 J_w)_H−½ J_w·D²G[ξ0,ξ0].
Subtract from existing β_e(w) to obtain V1·w.

On the plane e=(s,t0) along b,c, C homogeneous2, even under spatial translation flipping b preserving c (exists b,c independent), hence C(s,t0)=t0² f(s/t0), f C² even. ∂_c C(s,1)=2f(s)−s f′(s)=2f(0)+o(s²): exact quadratic coefficient zero. At pure c, G=α e, α=u/4, χ3 grad d hidden, χ2 homogeneous2. χ3 transport grad gives α(DBᵀe−2d)=H(d−B), and ξ0=H_HH^-1 d_H. Thus (DB−D²χ3)_{cH}ξ0=(d−B)·d/α; ∂cχ2=(||d||²−B·d)/α by χ2 transport. **V1_c(e_c)=0**. Existing exact β_c(s²) nonzero with β_c linear term zero, yields stronger pointwise **V1_c(e_c+s e_b)=g²/u C_R s²+o(s²)**,
 R3 54216/25, R4 182622087/19600, R5 −733805649/13175, R6 −226760023287/3822025.
Hence nonzero for every sufficiently small s≠0, not just somewhere far outside slice.

Our actual mass score tail theorem gives on same slice with phase cos:
 Eρs[dP_b+d′X term|A=t e(s)]/t² = ½ s[F_b(e(s))+H′ s]+o_t(1),
 F_b(e(s))=(g/u)D_bF_b^unit s+o_s(s), while c score limit near pure c =½[(g/u)F_c^unit+H′]+o_s(1).
The exact differences D_b F_b−F_c units are −234/5,−6084/35,+783/5,+670401/3910 for R3–6, all nonzero. Thus any fixed calibration H′:
 if H′+(g/u)D_bF_b^unit≠0, b response nonzero all sufficiently small s>0, and V1_c nonzero;
 if exactly canceled, c response pure ray nonzero and persists nearby s>0 where V1_c nonzero.
Quantitative normalized tail coefficient separation ≥half |difference|, no calibration choice can annihilate both. Choose such s, continuity gives same open visible neighborhood U in full six real coordinates with V1_c sign and chosen physical parameter response limit sign constant, hidden ∇χ3_H≠0, chosen spin coordinate positive. Conditional physical response expansion uniform on U (q1 uniform directions, true conditional moments, d→±1 saturation) gives actual physical signed response density sign there for sufficiently large t.

**Do not turn distributional current convergence into pointwise.** Fix nonnegative smooth χ with compact support U, ∫χ V1_c ≠0. Then t^-1 ∫χ(z)c_A,c(tz)dz→∫χ V1_c nonzero, so actual current measure ρ_A(o)c_A,c(o) not identically zero on tU. Direct latent positive test f(o)=χ(o/t)/ρ_A(o) gives nonzero integrated current (ρ_A positive continuous on compact); f bounded, and actual physical signed derivative density has constant sign on neighborhood, hence same f also nonzero physical response. If needed smooth compact f by uniform approximation within tU, both finite signed measure integrals continuous in sup norm. This is existence of a common local latent test, not pre-registered source-only numerical witness or lower magnitude. Neutral spin factor not needed to measure response there: chosen physical spin coordinate strictly positive, and underlying cos mass derivative contrast sign follows from nonzero leading F_b+H′s or F_c+H′, d′ term controlled.

## B: same prior physical score ray and actual current

B a=(1,0), b=(1,1), c=a+b=(2,1), e=e_c+ε(e_a+e_b). Root exact projected curl D_a V2_b−D_b V2_a nonzero R3–6. At pure c, V2_L=0 (source β,d not visible). Along two-mode (a,c), a spatial translation flips a,c; unique minimizer transforms as inversion and V2 quadratic even under inversion, so V2_a=0 identically there. Thus D_a V2_a=0; similarly D_b V2_b=0 on (b,c). Nonzero curl implies along common e_c+ε(a+b), at least a or b component has nonzero linear ε coefficient. Root true conditional c_B(te)/t²→V2_L(e) pointwise uniform compact e, so same ray actual current has sign. Our previous actual physical mass score overlap ray exactly this one (positive D_b M_a and χ3 Hess_ab nonzero), hence choose positive local bump witnessing both. True B odd-sector may be projected separately with R_B; common scalar test for total current need not be parity-pure and no assertion same parity-pure scalar witnesses both.

## Same Gaussian detector effective test, without pushing far-tail asymptotic through noise

Let μ1=actual signed latent current component measure, μ2=actual signed physical derivative measure on camera (no extra latent measurement). Both finite by true stationary moments and score H¹. Common compact smooth f has nonzero two integrals. For original Gaussian kernel covariance Σ, Fourier transform nonzero; stronger shared-test approximation:
 f_L(y)=(2π)^(-d)∫_{|k|≤L} fhat(k) exp(kᵀΣ k/2) e^{ik·y}dk.
Each finite L bounded real; E[f_L(Y)|X=o]=truncated Fourier approximation f^(L)(o)→f uniformly (smooth compact fhat integrable). Hence both signed integrals nonzero for sufficiently large L, normalize f_L by finite sup without changing nonzero. This supplies a **common actual noisy scalar test with aligned latent local support in the approximation**, not claim noise preserves pointwise tail rates. Sup bound may be astronomically huge, no quantitative lower.

For five-frame h→0 current test use original mean noise Σ=Γ/5 and reversal-odd sine residual (independent mean/residual Gaussian at coalescent); exact first temporal contrast coefficient proportional to μ1 applied to effective latent f. Independent physical score tested on same mean noisy coalescent observer uses identical scalar f_L. If using single-frame original Γ instead, construct f_L for Γ and convolve mean test computationally with 4Γ/5 to equal effective latent f, not altering physical noise budget or frames. This proves actual short-gap current witness and independent physical response simultaneously nonzero in same local direction/test. No weighted Va·W⊥ mass overlap proof, no global signed average/camera KL order at fixed .004, no critical exponent. No physical data acquired.
