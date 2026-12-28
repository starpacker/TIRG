# 真实 bounded density insertion 的无 score 梯度 energy smoothing，以及 low feedback 交换子边界

数学 proof only，原 actual parity μ=ρ_s, L=L_s, D_X=1 (亦可任意固定 D)；原 noisy b,c 固定 h=.004，no new integrations. 设 A=-L≥0, P_t=e^{-tA}, d=(ρ+−ρ−)/(ρ++ρ−), |d|≤1. 下文低条件 projection 写 P_L 避免与 semigroup P_t 混淆。

## 1. 原 scalar K_t 审核

tirg_bounded_density_insertion/REPORT_ZH.md 的 kernel 正确。由 [L,M_d]=M_{Ld}+2D∇d·∇，∫ P_{t-s}[L,M_d]P_s=P_t M_d−M_d P_t；∂_s(F_sG_s)=−(LF_s)G_s+F_sLG_s，half-time split 使原 endpoint 与 product derivative 合并成为 (P_t f)g−(P_{t/2}f)(P_{t/2}g)。其余两个 safe-arm integrals 带负号，gradient 再带负号。Norm C0=5/2+2log2/e≈3.009989 correct，∫gradient energy≤||f||||g||/2；无需 ∇d norm，全 L² extension。原物理 λθ 混合 formula 存在该 D_t, not full rectangle.

## 2. 新 actual D_t 从 L² 到 homogeneous energy smoothing

定义 D_t=∫ P_{t-s}(D∇d·∇)P_s ds。真实 Hilbert Dirichlet form E(v,u)=D E_μ∇v·∇u=〈A^1/2 v,A^1/2 u〉; form B_d(v,u)=D E_μ d∇v·∇u bounded relatively by ||d||∞. 由 factor form on closure ran A^1/2 (zero on kernel) 定义 bounded selfadjoint C_d，B_d=A^1/2 C_d A^1/2 in form sense，||C_d||≤||d||∞. 对 smooth core，
 〈v,D∇d·∇u〉=−D E d∇v·∇u−〈d v,L u〉,
所以 forcing F_s=−A^1/2 C_d A^1/2 P_sg+M_d A P_sg, 第一项 initially in form dual。该式没有使用 d 的高矩，且真实 d smooth finite-R 可在 core 上验证。

Split actual interval D_t=P_{t/2} D_{t/2}+∫_{t/2}^t P_{t-s}F_s ds. Apply A^1/2. 已有 C0 bound 与 spectral calculus ||A^α P_s||≤(α/(es))^α：
- early: ||A^1/2 P_{t/2} D_{t/2}|| ≤ C0/(√(e t)) ||d||∞;
- late M_d term: ∫ (2e(t−s))^-1/2 (es)^-1 ds≤ 2/(e^(3/2)√t) times ||d||∞;
- late form: in A^1/2 variable it is ∫_{t/2}^t A P_{t-s} C_d A^1/2 P_sg ds. Freeze inner factor at s=t. Then exact operator integral ∫₀^{t/2} A P_u du=I−P_{t/2} has norm≤1, giving ≤||d||∞||g||/√(2et). Difference satisfies
  ||A^1/2(P_s−P_t)g||≤(t−s) (3/(e t))^{3/2}||g||,
  and ||A P_{t-s}||≤1/[e(t−s)], so contribution ≤ (3/e)^{3/2}/(2 e√t) ||d||∞||g||.

Thus
 **||A^1/2 D_t||₂→₂ ≤ C1 ||d||∞ /√t**,
 C1=C0/√e+2/e^(3/2)+1/√(2e)+(3/e)^(3/2)/(2e) < 3.
Truncating late integral at t−ε legitimizes form operations; freeze term converges strongly, remainder norm integrable after subtraction. Early L² operator from earlier theorem. Therefore closed A^1/2 proves D_tg is actually in form domain for every L² g, not merely weak derivative; all compatible smooth true finite-R detector reached tests satisfy original integral equality. Constant independent t, dimensions, drift Hess, physical gap.

For true current T=V_a·∇, if independently establish relative form on the actual reached u,v:
 |〈u,Tv〉| ≤ κ_R ||A^1/2u||||A^1/2v||,
then the two actual mixed terms ∫ [〈D_{h-t}f, T P_tg〉+〈P_{h-t} f,T D_tg〉] have absolute sum ≤2 C1 π/(√(2e)) κ_R ||d||∞||f||||g||. Time integrability ∫₀^h dt/√(t(h−t))=π. If better projected d norm available on kernels, replace only after proof. This estimates actual mixed corner at frozen h with no low q gradient price, but directional κ_R and p_R suppression not established; full rectangle endpoint λ→1 remains separate. No global EPR used to assert κ small.

## 3. Actual low feedback signed boundary

For any compatible g,h, true conditional P_L on low coordinates (not semigroup), let q_g=P_L g,v_g=∇_L q_g,a_g=E[∇_L g|L]; B(g,h)=〈Q_L h,-L P_L g〉=D E v_g·(a_h−v_h).
Diagonal B(g,g)≤D/4 E||∇_L g||² without needing arbitrary ∇q spatial L4. Antisym B(g,h)−B(h,g)=〈g,[L,P_L]h〉; matched ∫〈P_{t-s} f,[L,P_L]P_s g〉=〈f,(P_tP_L−P_LP_t)g〉, zero when f,g low. With scalar d insertion use M_d[L,P_L]=−[L,M_dQ_L]+[L,M_d]Q_L, exact endpoint plus remaining genuine d commutator.

Actual R* bubble cross families are not matched: r=S_Q(a)Q_LT P_b g, P_L r=0; its pair with -L P_L(d f_L) is 〈df_L,[L,P_L]r〉=〈df_L,(∂_a−L)r〉 (since actual Q compression). ∫ in a fixing b yields endpoint −∫〈(Ld)f_L+2D∇d·∇f_L,r〉. Combining explicit 2D∇d∇f_L in R* cancels and returns the original −〈(Ld)f_L,r〉=2B multiplication insertion. Thus redoing this integration simply reverses previous high cancellation, not a new small estimate. No matched antisym cancellation claim unless separately identify density/current family physical relation. The D_t energy route above bypasses this q fee only if true relative current form paid.

## 4. Precise obstruction to spatial Lp/sup inference from global moments alone

Randomly uniformly translated product normalized Dirichlet kernel D_m(x1)D_m(x2)D_m(x3)/(2m+1)^3, m=floor(R/√3), is real retained Fourier field. Multiply by √R. For every fixed p>1, its normalized spatial ∫|ψ|^p is Θ(R^{p/2−3}), by elementary 1D Dirichlet estimates (upper min(1,C/(m|x|)), lower constant on |x|≤c/m). Uniform translation gives same law at every point. Hence Z=O(R^-2), Q4=O(R^-1), all fixed global Q4 moments bounded, ||P_ret ψ³||²≤||ψ||₆⁶=O(1), all Q4-weighted projected cubic norm fees satisfy known bounds. But sup √R and marginal p>6 grows. This is **not an invariant of actual M1**; it proves only known global moment inequalities + translation cannot imply desired local moments. Similarly translation-equivariant low random gradients may concentrate at a small spatial region, so L² gradient energy alone cannot give L4 subpower. Sharp sphere projection is not a uniformly positive or bounded Lp multiplier for p≠2; cannot assume <Pψ^(2m−1), Pψ³>≥0 for m>2.

Best general all-low W spatial cost without new information is ||E_v||4 ≤ C R^(3/4)||v||₂ (Nikol'skii) rather than explicit mode-count sup R^(3/2), combined with prior true conditional W theorem. To reach subpower need actual local field moment or signed restricted v weighted covariance, not the above global energy alone.

No new physical integrations, Gate D not passed.
