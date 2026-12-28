# 原相机全电影的真实 physical neutral mixed Hessian（无须修改原观察量）
真实 fixed R、同一物理 active drift、原五帧 .004 camera/detector；本页只推导数学 parameter response，未进行实际 parameter acquisition。此前已得 actual local stationary analytic density ratio 及真实 mass/field score。物理 nonzero-k mass/field sources 各自带 charge k：单次 charged source 与平移中性 movie test 的 response 恒零；不能误用此零作为 A 的物理能量投影消失。若需要沿原相机测到 neutral physical response，可以使用两条 independently specified 共轭 charge sources 的 mixed derivative。

设 actual physical perturbation b_t=b+Σ t_i F_i（F_i chosen as real/complex harmonic mass profile −∇M_i or field ∇X_i，数学 complex 后取实 cos/sin）。定义 true B_i density-resolvent as before：
 (A+T)B_i f=−δ_ρ(F_i f).
实际 local density ratio derivatives s_i=B_i1, s_ij=B_iB_j1+B_jB_i1 for i≠j（same i factor2）。不存在形式 weak-limit 替代 full active ρ。

## 1. 冻结 actual stationary current witness 的 physical second tangent
对任何 frozen vector W of the actual observation pullback，J_t(W)=Eρ_t[b_t·W+div W]（D=1；真实 current identity）。令 L_W=b·W+div W。
 ∂_i J=Eρ[s_i L_W+F_i·W],
 **∂_i∂_j J=Eρ[s_ij L_W+s_i F_j·W+s_j F_i·W].**
若 W 为 translation-neutral（包含全平移 orbit 或相位闭环测试），charge k_i≠0 的 first term 全部 vanish by translation invariance of baseline；k_i+k_j=0 的 Hessian 获准，且 frozen W/physical sources independent of measured arrow. 此式同样可把 uniform mass/field Schur compensation 的 chain-rule terms 原样加入（若 calibration curve nonlinear 必须付二阶 δb derivative，不能删除）。这些是 actual response coefficients，并不把 p 设为 response 比值；还要识别 physical operator directions与 nuisance。

## 2. 原完整 movie 不改 frame 预算的同一响应
写 actual forward movie p_t(y)=Eρ_t[M0 P_h(t) M1 ... P_h(t) M4 1]，M_i 是原 Gaussian detector likelihood。令 D_i=F_i·∇。对 domain 合格的真实 propagators，Duhamel 给
 P_i(h)=∫_0^h P_(h−s) D_i P_s ds,
 P_ij(h)=∫_(s,u≥0,s+u≤h) [P_(h−s−u)D_i P_u D_j P_s + P_(h−s−u)D_j P_u D_i P_s] dsdu.
实际 smooth finite-dimensional diffusion 的参数切线可由 localization/finite polynomial moments 或对 smooth bounded detectors 的 true stochastic score 核对；未用 identity/OU 替代 P。full movie first derivative 是初态 s_i insertion + 每一 gap P_i insertion。second derivative 全部包括：
- 初态 s_ij，四 gap 无变动；
- 初态分别 s_i/s_j 与另一单 gap P_j/P_i；
- 同 gap P_ij；
- 不同 gaps 两种 ordered P_i,P_j placements。
用 forward movie 的 y 与 Θy 进行差，得到真实 arrow density Hessian，而不是猜测 reverse generator 的 derivatives。这样 charge k_i+k_j=0 的中性物理 response 可直接落入原固定五帧 .004，不额外增加相机/帧数。任何 numerical certificate 还须实际 propagator derivative 双残差和 true stationary score residual；未计算其真实符号。

## 3. 正确的用途
对某个 nonzero-k thermal/spin parameter 直接取单次 neutral camera response 必为0；pairing with physical spin charge（全场独立标定）和用 conjugate mass/field mixed response（原相机数学诊断）是两种不同的 neutralization。两种都不能仅凭 selection rule 说 Wilson amplitude nonzero。实际 physical mean calibration 与 shift Ward nuisance 必须保留。若未来需要购买真实 independent parameter response data，应先冻结 exact charged sources、H compensation、shared simulation budget、tangent error、independent blind roots、negative controls，且不得使用原 time-arrow confirmation。当前无采集、未改 Gate D。
