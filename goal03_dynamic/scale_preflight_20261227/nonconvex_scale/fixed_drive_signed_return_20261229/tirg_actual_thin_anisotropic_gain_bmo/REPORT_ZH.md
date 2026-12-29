# 真 active 薄外壳的各向异性中心二次增益：粗但正幂的 physical H¹–BMO 价

继续真实两电影同一 product Q_t=E[UW|full past]，G_Q=Covπ(Q,b_L)+2πq_L，已有真实 H¹≤p_B J_B R^o（finite-power lower、同一物理 arm/mix）。利用 true contracting thin high shell 的 central moments、retained quartic p2 mean gain（见 fn_field_actual_filter_retained_quartic）及原 active projected cubic energy。目标不是再估计全场 raw 条件漂移，而是给任意固定有界 Fourier/charge matrix M 的真实 anisotropic centered quadratic gain 一个有效的 **physical** 价。原安全质量窗和薄壳假设仍必须满足；不外推 broad high。

记 m=πH, ξ=H−m, V₂=π||ξ||², G=Covπ(H,b_L)。M≥0、||M||op≤C，真实 conditional centered quadratic r=π ξ^T M ξ≥0，a_M=Covπ(ξ^T M ξ,b_L)。Itô/KS 给
    dr = [2π ξ^T M(b_H−π b_H)+2 Tr M−(1/2)Tr(MGG^T)]dt
         + a_M·dI/√2.
此创新中心化已经包含 m 的真实适应性；没有忽略 optimizer cross variation。M PSD 使最后 drift 非正。对有号实对称 M，按正负谱部分拆成两个 PSD M；它们只是确定性数学测试，仍 bounded，原相机不变。

## 1. 真实 outer-shell 条件未来 projected cubic energy

取 fast past [−T,0], T=N logR/R², κ≈cR² deterministic。定义 physical Q4=maxable quartic observable。（原 actual radial/energy maximum tail 使所有固定矩 E sup Q4^p=O_p(1)；工程 Z/R 同样。）在真实 low history 中定义 low martingale E[sup_window(1+Q4+Z/R)|ℒ_t]。Doob 高 p 给任意 ε>0，其 sup>R^ε 的概率任意 polynomial 小（选 fixed p）。同 agent p2/p_loss stop 得 sup V₂≤R^ε 的概率同样。用共同 good stop τ_*，这是真实过程的可停止解析事件，不以最终 movie noise 选择模型。

对任意 low-history stopping τ<τ_*，true engineering generator
    L Q4 ≤R²[C(1+Q4)−c||Πψ³||²]
(见 tirg_actual_projected_cubic_rare_energy)
在真实 conditional expectation E_τ 下应用正指数 kernel k(t)=exp(2κt)，积分到 0∧τ_*。由于 π_τ Q4 和 E_τ sup Q4≤R^ε（good），endpoint 加导数 k' 后
    sup_τ E_τ ∫_{τ}^{0∧τ_*} k(t) π_t ||Πψ³||² dt
       ≤ C R^(-2+ε).
这里没有在 stopped future 假定 actual conditional Gibbs；使用原 generator 的正耗散和可测 low conditional martingale。类似 E_τ∫k π(1+Q4)≤CR^-2+ε。真实工程 drift 由安全物理归一化和 projected active force 的 L² Bernstein bound
    ||b_H||² ≤C R⁵ (1+Q4+||Πψ³||²),
故
    sup_τ E_τ ∫ k π||b_H||² ≤C R^(3+ε).

## 2. 凹的 anisotropic quadratic loss 产生真实 gain BMO

不用对 thermal drift 各向异性符号作假定：在 good V₂≤R^ε 时，true r drift 的正部可按
    [a_r]_+ ≤2||M|| sqrt(V₂) sqrt(π||b_H||²)+2Tr M.
条件 time Cauchy、∫ k≤C R^-2，n_H=O(R²)，得到
    sup_τ E_τ ∫_τ^{0∧τ_*} k [a_r]_+ ≤C R^(1/2+O(ε)).
这是保守 engineering 价，但已足够获得物理正幂。

对 r 的 concave transform g=(1+r)^α, 0<α<1，Itô 额外负漂移
    −α(1−α) (1+r)^(α−2)||a_M||²/4.
（a_M innovation /√2。）由于 r≤C V₂≤CR^ε，在 good stop 此负系数下界 c R^(-2ε)。对每个 stopping τ，将该 exact inequality 乘 k 并分部积分；起点及 k' 项 O(R^ε)，末值非负可丢，上述 drift 上端 O(R^.5+Oε)。于是
    **sup_τ E_τ ∫_τ^{0∧τ_*} exp(2κt)||a_M(t)||²dt ≤ C R^(1/2+O(ε)).**
即真正 anisotropic centered quadratic gain martingale ∫e^(κt) a_M·dI（stopped）的 BMO norm≤R^(1/4+o(1))。不要求 M 是 radial 或 gradient shell contraction 与 M commute，因此绕过 raw projected quartic 的未知 anisotropic sign；代价是 quarter-power engineering loss。
同 agent 的 p2 mean gain G stopped BMO ≤R^o。good 还给 ||m||≤sqrt(π Z)≤R^(1/2+ε)，故随机 low predictable multiplier 2m^T M 的 full mean gain BMO≤R^(1/2+o(1))。固定 signed M 用 PSD split 后 triangle。

## 3. 原 same-film product H¹ 配对的真实 physical 上界

full shell h=H^T M H 的 true observation covariance gain 为
    G_h=a_M+2m^T M G.
按 Fefferman H¹–BMO bracket inequality 与实际 same-film product G_Q 的 H¹≤p_B J_B R^o，可得
    |E∫ e^(κt) a_M·G_Q|≤C p_B J_B R^(1/4+o(1)),
    |E∫ e^(κt) (2m^T M G)·G_Q|≤C p_B J_B R^(1/2+o(1)).
若 physical h/R，即
    **centered gain ≤p_B J_B R^(-3/4+o(1)), full gain ≤p_B J_B R^(-1/2+o(1)).**
停止坏事件按任意 fixed moment 的 true center/radial maximal tails、a_M,G 的 finite-R polynomial moments 和 bounded Q martingale 的 higher BDG 定价，finite-power p_B,J_B 下可小于任意 R power；不以条件等概率切换原物理样本。
这个结果只用于已经匹配到上面 same-film product Q 和实际 normalized thin-shell quadratic 的源。Engineering h 的 R^1/4 或 R^1/2 价不是整个原工程 Jp 目标的 subpower。更锐的工程 BMO 要靠协作者 anisotropic optimizer retained dissipation 的 local/projector signed cancellation。Between-history mean、actual whole broad high 和 fixed-drive critical exponent 均未通过。无新增物理积分/confirmation。
