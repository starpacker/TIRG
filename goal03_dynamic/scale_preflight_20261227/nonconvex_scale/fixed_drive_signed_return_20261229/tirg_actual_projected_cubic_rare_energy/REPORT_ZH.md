# 真实 active 投影三次力的稀有电影/fast-memory 能量：无需未投影 L6

此前真实 active 径向四次势尾并不能推出逐时刻的未投影 ∫ψ⁶ 或任意局部高矩。这里对**原生成元真正使用的 Galerkin 投影三次力** C₃=Πψ³ 证明时积分 rare-weighted L² 能量，包含原高壳 R^-2 指数记忆；并对原电影 martingale marks 用 Doob 最大权，保留真实 p_B 或 J_B 因子。没有 clamped substitute、额外轨迹或 physical Gaussian。

## 1. True quartic generator 给正投影平方

ψ=X/√R,V=R³，engineering generator L_eng=R² L_phys，原硬球 Π 固定。L_phys 噪声为 √(2/V)，K_phys=K/R²，ũ=u_R/R>0 一致，g̃=g_R√R 是固定物理驱动，r̃ 有界。令 Q₄=∫ψ⁴, Z=∫ψ²。原活动漂移 B_phys=g̃ Π|∇phys ψ|²。正交实 Fourier 基的平方和=N_R，故真 Galerkin
    L_phys Q₄=12(N_R/V) Z
       −4⟨ψ³,(K_phys+r̃)ψ⟩
       −(2ũ/3)||Πψ³||₂²
       +4g̃⟨Πψ³,Π|∇phys ψ|²⟩ .
第一动能项由环面分部积分为非正（−12∫ψ²|∇phys ψ|²）。其他用 Z≤√Q₄ 和 r̃ bounded；物理 bandlimited Bernstein（光滑延拓乘子）给 ||Π|∇phys ψ|²||₂≤C||ψ||₄²，不需 Π 在 L4 有界。将主动项的一半吸收进正三次平方后，
    **L_eng Q₄ ≤ R² [C(1+Q₄)−c ||C₃||₂²].**             (1)
此式是在真实主动 full field 上，不是薄壳 clamped energy。普通未倾斜平稳平均立即给 E||C₃||²≤C，而没有推出 unprojected ∫ψ⁶。

## 2. 真实电影稀有权与时积分

W 任意真实 original movie/path 非负权≤1，h=E W，Q=W P/h 的物理路径边际。按实际 forward diffusion，Q 有额外漂移 2u_t，∫ E_Q |u|²dt≤log1/h（relative entropy/Föllmer）。工程坐标 D_X Q₄=(4/√R) C₃，故额外项在 Q 下
    2u·D_X Q₄ =(8/√R)u·C₃
       ≤(c/2)R²||C₃||²+C R^-3 |u|².
先截断 Q₄ 及局部化 martingale，在固定有限盒实际径向势尾下传入非负耗散积分。原最大场能量尾给 E_Q sup_{t≤T}(1+Q₄(t))≤C(1+B/R³)，B=1+log((1+R)/h)。

任取确定性非负时间核 k，a.e. differentiable 或 bounded variation，端点与总变差计价（单峰核 TV≤2||k||∞）。将 tilted generator (1) 按 k 积分并对时间分部积分，得到
    **E_P W ∫ k(t)||C₃(t)||₂²dt
        ≤ C h [(||k||₁+R^-2(||k||∞+TV(k)))(1+B/R³)
                  +R^-5 ||k||∞ log(1/h)].**              (2)
特别 normalized fast shell kernel k_R=κR² e^(−κR²(t0−t)) 1_{t≤t0}，||k_R||₁≤1，sup+TV=O(R²)，右端 ≤C h (1+B/R³)。原五帧 h_fr=.004 不改变，高频 R^-2 是真实传播证明的解析权。

因此原物理低 cubic C_i（任意固定 mode 或 actual Fourier projected combination，其 coefficient norm≤1）以及高 projected cubic 与任意 bounded normalized Fourier test 的配对均可用 (2) Pay rare-weighted **time-integrated** L²。不能将未投影 ψ³ 任意实空间配对替成 Πψ³，也不能宣称固定时刻原全场 L6 已付。

## 3. 原 movie mark 的真实 p/J 因子，不冻住随时间 conditional mark

设 U 是实际原 B movie 的 bounded true sign posterior mark，E U²≤p_B²（物理分支常数按原混合关系），u_t=E[U|ℒ_t] 是实际低历史 martingale（已积分 detector noise）；允许 U 包含未来帧。令 W_* = sup_{−T≤t≤0}|u_t|²≤1。Doob L² maximal inequality 给
    E W_*≤4 p_B².
W_* 是合法可测真实物理路径权，不需适应，因为 Q 的 entropy drift 表示负责倾斜；u_t²≤W_* pathwise。因此由 (2)
    ∫ k_R E[u_t²||C₃(t)||₂²]dt ≤ C p_B²(1+B_p/R³)
（p_B=0 时为零；对有 finite-power 下端的 p_B，B_p=O(log R)，更小 h 用单调 h log1/h 上包）。

同样实际全历史预测 M_t=E[W_dir|ℐ_t] 的最大平方权由4 J_B²控制。因此若具体 fast reached 残项以**已验证物理归一化** ∫ k_R E[u_t〈T_t C₃,Θ_t〉] 写出，T_t 是实际 op≤C 的投影/线性 row，且实际 Θ 的 k_R time-L² norm≤J_B，则 Cauchy 直接给 O(p_B J_B)（加实际 subpower）。不冻结 u、不假设与场独立、不需要真实活性条件 log-concavity。若 T_t、Θ_t 的范数或工程系数带 R 幂，必须明示并真正抵消；不能把原工程高 pair R' 的整个 R³ 源直接叫做 normalized physical C₃。尤其原 high covariance 目标还需 signed low feedback、conditional centered residual 和精确 kinetic/coercivity normalization。

该证书提供了此前 actual Jp ledger 中欠缺的**投影 cubic rare fast energy**，不是未投影局部 tail 或整个 Gate D 通过。没有新增 physical integration、确认或 Phase04。
