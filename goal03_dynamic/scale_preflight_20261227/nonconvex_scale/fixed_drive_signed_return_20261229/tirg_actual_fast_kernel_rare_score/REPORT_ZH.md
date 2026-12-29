# 稀有电影路径熵证书的 fast-shell 局部化：R^-2 指数记忆核仍保留 h 因子

11d267b 中 tirg_actual_weighted_path_entropy_pair 已证明在整个原五帧固定窗的真实 tilted cut score 积分有权控制。高壳 filter/reached covariance 证明常出现 κR² 的快速衰减；不能把整窗平均直接作为其尖锐权重下的逐时刻 bound。本页用**任意子区间的相对路径熵**把之前结果推进到实际 fast-memory kernel。

符号同前：P 为原实际固定物理主动驱动 stationary path，P₀为同物理被动 reference，Q 为电影 W(Y)∈[0,1] 的真实物理路径倾斜，概率质量 h>0，B=1+log(1+R)+log(1/h)。h 不是帧距 h_fr=.004。q_t 为真实 tilted cut density。

## 1. 任意原窗口子区间上真实有权 score

任取连续子区间 I=[a,b]⊂[0,T]，长度 ℓ。Q_I 是同一 Q 的 marginal，Q_I/P_I≤1/h，D(Q_I||P_I)≤log1/h；P_I 仍真实 stationary active。因而前页 tilted initial Sobolev/势尾证明可在 a 重新使用，D(q_a||μ)≤CR³B，与 a 无关。
同一 true active drift action 只在 I 积分：
    E_Q ∫_I |F|²≤C ℓ g_phys² [R⁵+R²B].
相对于 passive stationary path reference 在 I 上，正向 Föllmer drift energy≤log1/h，取逆序的 relative entropy 不变。原 (4) 正反 cut score 论证逐 I 成立。因此
    **∫_I E_Q|D_X log(q_t/μ)|² dt
       ≤ C [R³ B + ℓ g_phys²(R⁵+R²B)].**       (1)
同一真实电影 W，在每个 I 的 q_t 与整窗完全相同；不是把读片裁成新仪器或在新的条件律上分别估计。

## 2. 高壳快记忆权的精确定量

令 k(t)≥0 是确定性分析核，其每个 superlevel set 是一个区间（或最多 M0 个区间，M0 固定），例如自某 cut 单边向后/向前 exp(−κR²|t−t0|)，或双边以 t0 为中心。layer cake 搭配 (1)：
    **∫_0^T k(t) E_Q|D_X log(q_t/μ)|²dt
      ≤ C[M0 R³ B ||k||∞ + g_phys²(R⁵+R²B)||k||₁].**      (2)
这是对实际 tilted law 的正量；已有有号 kernel 的相消仍应保留，不能声称把绝对值分解后的结果一定严格优于有号证明。

尤其真正 fast-shell normalized weight k_R=κR² exp(−κR²(t0−t)) 1_{t≤t0} 有 ||k_R||∞=κR²，||k_R||₁≤1。右端 O(R⁵(B+g_phys²))；与平均场常数粗费相比没有新增 R² 幂损失，只多对数。这一估计可合法用在先前 high current/conditional covariance 的 e^(−κR²Δt) 权重。

## 3. 原 movie W 下 clipped pair 的 fast-memory 条件均值偏差

沿用前页 e_t=E_P[C_K(X_t)|L_t,Y]−g_K(L_t)，C_K 全局 physical high Lipschitz≤CK³，参考实际被动 high conditional Hessian≥cV。逐 cut entropy 分解及 passive conditional LSI 给
    ∫ k E_P[W |e_t|²] dt
      ≤ C (K⁶/V) h B_h ||k||₁
        + C (K⁶ h R/V²)∫ k E_Q|D_X log(q_t/μ)|²dt.
将 (2) 代入（V=R³），
    **∫ k E_P[W |e_t|²]dt
      ≤ C K⁶ h [M0 R^-2 B ||k||∞+
            (g_phys²+g_phys² R^-3 B+B_h/R³)||k||₁].**
故 k_R 时为 C K⁶ h [B+g_phys²+lower order]，对于 h 有有限 R 幂下端、K subpower、物理固定参数，为真正 h R^{o(1)}。未以 full active conditional LSI 代替真实 projected law。
这可以用在需要 high fast-return source target 的 **时间加权稀有后验**。若想再乘由另一条臂提供的实际幅度 J 或 Hellinger 方向，则须用同一权下 Cauchy/有号 joint estimate，不能把相关臂当独立。此处没有给未裁剪 C、完整 random dressed inverse、点wise t0（δ 核）、或任意随机核相同 bound。

这把先前 movie entropy 证书接到真正 R^-2 高频响应时钟上，保留物理工程计时。仍未证明整个 Jp 主导性、独立 critical exponent 或 Gate D PASS。无新 physical integration、确认或 Phase04。
