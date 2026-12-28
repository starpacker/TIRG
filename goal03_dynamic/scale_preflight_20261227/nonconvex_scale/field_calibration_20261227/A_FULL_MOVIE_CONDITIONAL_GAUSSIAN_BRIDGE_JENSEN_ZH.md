# A 完整电影：相对 likelihood 误差的失败与新的真实条件分母
2026-12-28 上海。独立校准共轭场连续主动；真实完整 H、g、u、冻结 A 相机和 detector Gaussian noise、四个真实 .004 engineering gaps 保持不变。以下 y 是显式 OU reference 的固定 Sobol 数学积分节点，不是新物理电影、未使用确认集。实际稳态初值仅使用旧已批准的无序静态细步幅快照，完整路径与原离散 MH 独立。

## 1. 五帧 Gaussian likelihood 的精确 OU 双侧 trial（负结果）
对每个观测向量 y_j，把 Gaussian detector factor 除固定峰值得 M_j=exp[-1/2 sum((x−y_j)^2/σ²)]。真实 detector 未改变；五帧的同一个峰值因子在相对 density 中消去。Gaussian reference 只作 trial，精确逐间隔传播并乘真正 M_j：
    g(x)=c exp[-1/2 Σ A_i(x_i−m_i)^2],
    T0(s)g=c' exp[-1/2 Σ A'_i(x_i−m'_i)^2],
    den_i=1+A_i D_i/a_i(1−e^{-2a_i s}),
    c'=c∏den_i^{-1/2}, A'_i=A_i e^{-2a_i s}/den_i, m'_i=e^{a_i s}m_i.
Gaussian 相乘用精度相加及中心加权，指数完成平方；梯度与低维 OU generator 全解析。对 OU stationary chain 30 实维、5 frames 的完整 covariance likelihood 独立确定性核验相对 log 最大差 7.11e−15。
正反两个实际 likelihood 仍用前轮完整真实四 gap 的 forward/dual residual 修正与乘积 bound。真实 b、精确 affine Hartree reference、已冻结的实际 refined score-defect r_d（R5 .14889/.15473）和噪声全部保留。时间积分 nominal。32 个 reference mathematical movie nodes，独立根各供 152 旧无序全场：
    q_hat−E_q > 0 的节点：0/32、0/32；
    p_hat−E_p 与 q_hat−E_q 同时为正：0/32、0/32。
相对误差过许多数量级，q_hat 某些节点甚至给负值，属 sparse initial likelihood 和巨大条件能量 price 的诊断，不能将其当作概率或 KL。**因此不采用绝对 L² 全局 likelihood 残余的直接紧凑核心方案。** 原实际 B witness 的点值、上包不移植到此 A likelihood。

## 2. 改为真正条件 bridge 的相对 likelihood 下界
给定任意全场初始 x（并非从真实 ρ 新采样），选显式 full field OU reference b0，conditional noisy reference film probability p0(y|x)。真实 b=b0+δb，工程 D=1。局部 Girsanov 加 localization：真实多项式 drift 由上一轮 Lyapunov 证明非爆炸，参考 Gaussian 非爆炸，所以有限时间路径绝对连续可以由停止过程恢复，不必假设 Gaussian 下全局 cubic Novikov。
令 h_s(X_s) 为 reference 未来 remaining detector likelihood，参考路径条件于本次完整 y 之后的真实数学 Gaussian bridge：
    reference conditioned drift = b0+2∇log h_s.
在该条件 Gaussian bridge 中，对真实 Girsanov 权重取 log Jensen：
    **p(y|x) ≥ p0(y|x) exp(J(y,x)),**
    J(y,x)=∫ E_ref[ δb·∇log h_s−|δb|²/4 | y,x ] ds.
这不是绝对 L² 误差；对每一个固定 x 单独成立，真实全场 cubic/active/H 均保留。对 y 倒序即得到真实 reverse denominator 的相同条件 lower。即使前面的 two-sided residual 失败，这里仍保证条件下界正。真实边缘 q(y)=Eρ q(y|x)≥Eρ[q0(y|x) exp J]；最后的真实总体期望尚不能用旧快照 plug-in 冒充严格认证。
 
### 完整条件 Gaussian drift 二阶矩的解析 Wick 计算
参考全场 OU 在固定初值、5 个独立 Gaussian 观测条件下，均值场 z(t,y,x) 与每个 Fourier 坐标方差 v_p(t) 由真实数学 Gaussian bridge covariance 得到；复数 conjugate pair 两个实分量方差相等，v 与 y 和 x 无关。令 A_p=K_p+m_ref；实际其余 drift δb 的条件 mean 是
    E δb_p=(m_ref−r−u Σv/2)z_p − u/6 conv(z,z,z)_p + β(z)_p
             + (H−m_ref μ+g Σ K v)e0.
Gaussian 前三阶正交 chaos 给出**精确**二阶矩：
    E||δb||²=||mean δb||²+Σ_q v_qΣ_p |L_pq|²
                 +2Σ_{p,q,l}v_qv_l |Q_pql|² +6Σ_{p,q,l,k}v_qv_lv_k |C_pqlk|²，
L_pq=(m_ref−r−u Σv/2)δpq−(u/2)(z²)_{p−q}−18g(q·(p−q))z_{p−q}，
Q_pql=g[-9 q·l]1_{p=q+l}−u z_{p−q−l}/2，
C_pqlk=−u 1_{p=q+l+k}/6。
不存大四阶张量。把线性和 quadratic shell 系数按差波矢预聚合；二次/三次 Wick weight 由 FFT convolution v*v, v*v*v 得到，所有 Fourier retained modes 保留。交叉 term Eδb·∇log h 只涉及实际观察的6个实坐标，对 linear Gaussian gradient 用 Gaussian integration by parts，真实 β pair diagonal trace 恰消，保守 pair trace = 2(m_ref−r)−u E||X||²。R3 的独立数学 Gaussian fixture，exact drift energy 1.32117319；4096 iid 纯数学积分1.32486101，SE .00308089，差在2SE内。不是物理采样。
 
## 3. 先等待一段不观测的 reference bridge，不改变真实电影
由于真实 ρ stationary，数学恒等式 p(y)=Eρ T_b(t_pre) F_y 对任意 t_pre≥0 成立；新增 pre-time 只在**数学传播/条件参考 bridge**中，实际五帧与所有间隔不变，无新采集。将 h_s 在前段取完整五帧 future likelihood，条件 Gaussian bridge 包含从原固定 x 到首次观测前的这段传播。目的是降低旧静态分布离散采样对最初窄 detector likelihood 的敏感性，而不是改实验。
对同一 R5 A 八个固定数学 reference 节点、两根每根12 个确定性旧静态记录（不按数值选择），完整实际 drift mean+energy 用上述 Wick 数学积分；每段六点 Gauss-Legendre nominal：
|方案|正 J median|逆 J median|逆条件 Jensen factor median|逆边缘下界/ref median 两根|
|---|---:|---:|---:|---:|
|无 pre|−1.13364|−1.13219|.36327|8.67e−93,3.70e−73|
|数学 pre=.04|−3.58655|−3.59478|.02642|.02704,.02126|
在八个固定数学节点上，真实逆条件 lower 的旧静态积分/reference，最小两根 .02244,.01722。无 pre 的条件 Jensen factor 本身很好，但真实初态积分极不稳定；pre-time 通过真实 stationarity 恒等式平滑了初态依赖。额外 Jensen 代价有明确量级，并没有把 passive bridge 当成真实物理；仍是定点数学 Jensen lower 结构 + 旧静态边缘 nominal。**它解决了正分母论证的结构性问题，并大幅改善数值可行性，不等于已获得总体 q(y) 严格下界。** 未验证八节点之外的核心或实际总体静态/时间积分误差。

## 4. 尚缺项
实际 full movie signed numerator：需在相同数学 bridge 上比较正与逆 likelihood 权重，利用 A 的精确 parity/sign-mixture cancellation；不应仅用 Girsanov 总路径 entropy 代替最终观测 numerator。可探索条件桥的真实 log likelihood difference 对称权重恒等式或经过校正的 bridge martingale control；需要严格可积性、分母的全域/紧凑核心下界、旧静态总体和时间积分的误差。上一轮严格 Lyapunov 远尾可以保留但不解决 compact core。I_A、I_B 共同跨尺度结论仍未严格确定，Gate D NOT PASS，确认集封存。
