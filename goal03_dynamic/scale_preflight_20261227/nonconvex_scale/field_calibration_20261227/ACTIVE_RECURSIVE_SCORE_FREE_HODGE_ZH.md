# 实际有限驱动的第二重反对称 normal form；被动弱系数 curl 精确积分分部
2026-12-28 上海。原独立共轭场 R3–5 物理参数、已有获准静态无序全场、真实参考 Gibbs 数学积分。无新物理获取、R6 确认保持封存。连续主动与原零场离散 MH 独立。

## 1. 一般向量场的 Gaussian Hodge 递归，无需实际 stationary score
令 b0=-diag(a) φ 为任意固定 Gaussian reference，δ0=∂+b0（工程 D=1），H0=-L0。真实主动 b=b0+β0，真实稳态 j=b−∇logρ。任意 smooth W，J(W)=Eρ j·W；任意向量 U、反对称 S_ij=∂_i U_j−∂_j U_i，有
    δ0 S = ∇δ0 U + (H0+a_i)U_i。
因此 Gaussian splitting
    W = (∇ψ+δ0 S) + q0, ψ=−δ0 U，q0=W−(H0+a)U。
若 U_i=(H0+a_i)^-1 W_i，q0=0；若 U 为任意试函数，等式仍精确并保留 q0。
实际 j 的加权散度为零、∇logρ Hessian 对称、j^T S j=0，于实际稳态积分分部得到
    J(W)=−Eρ S:∇β0 + J(q0−Sβ0)。
可任意再减梯度，不改变 J。注意 curl 只含真实主动 b 的反对称 Jacobian，quartic 保守力的 Jacobian 不混入。若令 W_next=−S β0（q0=0 情形），递归得到多个显式 curl 项与真实当前 residual；若 q0 非零，全保留。对一般 unbounded polynomial actual β0 不声称 contraction，这需要真正验证。此式不使用弱驱动 g、reference Gibbs 替代真实稳态、或拟合反向 score。

## 2. 全电影的适用位置（尚未做完整数值结算）
真实 fixed-gap movie p(y)=<1,M0 T1 M1…T4 M4 1>_ρ；实际逆电影等于<1,M0 T1* M1…T4* M4 1>。真实 detector factors 原样保留。逐 gap telescope 并用 T−T*=2∫ T* A T、A=j·∇。每一个真实条件传播的正反 bilinear 可写
    2<v,A u>=Eρ j·(v∇u−u∇v)。
因此完整 signed movie likelihood difference 是这些时间积分的 J(W_{y,s}) 之和。上述 Gaussian reference Hodge 递归对每个 actual smooth W_{y,s} 都可用（在对应高维加权域与边界条件下）。这是把真正 unknown stationary score 从最终电影方向主项换成显式物理 curl 与受控 residual vector 的路线。若只用近似试函数 u,v，仍需上一轮的 parabolic 双侧 residual 证书；不能把单个静态 J 或本轮点值直接当完整五帧 KL。

## 3. 第二层真实 finite-drive normal form 数值预检
第一层 W=f∇c−c∇f 的 Gaussian Hodge gauge S0 已解析精确。实际 residual W1=−S0 β0；β0 是真实全场漂移与 Gaussian drift 差。将 β0 低分量分成线性质量差、真实被动 cubic 壳、真实主动 quadratic 壳（K≤45、≤90、≤Kmax）。每个候选 U1 是该分量乘 −S0 的真实多项式向量。实际全部 gradient、L0 及 actual derivative 解析，S1β0=J_U^T β0−J_U β0，S1:∇β0 用实际 Fourier Jacobian 行/列计算。所有低分量的 L0 核对直接使用真全算符 directional derivative 和真实 Laplace trace；三尺度确定性核验通过。
以独立另一根的原静态样本仅最小化 residual norm（不拟合 arrow sign），冻结后 held root 评估
    J = explicit_curl(S0)+explicit_curl(S1)+Eρ j·(W1−(H0+a)U1−S1β0−∇corr)。
原 real current norm upper 沿用之前独立 Hodge gradient bound。

| R | 两层 relative 残差通量下降倍数（A/B 所有 pairs 和根） | B finite-drive static nominal abs(curl)>误差 |
|---:|---:|---:|
|3|3.08–5.08|6/6|
|4|2.76–5.18|2/6|
|5|2.45–4.37|0/6|
真实 B curl 两层点 R3 两根约 (-.22,-.24,.43)/(-.23,-.25,.45)，R5 两根 (-.160,-.165,.345)/(-.172,-.187,.364)。R5 nominal current error仍约 .74–1.13；A error 更大。没有真实总体矩或有限步误差证书，故只是实际有限驱动 static nominal 进展，不是电影 KL 或 Gate D。下一步把 W2 的 full high components 纳入 Hodge vector inverse 或控制真条件 current，而不是仅重复低壳 U1。

## 4. 被动弱系数的上一轮遗留 R5 curl 积分完成
同一个真实被动 Gibbs flux product 证书，改用精确等价的 curl 积分
    K_B^trial=Eμ[−S_p:∇β+j_trial·q_p]（j_trial=β+∇χ），
不改任何 trial 或误差包。冻结原独立训练参数，2048-node 数学 QMC 两留出规则原先 R5 差异大，现真非高斯 passive nominal coefficient:
| R | regulated 1024→2048 max point diff | raw/curl estimator variance ratio |
|---:|---:|---:|
|3|.00417|17.2–30.6|
|4|.01002|48.3–65.3|
|5|.01528|67.7–159.1|
R5 两根 B (-.15421,-.18183,.32427)、(-.15595,-.17784,.32565)，原 flux product .092–.109，最小名义 margin .05497。全部跨尺度 18/18 仍 nominal 分辨，且 R5 两积分规则一致性显著提高。尚未封闭严格 QMC 误差、这是实际非高斯**被动弱系数**，不是实际有限 g stationary movie KL。A 第二弱系数亦可写 μ 内二阶 current：w1=-χ，w2=ζ，j1=β+∇χ，j2=−βχ−∇ζ，均相对 μ 散度为零。其 Gaussian/真实 flux residual 与 χ1 耦合误差需另行结算。

确认集封存，Gate D 未通过。
