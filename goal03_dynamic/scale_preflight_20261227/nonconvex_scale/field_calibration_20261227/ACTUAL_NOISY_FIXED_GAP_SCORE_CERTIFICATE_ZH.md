# 真实固定 gap 的探测器噪声方向见证：显式逆传播 score-defect 证书
2026-12-28 上海，独立共轭场连续主动物理路径；实际完整 H、g、u 和冻结 R3–R5 参数。只复用事前已批准的无序静态细步幅全场（每根 stride4 152 记录，各自 SHA256 核对）；没有购买任何新的电影/实验、没有动确认集、与原零场 discrete MH 独立。

## 1. 从上轮实际 score defect 直接进入真实相机时间传播
设真实 L=Δ+b∇，L*=Δ+(2∇logρ-b)∇。上一轮得到显式 reference 梯度 b_ref、j_t=b−b_ref、a=∇logρ−b_ref 和严格结构
    ||a||_ρ ≤ ||r_d||_ρ, r_d=j_t−δ_ref S_d.
任何真正 forward trial u，r=∂_s u−Lu，逆 forward-time trial 的残余是
    r*=∂_s u−L*u=r+2j_t·∇u−2a·∇u.
因此对 G=λ−S_sym（S_sym 为真实平衡 Dirichlet part），
    ||r*||_{G^{-1}} ≤ [||r+2j_t·∇u||_ρ+2||r_d||_ρ sup_x |∇u|]/sqrt λ.
该式保留实际有限 g；不拟合 stationary score。另有已有形式 r*=∂_s u+Lu+2H_dirichlet u，给旧 bound ||∂_s u+Lu||/sqrt λ+2√E|∇u|²；可对两种等式线性组合后按真实 L² 内积取最小（不取 sign）。使用上一轮 parabolic primal–dual product 公式，两向差的总 error 为
    F_c D_f+F_f D_c,
    F_i²=∫_0^t e^{2λ(t−s)} ||r_i(s)||_{G^{-1}}² ds,
    D_i²=∫_0^t e^{-2λs} ||r_i*(s)||_{G^{-1}}² ds.
由真实双向生成元的能量 estimate 得到，固定真实工程 gap t=.004；实验记录仍不提供真实电影。
 
## 2. 解析有界相机 trial，真实独立 detector 噪声保留
沿用原 bounded witness q=.2、A/B 冻结三模闭合和三 radial。观测函数 f_i(y)=(|y_i|²−c_i)e^{-q|y|²}、c(y)=Re closure(y)e^{-q|y|²}。相机归一实坐标 x=Re/Im X/S，D_i=1/(2S_i²)，真实冻结複噪声方差 NOISE/S_i²，单一实坐标为其一半。OU reference rates K+m 仅作数学试函数，不换物理生成元。任意 t，Gaussian 条件卷积方差 v_i=D_i/a_i(1−exp(−2a_i t))+σ_i²；h_i=e^{-a_i t}/(1+2q v_i)，q_i=q exp(−2a_i t)/(1+2q v_i)，mvar_i=v_i/(1+2q v_i)。于是有精确解析 u(t,x)=OU evolution of E[noisy witness|X]，radial polynomial 用 h_i² r_i²+2mvar_i−c_i，closure harmonic 用 ∏h_i^{|n_i|}。梯度和 Laplacian 全解析，确定性 PDE 有限差分最大误差约 10^-8。对每个 pair，梯度 sup 以各半径 r^k exp(−q_i r²) 的解析最大值逐项求严格上界；不用经验点替代 sup。OU 只提供 trial，残余 r 用真实全场 drift 算出。
真方向 trial ~d(t)=∫_0^t Eρ[u_f(t−s) Lu_c(s)−Lu_f(t−s)u_c(s)]ds；用独立另一静态根仅拟合 E L(u_f u_c)=0 的零均值控制，冻结在 held root。时间积分为数学 Gauss-Legendre 24-node nominal，尚无严格 time quadrature enclosure。以下所有静态矩是有限步、有限样本 plug-in。

|R|B 逆传播 product error 改进倍数|B nominal sign|两根原 trial 统计风险|
|---:|---:|---:|---|
|3|71.42–83.40|6/6|部分点符号或误差依赖根|
|4|37.14–41.49|5/6|部分点符号或误差依赖根|
|5|16.11–19.28|0/6|R5 未分离|

这对 genuine noisy fixed-gap residual pricing 是首次约 16–83 倍下降，不是 KL 区间的同倍数下降。原静态 skew point 高方差，必须继续压低点估计及实际 R5 propagation error。

## 3. 对整个 time-integrated bounded current 的实际优化
令 W̄=∫[u_f∇u_c−u_c∇u_f]ds。上一轮真实有限活动恒等式对 W̄ 同样成立，不需每个时间点单独付误差。任意 gradient ψ 和 antisym S，q=W̄−∇ψ−δ_ref S:
    J(W̄)=Eρ[−S:∇b+j_t·q]+Eρ[a·(S j_t−q)].
本轮观察：由于 δ_ref S+S j_t=δ_b S，且 j_t·S j_t=0，令 Q=W̄−∇ψ−δ_b S，则
    **J(W̄)=Eρ[−S:∇b+j_t·Q]−Eρ[a·Q], |error|≤||r_d||||Q||.**
可直接对 Q 用完整真实 b（无需未知 score）做拟合。与简单 envelope-scaled 第一层 Hodge 相比，固定 generic 3 个 Gaussian envelope width .1,.25,.5、径向低阶多项式乘实际已有 S0、c·径向多项式 gradient bank。仅在另一根 152 记录上最小化向量残余 norm²（不拟合箭头 sign 或点值），冻后另一根评估 curl 与误差。这个步骤不仅价格更低，还清除大部分原始被动 drift 导致的方差。数学时间积分、真实 detector smoothing、完整真实 drift 均保持。
 
## 4. 如何进入 KL
对实际 detector 观测 f,c，P为真实电影前两帧，Q逆电影（对完整五帧的边缘使用 data processing）。有
    I_movie ≥ d² / [4 sqrt(E f_obs^4 E c_obs^4)]
由 Cauchy–Schwarz on sqrt(p)−sqrt(q)、Hellinger ≤ KL 推出。Gaussian detector noise 条件四阶矩用完整 analytic convolution（exp−4q envelope，radial binomial 和 complex Wick），不是隐藏场第四矩。所有数值 KL lower 都是 nominal：max(|d_t|−propagation_error−current_error,0)^2/den；另列减去 2 个 chain SE 的敏感性，**不是严格置信界**。无 full five-frame upper，无法判定跨尺度 θ 或 Gate D。

|R|B optimized 两根 point|B current error|nominal μnat KL lower|minus2SE μnat|
|---:|---|---|---|---|
|3|[[-9.12e-05, -0.0001029, 0.0001603], [-6.94e-05, -7.15e-05, 0.0001599]]|[[3.39e-05, 2.46e-05, 3.43e-05], [4.92e-05, 2.76e-05, 3.62e-05]]|[[0.003088, 0.008158, 0.045695], [0.0, 1.8e-05, 0.051034]]|[[0.000811, 0.002643, 0.029549], [0.0, 0.0, 0.041815]]|
|4|[[-8.19e-05, -7.54e-05, 0.0001403], [-9.35e-05, -7.09e-05, 0.0001529]]|[[8.15e-05, 0.0001159, 9.9e-05], [8.68e-05, 5.95e-05, 8.54e-05]]|[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]|[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]|
|5|[[-8.08e-05, -6.67e-05, 0.0001422], [-3.75e-05, -8.56e-05, 0.0001457]]|[[0.0001556, 0.0001205, 0.0001421], [0.0003495, 0.0001675, 0.0003601]]|[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]|[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]|
