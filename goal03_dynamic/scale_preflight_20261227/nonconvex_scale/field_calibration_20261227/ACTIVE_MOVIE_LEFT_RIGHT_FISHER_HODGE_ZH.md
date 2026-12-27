# 正反真实电影差的全阶插值：隐藏左右条件 Fisher 的反对称 Hodge 配对

衔接协作方 2026-12-27 18:50 报告的“零总动量隐藏条件协方差、左右隐藏漂移预测转置差”及本分支实际整部电影 Fisher 熵耗散 69ddf6f2。以下给出**直接适用于整部真实 forward/reverse 电影差的条件 score 反对称形式**，而不是仅对分别投影的源均值。它将未解项精确放在真实 current Hodge 2-form 与左右 Fisher 的定向乘积上。

## 1. 固定同一真实驱动的数学插值

保持原实际驻态密度 ρ、真实物理 current v、D 与冻结相机。实际正反扩散为 L_±=−H±A,A=v·∇, div(ρv)=0。令 L_a=−H+aA, −1≤a≤1；其形式均保持 ρ。这里只是比较同一真实正反路径律的数学插值，**不是**改动实际物理驱动 g、也没有新增模拟。对这一族用保守驻态 Markov realization（共同 Dirichlet form/光滑有限维局部化；若实际证明需额外正则性则支付），每帧相机信号边缘相同。

取固定有界电影测试 W，M=||W||∞。在 gap 内定义插值路径的左右记录条件密度 q_L^a(l|x,t), q_R^a(r|x,t)。Markov 半群 Duhamel（先矩形简单函数、局部化后扩展至有界 W）：
  ∂_a E_a W(Y)
    = ∫_0^T dt ∫ρ(dx) dl dr W(l,r) q_L^a(l|x,t) A q_R^a(r|x,t)
    = ∫_0^T Eρ[v·G_R^a(x,t)] dt,
其中 G_R=E_a[W(Y) s_R|X_t=x]，s_R=∇_x log q_R；类似 G_L。
由于 div(ρv)=0，积分分部给出 ∫ρ v·G_R=−∫ρ v·G_L。
更直接 G_R+G_L=∇_x E_a[W(Y)|X_t=x]，故梯度通量部分精确消除：
  ∂_a E_a W=(1/2)∫ Eρ[v·(G_R−G_L)]dt.
这保留真实联合隐藏条件协方差，而不是将源与传播测试分别条件化后相乘。W 固定在 a 上；可以选端点两电影的 bounded signed likelihood contrast 或最优 TV 测试。

## 2. 右预测 score 的物理空间 curl 只来自左右 Fisher

在给定真实 X_t=x 时左右观测条件独立，且 score 均条件均值为零。由第二次求导的 Hessian 对称性，G_R 的 exterior derivative（i,j 反对称元）
  (dG_R)_{ij}
    =∫ W [∂_i q_L ∂_j q_R − ∂_j q_L ∂_i q_R] dl dr
    =E_a[W(s_L,i s_R,j−s_L,j s_R,i)|X_t=x].
所以 dG_L=−dG_R。单独左右 Fisher Hessian 的对称部分精确不进入反向差；只剩下跨左右的 score 楔积，即隐藏预测的转置差。

记 I_L(x,t)=E[s_L s_L^T|x], I_R 类似。对任何确定性或 x-dependent 反对称 2-form Ψ(x)（此处不许依赖同一电影额外随机变量），采用 Λ² 内积 Σ_(i<j)：
  ⟨Ψ,dG_R⟩_{Λ²}(x)=E[W s_L^T Ψ s_R|x],
  |⟨Ψ,dG_R⟩_{Λ²}|
   ≤ M sqrt(tr(Ψ^T I_L Ψ I_R)).
这是**联合 Fisher 定向乘积**，不是把隐藏 Fisher trace 或全流能量简单相加。它适用于零总动量隐藏合成；两个大 score 可配对也显式保留。一般 trace 能量只能给
  D ∫ E||dG_R||_(HS) dt ≤ sqrt(2) M Σ_j C_j,
因为 E||dG_R||_HS≤sqrt(2) M E sqrt(Tr I_L Tr I_R)，再用左右熵耗散的 telescope。在每帧六实白化 SNR 一致时 Σ C_j=O(n)，此式不要求弱驱动。

## 3. 用真实物理 curl 的 Hodge potential 对接上式

在真实 ρ 加权 de Rham Hilbert 空间，d 是 exterior derivative，δ_ρ 为其加权伴随，Δ_(q,ρ)=dδ_ρ+δ_ρ d 为非负自伴 Hodge Laplacian。v 是 1-form 且 δ_ρ v=0。实际有限 UV 物理 curl 已精确：
  dv = −2g[K,M_φ] （同一实 Fourier 坐标的反对称元，按既有 convention）。
此处 Δ_(q,ρ) 不等同于物理 K，也不等同于无曲率的标量 H。没有假设真实密度 log-concave。

对 ε>0 定义真实正则化势 Ψ_ε=(Δ_(2,ρ)+ε)^−1 dv，分布/form 上成立时，由 d,δ 与对应阶 Laplacian 的交换（标准闭合复形，先核心再 form 闭包）：
  δ_ρ Ψ_ε = Δ_(1,ρ)(Δ_(1,ρ)+ε)^−1 v = v−v_ε,
  v_ε=ε(Δ_(1,ρ)+ε)^−1 v.
于是
  Eρ[v·G_R]=Eρ⟨Ψ_ε,dG_R⟩_{Λ²}+Eρ[v_ε·G_R].
本式允许保留低 Hodge 谱/核残差 v_ε；不假装零 cohomology 或统一 gap。合并 §2，并用真实熵耗散 D∫E Tr I_R dt≤Σ C_j，
  |∂_a E_a W|
  ≤ M ∫_0^T Eρ sqrt(tr(Ψ_ε^T I_L^a Ψ_ε I_R^a)) dt
      + M ||v_ε||_{L²(ρ)} sqrt(T Σ_j C_j/D).
这里 Ψ_ε 与 v_ε 来自同一真实 ρ,v，不随数学 a 改物理；Fisher I_L/R 则使用对应实际插值 law。若严格定义域暂不可用，保留弱形状和 ε 正则化、不得默认 Ψ 有有限统一规范。

## 4. 对检测代价的可检验具体目标

可对 a∈[-1,1] 积分；M≤1 的 supremum 给真实 forward/reverse movie TV 的两倍上界。若固定驱动下能够证明
  ∫_(-1)^1 da ∫ dt E sqrt(tr(Ψ_ε^T I_L^a Ψ_ε I_R^a)) ≤ n · O(b^-κ),
且低 Hodge 残差也同阶或小，那么 n=o(b^κ) 的整部电影判错率不能离开 1/2，给直接检测窗下界。这样的界需**实际方向加权**；一般 ||Ψ_ε||_op 的全空间最坏值乘 Fisher trace 可能完全无用。若对固定 n 无统一 bound，仍须保留成本。

本次比单独条件均值或直接 curl 屏蔽更进一步：实际不同源零总动量配对已被精确表示为 **左/右隐藏 score wedge 与真实 current 2-form** 的合同。剩下任务在物理 Δ_(2,ρ) 的方向性逆谱和矩，不是再粗采原单盒 KL。特别不能把之前 B_Y 的条件直接 curl 当作 Ψ_ε 的方向范数。完整 KL 的无界 log ratio 还需额外尾部证书。未证明上述定向条件或 θ>0，Gate D 保持未通过；无新物理轨迹、未打开确认集。
