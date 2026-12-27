# 全电影预测的正反 Doob 方差恒等式：隐藏 signed-gradient 能量与相机注入

本次强化 69ddf6f2 的互信息熵耗散界：用真实正反 **Doob martingale 的方差守恒**，得到对任意 L² 电影测试的全时段精确预算（不再要求有界 W，也不随帧数付线性容量）。并把 signed-gradient 在各个实际 Gaussian 读出时刻的注入精确定位在六个可见坐标。它保留隐藏和测量创新损耗，与此前左右 Fisher–Hodge 的反对称楔积接口直接相关。

## 1. 正、反两边真实电影预测 martingale

在固定真实 stationary path（L_+=−H+A,L_−=−H−A，H=-D Δ-D score·∇）上，真实 sensor times t0=0<…<tlast=T，独立 Gaussian G_j。任取实 W(Y)∈L²。实际 forward filtration 在每个时刻含已发生隐藏轨迹和已产生读出噪声，before first camera 初始含 X_0。令 M^+_t=E[W|forward filtration]。在开 gap，给定过去记录 L_i 与 X_t=x，未来预测
  Φ_R(t,x,L_i)=E[W(L_i,R_i)|X_t=x].
由 Markov 性 M_t^+=Φ_R(t,X_t,L_i)，在 gap 满足真实 backward PDE。连续 martingale integrand 为 sqrt(2D) a_R(t), a_R=∇_x Φ_R(t,X_t,L_i)。每帧有读出创新 jump J^+_j=M^+_{t_j+}−M^+_{t_j−}，与连续 martingale 正交。对任意电影 L² 测试，可由有界光滑简单函数逼近、Doob isometry 和 form 闭包推广，勿假设 W Markov 或 time-adapted。

真实倒放 filtration 同样有 a_L(t)、J^-_j，逆向初态为 X_T。两个正反 martingale 在同一记录上定义，未假定相互独立。
记全电影给定状态预测 f_t(x)=E[W|X_t=x]，G_R=E[a_R|X_t=x]，G_L=E[a_L|X_t=x]。由于在 gap 左右条件独立，直接微分两侧 likelihood 乘积，
  ∇ f_t=G_R+G_L,
  G_R=E[W s_R|X_t], G_L=E[W s_L|X_t]（前文真实 hidden conditional score）。
令 V_R(t)=E||a_R−G_R(X_t)||²，V_L 同理。这是真实隐藏条件方向损失，而非人为丢弃。

## 2. 精确全电影方差预算

Forward Doob isometry：
  Var(W)=Var(f_0(X_0))+Σ_j E|J^+_j|²
          +2D∫[E||G_R||²+V_R]dt.
Reverse 同理，端点 f_T、J^-、G_L、V_L。两式相加，用 parallelogram：
  **2 Var(W) = V_end + J_noise
      + ∫ E_{f_t} dt
      + D∫ E||G_R−G_L||² dt
      + 2D∫(V_R+V_L)dt.**
其中 E_{f_t}=D E||∇ f_t||²，V_end=Var f_0+Var f_T，J_noise=Σ E(|J^+|²+|J^-|²)。全部项目非负。这里同时保留**实际 hidden direction loss、真实双向测量创新、边界和 signed-gradient**，不存在把每一步最坏值累加为 n² 的问题。

直接推出任意 L² movie test 的实际时间 H 谱界：
  ∫_0^T||P_{H≥λ} E[W|X_t]||²dt≤2 Var(W)/λ,
与 n、SNR 和空间电荷无关（不要求 W 有界）。由对偶
  ||E[∫_0^T F_t(X_t)dt |Y]−E∫F_t||²_{L²(Y)}
       ≤ 2∫ ||H^-1/2 F_t||² dt
对 centered form sources 成立。此部分本身是普适 Markov/Kipnis-Varadhan 类型方差控制，不能用作**相机特异**屏蔽；更有价值的是上面精确的创新/隐态方向预算，以及全部电影时间谱平均条件界：
  (1/T)∫||P_H≥λ f_t||²≤2 Var(W)/(λ T).
不像原互信息 bound O(1/(λ h))，长电影 n 大时有额外 T=(n−1)h；但 actual total additive source pairing 仍须积分时间权重。

对真实固定-drive 的数学 stationary interpolation L_a=-H+aA，上一 Duhamel 已证
  ∂_a E_a W=(1/2)∫ Eρ[v·(G_R−G_L)]dt.
故以 B_signed=D∫E||G_R−G_L||²（上述 exact residual）得
  |∂_a E_a W|² ≤ T Eρ||v||²/(4D) · B_signed.
B_signed 不是任意 Fisher trace；由 2Var W 减去两个真实端点、两侧观测创新、hidden gradient variance 和 ordinary E_f 精确决定。若能证明 actual relevant W 在这些非 signed 方向消耗了绝大部分预算，就得到直接控制整部 movie 的 TV/观察 Fisher 路线。当前未证明其统一小量。

## 3. 真正 camera-specific：signed-gradient 的读出时刻跳跃

在 t_j 的两侧，分割 past/future 将同一个独立 Gaussian 读出从右移入左。给定 X_tj=x，原读噪 likelihood score s_j=C_wh^* G_j。其余左右记录条件 law 在极限处相同，所以
  G_R(t_j−)−G_R(t_j+)=E[W Cwh^* G_j|X_tj],
  G_L(t_j+)−G_L(t_j−)=同一项.
因此 ∇f_t 连续（单态条件 film prediction 的值也连续），但 signed difference S_t=G_R−G_L 的跳跃
  S(t_j−)−S(t_j+)=2 Cwh^* E[W G_j|X_tj].
端点用空过去/空未来的同型极限处理。读出仅沿原六实 camera directions 注入，隐藏非零垂直动量方向不直接得到注入。

并且 forward innovation J^+ 的 Gaussian 一阶 chaos 给（条件过去及 X_tj）
  E||E[W G_j|X_tj]||²
    ≤E||E[W G_j|forward before readout]||²
    = E||E[J_j^+ G_j|before]||²≤E|J_j^+|².
最后一步是条件 Gaussian Bessel；W 经过 future conditional expectation，读出噪声独立于 before。总计
  D Σ_j E||S(t_j−)−S(t_j+)||²
    ≤4D||Cwh||² Σ_j E|J_j^+|²
    ≤4D||Cwh||² Var(W).
物理三维 D~b^-3、低相机白化 σ~b^-1/2 时，右端 O(b^-2 Var W)，即实际 signed-gradient 的**总读出注入代价**为正幂小，且独立 n。不要求 Gaussian latent law 或低 SNR。

另外在 gap 中，真实两侧 PDE 与 conditional score 给出标量连续性式
  ∂_t f_t + A f_t = D δ_ρ S_t,  δ_ρ = −div−score· ,
（插值 a 时将 A 换成 aA）。这将实际时间预测差、真实当前和 signed gradient divergence 联到同一方程。此前 dS=2dG_R 由左右 score wedge 决定，所以 divergence 与 curl 的信息都已经明确；并未证明 gap 内 solenoidal S_t 不放大。

## 4. 真正剩余条件与下一步

这个预算使完整 movie 的任意 L² 测试（包括 sign-contrast 或在真实 L² 定义域内的 log ratio）有明确的中间时间谱成本，并识别了实际 camera-only 小注入。若从真实物理 Db/strain 或 Hodge 传播证明 gap 内 signed solenoidal gradient 没有抵消这个注入的小量，即可与真实 current Fisher pairing 拼接。仅有一个小注入不能排除隐藏 slow reservoir 或 rotation（此前 OU 负对照），所以尚不能推断 B_signed 或实际 θ>0。对 unbounded log ratio 仍须证明 L²/tail 统一，真实 critical z 与源规范化也要保留。Gate D 未通过；本次无新增物理轨迹。
