# 左右隐藏漂移预测的转置差：残差边界精确抵消，剩余 commutator 关联普通弛豫

协作方报告的 12×12 联合 Fisher 判据与零总动量隐藏协方差提示应直接研究**forward/reverse transpose difference**，而非每个预测值的绝对大小。这里给出一个对任意真实相机 posterior residual operator 成立的精确模块：对同一单态源、真实主动 forward/reverse resolvent，显式常数 coboundary 项在转置差中取消；剩余 Dirichlet 项及一个可由独立时间对称弛豫定价的 commutator。尚未独立读到协作方具体方程文件，不声称覆盖其全部实际 12×12 项。

## 1. 残差算子与真实时间反向

真实驻态 ρ、L_±=−H±A。对一个固定时刻 X_t 与全电影 Y，其条件算子 C_t f=E[f(X_t)|Y]，G_t=C_t^* C_t，Q_t=I−G_t。对任意单态 f,g，
  ⟨f,Q_t g⟩ = E[Cov(conj(f),g|Y)].
Q_t 非负、自伴、≤I。它包括真实隐藏条件协方差，而非用条件均值乘积来代替。将完整正向电影与其倒放对应、时间 t↔T−t，则 reverse 对应的 Q_(T−t) 与 forward Q_t 完全相同（倒序是观测空间的等距同构）。取该共同 Q。

令 ζ=λ+iω, λ>0，R_+=λ(ζ−L_+)^−1，R_-=λ(barζ−L_−)^−1，所以 R_-^*=R_+。对一组单态测试 f_i（可选六个原白化相机实坐标及合法复合源），定义
  B^+_{ij}=⟨f_i,Q R_+ A f_j⟩,
  B^-_{ij}=⟨f_i,Q R_- (−A) f_j⟩.
真实 forward-minus-reverse-adjoint 是
  B^+_{ij}−conj(B^-_{ji})
    =⟨f_i,(Q R_+ A−A R_+ Q) f_j⟩.
条件算子来自全电影，不必随 H/A 交换。复共轭频率与反向 drift 符号都不能遗漏。

## 2. 常数边界抵消和耗散界

利用 A=L_++H，L_+ 与自己 resolvent 交换，
  R_+ A=ζR_+−λI+R_+ H,
  A R_+=ζR_+−λI+H R_+.
故完全精确
  Q R_+ A−A R_+ Q = ζ[Q,R_+]+Q R_+ H−H R_+ Q.
**−λQ 常数边界两侧精确抵消**，不是用三角不等式粗略抛弃，也不要求 Q 与动力学交换。剩下 commutator 是观测 posterior 与真实动力学的非交换性：Q=I−C*C, [Q,R]=−[C*C,R]。

对任何 u，真实正反 dissipative energy completion 给
  ||R_+ H f|| ≤ .5 sqrt(λ E_f),
  ||H^1/2 R_+ u|| ≤ .5 sqrt(λ)||u||,
其中 E_f=||H^1/2 f||²；第二式由 λ||R u||²+||H^1/2 R u||²≤λ||R u||||u|| 得到。于是
  |⟨f_i,(Q R_+ H−H R_+ Q)f_j⟩|
  ≤ .5 sqrt(λ) [||Q f_i|| sqrt(E_fj)+||Q f_j|| sqrt(E_fi)].
若 f_i 是实际在该时刻用白化 Gaussian 测量的直接实坐标，则
  ||Q f_i||²≤⟨f_i,Q f_i⟩=E Var(f_i|Y)≤E|f_i−Y_i|²=1
（也可用真正 conditional Fisher posterior variance 进一步缩紧）。物理三维 D~b^-3，σ_phys~b^-1/2，则 E_fi=D/σ_i²=O(b^-2)。支付归一化 λ^-1 后，耗散残差在 λ~b^-β, β<2 为 O(b^-1+β/2)，对所有空间电荷有效。若 f_i 不是直接观测或为非线性源，必须重新支付 Q f_i 与 E_fi，不能沿用数值1。

## 3. commutator 精确归结到普通实际弛豫 modulus

对任意复频率，引入 c=λ/ζ；常数乘子和 Q 交换，所以
  |⟨f_i,[Q,R_+]f_j⟩|
  ≤ ||Q f_i|| ||(R_+−cI) f_j||
     +||Q f_j|| ||(R_+^*−bar c I) f_i||.
R_+−cI=∫_0∞ λ exp(−ζt)(P_t−I)dt。三角、Jensen、stationary conditional expectation contraction 得
  ||(R_+−cI) f||²≤∫_0∞ λ e^(-λt)||P_t f−f||²dt
                          ≤∫_0∞ λ e^(-λt) E|f(X_t)−f(X_0)|²dt.
反向同样，且真实 stationary 两时刻的标量平方增量正反相同。这是实际**时间对称**普通弛豫的 Laplace 模量，不需要测时间箭头或使用 Gaussian OU 替代。

如果独立物理证据能证明低相机源在所有相关 t 上（短时和大时由 min 合并）
  E|f(X_t)−f(X_0)|²≤C min(1,(t/τ_b)^γ), γ>0, τ_b~b^z,
则上述范数≤sqrt(C Γ(1+γ))(λτ_b)^(-γ/2)。在 ω=O(λ) 时，支付 λ^-1 的完整 transpose difference 满足
  O(b^-1+β/2)+O(b^(-γ(z−β)/2))  for β<min(2,z).
因此**对于这一实际残差矩阵结构**，只需可独立检验的普通弛豫短时模量，就能直接压低中间频段的隐藏预测转置差；不需要通过待测的时间箭头指数调参。真实中性复合源若满足同型条件也可用。

## 4. 真实现有静态材料与未证范围

R3_R4_R5_R6_camera_comparison.json 与 R6_static_camera_202612270890_lags.json 已保存时间对称 lag、SNR、frame/τ。R6 各 shell 9/18/45 的首帧 signal ACF 分别 .95358859 / .91969435 / .82519783；它们不是零间隔极限或全部尺度的严格 modulus 证书。四个固定 lag 都是同一帧距整数倍，无法仅从中排除亚帧高频 aliasing；原采样数值误差也要保留。故**不能把以上新条件当作已经验证**。可利用现有 raw static receipts 进一步检验或推导，不能未经授权重新购买箭头轨迹。

仍需核对协作方实际 signed spectral 交叉项确实能组织成上面的 forward-minus-reverse-adjoint，及两端来源不同时如何使用各自 Q_t 或跨时条件协方差；不同形式不能泛化。低频极限 β≥z 或临界 β≈2、中性不同源面积以及 whole movie 的无界 KL tail 都未由本 identity 解决。Gate D/θ>0 保持未通过，无新增物理计算。
