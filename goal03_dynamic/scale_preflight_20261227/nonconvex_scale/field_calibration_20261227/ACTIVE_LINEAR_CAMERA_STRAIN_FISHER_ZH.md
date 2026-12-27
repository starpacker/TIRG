# 原 A/B 低线性坐标上的真实 [H,A]：方向 Fisher 恒等式及 b^-2 界

上一真实 current strain Hodge 能量提供一般相位空间微分成本。对于原冻结相机的**直接线性 Fourier 方向**，可利用真实 stationary score 的单方向 Malliavin 估计与实际平移/立方格对称性，得到远强于全空间 strain Cauchy 的精确压缩式。这是关于原真实主动生成元，而非 Gaussian 近似。

## 1. 单方向 score 代价不乘模式数

实际实 Fourier 基 e_i 归一化、完整共轭对，固定物理 UV Λ 下 ||e_i||∞≤sqrt(2)，||∇_space e_i||∞≤sqrt(2)Λ。真实 Jacobian
  Db e_i=−(K_i+r)e_i−(u/2)P(φ²e_i)+2gP(∇φ·∇e_i).
于是 ||Db e_i||²≤C(1+Q)（Q=∫φ⁴），常数与 N, i, b_len 无关。前文固定物理时长 T 的真实 adapted Malliavin score 表示对该单方向：
  −score_i(X_T)=E[M_i|X_T],
  M_i=(1/sqrt(2D))∫ (e_i/T−(t/T)Db e_i)·dW.
由 Itô isometry 和已证真实 Q 矩，
  D I_i = D E score_i² ≤ C_T E(1+Q)=O(1).
关键完整 HS 代价 DN 在此缩成单方向 D；也有 E|D score_i|^p=O(D^{p/2}) for each fixed p≥2。这里 score 是实际 stationary density 的坐标 score，不是被动 Hessian，也不是相机噪声 score。

## 2. 实际线性 block 的精确 Fisher/质量等式

设真实 ρ 的 Fisher matrix I=E score score^T。真实平移不变性使 Eφ²(x)=M2=E||φ||² 空间常数，E∇φ=0，故
  E Db_ij = −(K_i+r+u M2/2) δ_ij
（完整 Fourier 正交基、空间导数均方；均匀共轭场 H 无 Jacobian）。
由于 v=b−D∇logρ，平滑有限维分部（用前面已证矩及 cutoff）：
  E Dv = E Db+D I.
I 与真实平移表示对易，在每个实共轭旋转 block 上是标量、不同波矢块间为零；它是对称正半定。实际空间格的立方旋转/反射还使同几何 orbit（坐标轴置换及符号反转）的 I_i 相同，而不是假设任意同壳都等同。

对直接白化线性相机坐标 f_i=φ_i/σ_i，精确 [H,A] 形式为
  ⟨f_i,[H,A] f_j⟩
    = D/(σ_i σ_j) E[(Dv+Dv^T)_ij]
    = 2D/(σ_i σ_j) [D I_ij − (K_i+r+u M2/2) δ_ij].
所以 off-block 元精确为零，同对两个实 quadrature 标量相同。由单方向 I_i 真实上界，整个固定六维 camera block 的 norm=O(D/σ²)=O(b_len^-2) (d=3、σ_phys~b^-1/2)。这较上一使用 E||Dv||² 的通用 O(b^-1/2 log b) 估计更强。未规范化物理单位的矩阵，不可直接抹掉逆谱和临界时钟成本。

还由真实 div(ρv)=0 与 score 积分分部，E div v=0，故
  D tr I = tr K + N r + (u/2) N M2.
该全 trace 身份是精确取消；不表明每个低模式的括号为零。可用于独立检查 stationary score estimator，但不能只从 trace 推出单模方向。

## 3. A/B 的精确对照和局限

实际 A/B 共同选 (1,0,0),(-1,-1,0)，第三模分别 (1,2,0), (2,1,0)，后一对由真实立方格坐标交换等距。冻结单壳相同白化噪声，所以 **原六个直接线性坐标的 [H,A] 压缩矩阵在 A/B 对应标记下完全相同**。因此这个 block 即使已有 b^-2 物理衰减，也不能解释 A/B 不同的额外慢化指数；差异必须在不同相位闭合、非线性复合源、隐藏动态传播或其组合中产生。

这不意味着实际 resolvent [A,R] 在 camera subspace 的压缩也相同，因为 resolvent 可先后传播到高阶隐藏源。后续须控实际低 eigenspace 与 linear block 的对接、传播方向 Fisher 与中性 loop。没有证明 θ>0/Gate D，未新增真实物理采样。
