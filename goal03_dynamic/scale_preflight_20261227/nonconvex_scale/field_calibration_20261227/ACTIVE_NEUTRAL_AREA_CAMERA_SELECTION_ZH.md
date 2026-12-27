# 中性不同源环流的精确 Stratonovich 面积与 A/B 最低可见阶

接续 NEUTRAL_CONJUGATE_SOURCE_DIRICHLET_PROTECTION_ZH.md、ACTIVE_LOW_CHARGE_COBBOUNDARY_MARTINGALE_ZH.md 及真实 movie 左右 Fisher–Hodge 分拆。这个检验区分同源径向 / 对称乘积的边界项和不同源反对称的真正环流。没有把合成 Gaussian OU 当成实际 TIRG 物理。

## 1. 真实正反路径的一形式恒等式

对任意足够正则、平方可积的实一形式 α(X)，真实平稳扩散 dX=b_+ dt+sqrt(2D)dW_+，逆时扩散 b_− 与正时的差为 2v。定义 Stratonovich 有向线积分 J_α=∫_0^T α(X_t)∘dX_t。正向与倒放 Itô 转换：

  J_α=∫_0^T [α·b_++D div α]dt+M_+,
  −J_α=∫_0^T [α·b_−+D div α]dt+M_-,

各 M± 的第二矩为 2D T Eρ||α||²（同条真实路径的不同 filtration，不假设独立）。两式相减消去共同 Hess/梯度转换项：
  J_α=∫_0^T α·v dt+(M_+−M_-)/2.
对全电影 Y 条件化：
  ||E[J_α−∫α·v dt|Y]||₂≤sqrt(2D T Eρ||α||²).

取 α=f dg−g df（复杂源先取实部），则
  α·v=f A g−g A f,
  J_α=∫ f∘dg−g∘df,
是有向随机面积（未除 2）。相比之下 f Ag+g Af=A(fg) 的对应 1-form 是 d(fg)，确实为端点。不能把不同源的反对称 loop 当作另一个边界。噪声项可用 D 与实际梯度矩定价；剩下要控制的是相机条件面积本身及其与真实 signed test 的配对。

## 2. 真实 A/B 相机的低阶中性面积选择

由冻结相机，复模 z_i 的角色分别为实际代表 k_i，bar z_i 为 −k_i。反射把 z_i→bar z_i，真实空间平移/反射不改变正向/逆向电影；任何反射偶、平移不变 likelihood contrast 因而只与**零总电荷、反射偶**的 signed area 线性配对。双奇源乘积仍然是偶的，不能继续略去。

对两个不同 monomial f,g，α=f dg−g df 的总电荷为 k_f+k_g，总多项式阶为 deg f+deg g（微分 dz 计一个源阶）。枚举六个变量 z1,z2,z3,bar z1,bar z2,bar z3：
- 二阶中性只有 3 个同一模的 z_i dbar z_i−bar z_i dz_i，均纯虚、反射奇，因此它们单独与真正反射偶电影 contrast 正交。**并非区域环流为零**。
- A 的最短非平凡相位闭合关系 k1+2k2+k3=0，三阶不存在中性面积对。
- B 的闭合 −k1+k2+k3=0，三阶有六个 monomial pairs（包含共轭），例如 f=bar z1,g=z2 z3，Re(f dg−g df) 是允许的中性反射偶环流候选。
- A 到四阶才允许相位闭合面积，例如 f=z1,g=z2² z3。同时 A/B 可有不依赖相位闭合的径向四阶面积，例如 f=|z1|²,g=|z2|² 的 f dg−g df。完整整数枚举计数 A 四阶 40 对（31 对有反射偶分量），B 四阶 30 对（21 对有反射偶分量）；它们不是线性独立维数，也未证明有非零系数。

因此 A/B 的局部低阶中性环流候选空间确实不同。该选择是对实际电影的全阶空间反射/平移，不依赖弱驱动；真实生成元滤波若保持实际电荷与反射，选择仍成立。但滤波后函数不一定是原始低阶多项式，故不能把 monomial counting 当作所有隐藏中性源的消除证明。

对 f,g 为白化低坐标且实际 α 梯度平方矩满足 E D||α||²=O(b^-2)（线性坐标由二阶 SNR 足够；高阶多项式必须验证更高矩，或用有界 Gaussian-smoothed tests），上述面积 martingale 残差在 T~b^β,β<2 时 O(b^-1+β/2)，面积项本身仍须由真实相机 Fisher/Hodge 方向或时间传播支付。

## 3. 反例与采样频率

合成旋转 OU：dZ=(−D I+ω J)Z dt+sqrt(2D)dW, J(x,y)=(-y,x)，stationary covariance I。对 f=x,g=y，α·v=ω(x²+y²)，平均 2ω，中心化环流也不是 A 作用某个单值角函数，因为同一半径非零角平均。D→0 时固定 T 的 martingale 残差可消失，真实面积仍存在。该负对照**不具备 TIRG 的实际空间反射对称**，不能用于反驳 §2 选择规则。
独立 Gaussian 读噪不改变两时刻弦的均值：E[X_0 Y_h−Y_0 X_h]=2 exp(−Dh) sin(ωh)。在 ωh∈πZ 时 sampled full OU process 反而可逆，虽然连续面积非零，故没有依据把实际冻结 cadence 的多帧面积直接替换成连续面积。附数值精确公式和整数枚举 JSON。

尚未匹配协作方两个实际负交叉项的具体源和权重，尤其不同源中性 loop 的条件面积仍是核心。此处不宣称实际 θ>0，不开启 Gate D 或确认集，也无新增物理轨迹。
