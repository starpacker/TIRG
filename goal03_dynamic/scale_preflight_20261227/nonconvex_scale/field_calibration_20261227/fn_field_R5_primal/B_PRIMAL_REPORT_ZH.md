# R5 全立方轨道 OU primal b 的 Gaussian 证据（局部数学，非 Gate PASS）

固定实际 R5 被动模型，515 个 Fourier modes，r=-1.9815948315247183,u=5/3（使用实际二进制冻结量），K=9|k|²，Gaussian 质量 a=2.9078145815721927。相机 B 三复模归一化 S 与真实 OU rate 用 native 二进制数的精确十进制展开固化于 PARAM.txt。无任何新物理采集，不使用 confirmation。

设 f_i=|z_i|², g=Re(conj(z_0) z_1 z_2), ω=Σ rate_i,
α_i=(ω−2rate_i)/(ω+2rate_i), β_i=4D_i(1+2α_i)/ω, D_i=1/(2S_i²)。
记真实被动漂移的 OU 残差 `R_k=(rate(k)-K_k-r) X_k-u (ΠX³)_k/6`，方向导数 D_R 沿 R。原始 native `evaluate` 的第 i 个径向/closure pair residual 精确等于
[
b_i=((1-α_i) f_i-β_i)D_R g-(1+α_i)g D_R f_i.
]
对所有48个 signed coordinate permutations 平均；由于 camera 平面结构，24个不同有序 triples 各重复两遍。每个 cubic 三模组合带正确 1/3/6 重数。先构建完整真实 signed polynomial，统一 canonical Fourier monomial 后 Wick normal order，不将单一观察方向的 norm 当轨道 norm。native deterministic complex fixture 对三 pair 最大差 1.39e-16。

## Gaussian mean 和二阶范数

整体多项式奇次，Gaussian mean 严格零。协方差 E[X_k X_l]=δ_{k,-l}/(K+a)，Hermitian 实场。每个排序的 Wick monomial 的独立 L2 mass 为 c²·Π multiplicity!·variance。长双精度 IEEE nearest（至少64位有效数字），raw/normal-order每 pair 最大7.54M/5.67M 调用，采用累计绝对系数质量 ×1e-8 的向外 guard（显著超过 <1e-10 的基本 gamma 累积界）；正和及 moment block 再各用相对1e-8 guard。所有整数索引、组合重数、排序与模式支持精确；非 exact rational 系数。三组区间如下：

| pair | Gaussian L2 interval | Gaussian L4 upper | true Gibbs L2 upper (density L2) |
|---|---:|---:|---:|
|2|[1.4716471074,1.4716472477]|10.792171|14.251061|
|4|[1.5360287948,1.5360289235]|10.918455|14.417819|
|5|[1.5204897039,1.5204898310]|10.447154|13.795466|

## 第四矩上界推导

对 n 阶 Wiener chaos tensor T_n=√(n!) f_n，使 `||T_n||²=Var(I_n(f_n))`。按 flattening r / (n-r) 将正 norm-square mass 依 r 个 Fourier index 总 momentum 分块；平移不变性使不同 charge 的交叉 block 为零。若块 Frobenius² mass 为 B_k，则 `||T_n⊗_r T_n||²≤Σ_k B_k²`。r=1 的 charge 完全确定单 Fourier index，此界 exact（除 coefficient guard）。向下对称 r↔n−r。r=0,n 用 Var²。

四顶点 Wick multigraph 无自环，边重数 e_ij，degree 等于对应 n_i，系数 `sqrt(Π n_i!)/Π e_ij!`。沿三个可能 opposite vertex cuts 切分，每一 cut 的 contraction 用 Cauchy-Schwarz，例如 `||T_a⊗_eab T_b||·||T_c⊗_ecd T_d||`；混合 contraction norm² 再 ≤ sqrt(self_A_a[eab] self_A_b[eab])。取三 cuts 的最小合法上界。总计 1270 个 labelled multigraph terms（包括本应消失、但 guard 保留的 degree1 项）。所有正上界由 mpmath iv 50 digits 计算，得到表中的 L4。不是 actual fourth moment equality。相对于真正的 Gibbs RMS nominal 1.18–1.40，严格 L4 上界太松，不能据此取得 R5 gate。

更强的密度 Lp transfer（若 p>2）： `||b||_{L2(μ)}≤sqrt(||D||_p)||b||₂^(1−2/p)||b||₄^(2/p)`。其独立 directed nested BL 结果另见 P_NORM 报告。此处不将 Gaussian norm 替代为 actual Gibbs norm。 
