# 无需知道左右，也能利用两个通道的差

[第一轮](RING_RESULT_ZH.md)在参数 B 遇到较大误差。旧估计器只用公开通道的和，通过 $Q-D^2$ 得到 $b^2$。这里保留通道的差，从一个复比值一起得到 $D$ 与带未知符号的 $b$。最后才平方。**任意给定的正窗口都行。** 无须取短时极限或事先提供动态响应曲线。

## 1. 可测的复数

沿用[双读数 M2 模型](PAIR_ZH.md)，用复数表示二维向量，记 $p_o$ 为二维实梯度合成的复数。$T$ 是整批物理播放方向，$S$ 是隐藏的公平仪器左右位，$d=\pm1$ 是公开的探头次序。相对角为 $Sd\phi$，先取 $\phi=\pi/6$。$T$ 指[反演隐场](REVERSAL_ZH.md)。所有两端乘积都可在每对读数排序后计算。

对正向隐场的局部向量 $u(0),v(t)$，记 $\mathcal C_{uv}=E[\bar u(0)v(t)]/2$。在等量的两个公开编号上，用
$$
 L_1(y)=y,\qquad L_3(y)=\tfrac43(y^3-3\sigma^2 y),\qquad
 K_d=1/\cos\phi+\mathrm i d/\sin\phi .
$$
若 $u,v$ 分别为原场或其模平方乘原场，选择相应的一次或三次读数。只要两端至少一个是一次，噪声平均后，共同旋转消掉所有第三谐波，因为对端只有第一谐波。在正向下，给定 $S,d$，
$$
 E[L_k(Y)L_l(Z)]=\cos\phi\operatorname{Re}\mathcal C_{uv}
                      +Sd\sin\phi\operatorname{Im}\mathcal C_{uv}.
$$
倒放由伴随和内空间反射把虚部变号。乘 $K_d$ 后在两编号上平均，得到 $\operatorname{Re}\mathcal C_{uv}+\mathrm i TS\operatorname{Im}\mathcal C_{uv}$。混合的一、三次项使用两端次数交换后的对称平均。注意三次乘三次**不能**直接这样取虚部，因 $\sin(3\pi/6)=1$。新方法不需要这种动态矩。

## 2. 一个恒等式

记
$$
 \mathcal U(t)=E[\bar z_o(0)z_o(t)]/2,\quad
 \mathcal V(t)=E[\bar z_o(0)p_o(t)]/2,\quad
 \lambda=-D+\mathrm i b .
$$
由于 $L z_o=\lambda p_o$，$L^*z_o=\bar\lambda p_o$，对 $\mathcal U$ 分别在右端或左端求导得到
$$
 \mathcal U'=\lambda\mathcal V,\qquad
 \mathcal V(t)=E[\bar p_o(0)z_o(t)]/2 .
$$
所以交换两端响应后的对称平均不损失所需的复相关。最近邻一次项用空间反演交换位置，现场混合项直接用上式。在一维环，$\mathcal V=(\theta_1+2\theta_2)\mathcal U-2\theta_2\mathcal U_{\rm near}+\theta_3\mathcal U_{\rm cubic}$，其中最后一项为同站一次与三次项。对于一般维数，按 $2d_{\rm space}$ 个邻点求和。

以波浪号表示把虚部乘 $TS$，$[F]=H^{-1}\int_0^H F(t)\,dt$，$w(t)=1-t/H$。一次分部直接给
$$
 \boxed{\quad
 L_*=\frac{[\widetilde{\mathcal U}]-\mathcal U(0)}
                  {H[w\widetilde{\mathcal V}]}
     = -D+\mathrm i TS b,\qquad
 s=\frac{2J_0(\operatorname{Im}L_*)^2}{-\operatorname{Re}L_*} .\quad}        \tag{1}
$$
静态矩提供 $\theta,J_0$，$\mathcal U(0)$ 也可用所有单点二阶矩扣噪。额外给出 $S$ 与驱动符号时，虚部符号决定 $T$。没有 $S$，虚部模仍可测，方向信息严格为零。必须在同一个共享符号下取比值。若 $S$ 每对独立重抽且不留分组关系，不能使用此法。

## 3. 为什么不会在有限窗口失效

取 $\rho=D_{\min}\theta_{1,\min}>0$。强凸 Gibbs 引出的 Poincaré 不等式和反对称项的零能量贡献给出中心化半群收缩，故
$$
 |\mathcal U(t)|\le\mathcal U(0)e^{-\rho t}.
$$
由 Gibbs 分部和 Cauchy，
$1\le\mathcal U(0)J_0$。又 $J_0=\theta_1+2d_{\rm space}\theta_2+4\theta_3\mathcal U(0)$，$\mathcal U(0)\le1/\theta_1$，故可取体积一致上界 $J_{\max}$。设 $M=\sup|\lambda|$。于是对每个 $H>0$，
$$
 |H[w\widetilde{\mathcal V}]|
   \ge\frac{\mathcal U(0)-\operatorname{Re}[\mathcal U]}{M}
   \ge\frac{1-(1-e^{-\rho H})/(\rho H)}{M J_{\max}}>0 .                  \tag{2}
$$
证明不要求相关函数单调，也不要求它没有过零点。窗口指动态间隔在 $[0,H]$ 上连续均匀随机。只有单一固定间隔的数据不能套用。

条件于 $S,T$，全部积分都是原始矩的固定线性组合。独立制备时均方误差为 $O(1/n)$。同一条轨迹采用[镜像日程](STREAM_ZH.md)时，其第 3 节的协方差求和同样适用，条件均值的目标是带 $TS$ 的复数。由 (2)、静态 Gram 下界、扩散下界，按参数类保护求解并截断到有界范围，局部 Lipschitz 与补事件二矩界给出 $E|\widehat s-s|^2\le C_H/n$。小正驱动区间的二点下界不变。$C_H$ 允许依赖窗口，不能把一致可逆理解成任意长短的窗口都好用。

## 4. 零驱动附近的额外好处

对独立制备的记录，带保护的耗散估计还满足
$$
 E|\widehat s-s|^2\le C_H\left(\frac{b^2}{n}+\frac1{n^2}\right).
$$
条件于 $S,T$，所有固定阶原始矩都有一致四阶中心矩界，样本均值的四阶误差为 $O(n^{-2})$。在真矩邻域外以四阶 Markov 不等式支付 $O(n^{-2})$，在邻域内，令 $\Delta$ 为矩误差的范数，平方映射使耗散误差至多 $C_H(|b|\Delta+\Delta^2)$。取二矩即得。特别地平衡时均方根误差可按 $1/n$ 下降。这个上界针对共享标定和正则化求解，冻结实验的数值保护阈值仅用于排除浮点退化。

[冻结实现](ratio_observer.py)保留首轮求解器作并行比较。核验见[复比值检查](check_ratio.py)。
