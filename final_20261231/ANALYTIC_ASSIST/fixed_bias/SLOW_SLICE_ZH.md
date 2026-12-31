# 不需要极限密度的慢变量分区与真实时钟下界

原 M1 零外场、$0\le-\tau=\beta\le .234$。记 $q=\int X,\ m=Eq,\ s^2={\rm Var}(q)$，$\chi=Vs^2\to\infty$。沿用 [时钟间隙](CLOCK_GAP_ZH.md) 的真实 Poisson 梯度 $u=\partial(-L)^{-1}(q-m)$，$T_q$ 为实际有号积分时钟。取任一有限可测分区 $\mathcal B_R$，格数固定，分区可随盒长变化。假设保留的每个格 B 概率有正下界，且在每个固定物理时长 t 上
$$
 \Pr_\mu(\mathbf1_B(X_t)\ne\mathbf1_B(X_0))\to0 .                \tag{1}
$$
允许略去概率趋零的格。这个条件直接针对原真实路径，不能从静态方差发散自动推断。

**分区定理。** 在 $T_q/\chi$ 有界的任意子列，
$$
 \boxed{\quad
 \frac{T_q}{\chi}\ge 1.0865\sum_{B\in\mathcal B_R}
        \frac{(E[\mathbf1_B u_0]/\chi)^2}{\mu(B)}-o(1),
 \quad u_0=\langle e_0,u\rangle .\quad}                           \tag{2}
$$
不作密度收敛假设。整空间只作一格时还原既有结果。各格响应可以有相反符号，(2) 保持其平方和。这也是对几乎守恒的隐藏量的约束，并不限于零模分箱。

## 1. 将无权的两个约束推到每个慢格

记 $Z=\int X^2,\ Q=\int X^4$，$E_B$ 为在真稳态按 B 条件化。取 $z_B=E_B Z,\ d_B=E_B Q-z_B^2$，$r_B=z_B-6\beta$。有
$$
 r_B\ge1.04-o(1),\qquad d_B\le12.5+3.5(r_B-1.04)+o(1).           \tag{3}
$$
在时刻零只按 B 选择完整初态，之后用真实动力学。对 $F=Z,Q$，有
$$
 |E_B F(X_t)-E_B F(X_0)|
 \le \|F\|_2\sqrt{\Pr(\mathbf1_B(X_t)\ne\mathbf1_B(X_0))}/\mu(B).
$$
二矩一致由真实全局势能界得。先在任意固定 $[1,H]$ 平均，误差由有界收敛趋零。再沿对角子列取缓慢增长的 $H_R\to\infty$，保持误差消失。[时钟间隙](CLOCK_GAP_ZH.md) 第 1 节的有理证书逐项适用于这组真实时间平均。它的终端平移与 Itô 式从任意起点都成立，也可先混合初态再做所有 Cauchy 估计。取极限时得到包含 d 的联合约束，故 (3) 成立。这里没有把 $\mu(\cdot\mid B)$ 当成新的不变律。

## 2. 不对分区指示函数求导

令 $v=u/\chi$，$E\|v\|^2=T_q/\chi=O(1)$。由真实零模方程
$$
 Lv_0=-1/\chi+\langle PX^2-6\beta e_0,v\rangle/6
$$
有 $\|Lv_0\|_{4/3}\le C$，仅用全局 Q 二矩及 v 二矩。故 (1) 给 $E_B Lv_0=o(1)$。具体地，
$$
 E_B[v_0(X_1)-v_0(X_0)]=\int_0^1 E_B(Lv_0)(X_t)dt .
$$
左边为 $o(1)$，右边可将每个 t 的选择事件从 $\mathbf1_B(X_0)$ 换成 $\mathbf1_B(X_t)$，Hölder 代价至多 $C\Pr(\text{换格})^{1/4}/\mu(B)$。固定盒恒等式可对有限时间 Poisson 近似先算，再按零模方程于 $L^{4/3}$ 取极限。

写 $a_B=E_B v_0$，用上式与 Cauchy，
$$
 r_B |a_B|\le
 \sqrt{d_B}\left(E_B\|v-a_Be_0\|^2\right)^{1/2}+o(1).
$$
这里 $E_B\|PX^2-z_B e_0\|^2\le d_B$，并不要求切片空间平移不变。(3) 给 $r_B^2\ge .0865(12.5+3.5(r_B-1.04))-o(1)$。代入上界再平方，对有限格求和即得 (2)。

## 3. 极限 Stein 测度与实际电流

设标准化 $Y=(q-m)/s$ 依分布收敛到单位方差律 $\pi$，且每个固定 t 有 $Y_t-Y_0\to0$ 于概率。这只要求有限物理时间相对于该模式越来越短。取连续点为分界的有限区间，即满足 (1)。

令 $\alpha_R$ 为实轴上的有号测度，$\alpha_R(F)=E[F(Y)u_0]/\chi$。在 $T_q/\chi$ 有界的子列，Cauchy 给全变差有界和紧性。若 $\alpha_R$ 弱收敛到 $\alpha$，则 $\alpha\ll\pi$，且
$$
 \liminf T_q/\chi\ge1.0865\int |d\alpha/d\pi|^2d\pi .            \tag{4}
$$
确实对连续有界测试用 Cauchy 再取极限即得绝对连续和二阶可积。于是可在 (2) 对连续点区间格取极限，沿逐渐加细的分区由条件期望逼近得到 (4)。

由 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)，
$\alpha_R(F)=E[F(Y)(k-J_\psi)]/s^2$。若对每个光滑紧支撑 F 有 $E[F(Y)J_\psi]/s^2\to0$，则 (4) 中的 $\alpha$ 必为
$$
 d\nu_\pi(y)=\left[\int_{y}^\infty x\,\pi(dx)\right]dy .
$$
这通过取 $F$ 的有界原函数并用 Stein 分部得到，极限只需一阶矩一致可积。$\nu_\pi$ 是概率测度。若它不对 $\pi$ 绝对连续，或导数平方不可积，则 $T_q/\chi\to\infty$。特别地，极限律内部有开间隙且间隙两侧均有正质量时，任何有界时钟比都强制实际电流在相应测试上留下首阶贡献。

若 $\nu_\pi\ll\pi$ 且导数平方可积，就有
$$
 \liminf T_q/\chi\ge 1.0865\left(1+
    \int |d\nu_\pi/d\pi-1|^2d\pi\right).                         \tag{5}
$$
括号为 1 仅在标准高斯极限成立。因为此时 $E_\pi[YF]=E_\pi F'$，对截断复指数取极限得到特征函数 $\varphi'(t)=-t\varphi(t)$。如果另有有限四阶矩，可用 $Y^2-1$ 测试进一步得到显式下界
$$
 \int |d\nu_\pi/d\pi-1|^2d\pi\ \ge\
 \frac{(E_\pi Y^4/3-1)^2}{E_\pi Y^4-1}
$$
当分母为正。由尾积分 $\int y^2d\nu_\pi=E_\pi Y^4/3$ 即得。若分母为零，极限律在 $\pm1$，属前述有间隙情形。

这里仅要求条件电流对固定测试弱消失，没有将 $R_F/\chi\to1$ 当成这个条件。未假设每个盒的 $\kappa^2$ 一致可积。式 (2) 与 (4) 即使电流不消失仍成立，不能从 (5) 反推原过程的电流消失。
