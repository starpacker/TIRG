# 同一锐外壳上中心漂移的有号联合界

使用 gain.md 和 separated.md 的固定物理驱动假设、真实连续低历史、标记及记号。设 $A=D_H b_H(L+m)$ 是在条件均值处的真实工程 Jacobian，$k(t)=e^{\kappa t}$，$\kappa\asymp R^2$。定义 $N=b_H(L+H)-b_H(L+m)-A\xi$，$\xi=H-m$。$M$ 是原壳上的确定性对称压缩。记 $\epsilon_R=Ce^{-cR^2}$，常数可变。以下首式可取任何低历史可预测的对称压缩，第二式需固定测试。
$$
 E\int k |u|\, |\operatorname{Cov}_\pi(Q,\xi^T M(N-\pi N))|dt
   \le CpJ+\epsilon_R,                                            \tag{20}
$$
$$
 \left|E\int k u\operatorname{Cov}_\pi(Q,\xi^T M A\xi)dt\right|
   \le CpJ\sqrt{\log(eR)}+\epsilon_R .                           \tag{21}
$$
原投影乘子 $M=P_H M_eP_H$ 包含在内。第二式是时间与概率相加后的**有号**上界，不能对被积量先取绝对值。由于 $M$ 任意，等价地由对称矩阵的迹对偶，
$$
 \left\|\operatorname{sym}E\int k u
       \operatorname{Cov}_\pi(Q,(A\xi)\xi^T)dt\right\|_1
 \le CpJ\sqrt{\log(eR)}+\epsilon_R ,
$$
左侧为核范数。这里不需要外壳以外的 Galerkin 力任何逐点估计。

## 1. 非线性余项的向量代价

由 gain.md 第 4 节非线性分解，对任意壳单位向量 $v$ 用 (3)，得到
$$
 R^{-2}|N|\le C_w(\|\psi_m\xi\|_2|\xi|+|\xi|^3+|\xi|^2),
 \qquad \psi_m=(L+m)/\sqrt R .
$$
关键乘积 $\langle v,\psi_m\xi^2\rangle$ 以
$\|\psi_m\xi\|_2\|v\|_4\|\xi\|_4$ 控制，正好抵消 $R^{-1/2}$。该结论对整向量成立，无需先选出低频方向。

由 (2) 在均值到实际场的线段上积分，
$$
 \xi\cdot(b_H(L+H)-b_H(L+m))\le-\Lambda|\xi|^2
             -\tfrac{c_0}4 R^2 \|\psi_m\xi\|_2^2 .
$$
用到 $\int_0^1(a+tb)^2dt\ge a^2/4$。对 (4) 取迹，在 gain.md 的停止时间前对任意低历史停止时刻分部积分，得非负适应积分
$\int 1_{t<\sigma} k R^2 \pi\|\psi_m\xi\|_2^2dt$
的剩余条件期望有常数上界。用 separated.md 第 3 节的层积分及 Doob，
$$
 E\int k R^2 |u|^2 \pi\|\psi_m\xi\|_2^2dt\le C p^2+\epsilon_R .
$$
在此处或任意同类界中加入固定次数 $|\xi|^j$ 只损失常数与指数尾。确实逐时在固定大常数处截断，原 $|\xi|$ 超限概率为 $O(e^{-cR^2})$，其他固定阶因子由场径向矩和有限 Fourier Bernstein 支付。去停同理。因此
$$
 E\int k R^2 |u|^2 \pi|R^{-2}N|^2dt\le C p^2+\epsilon_R.           \tag{22}
$$
类似地，$E\int kR^2 \pi[(Q-\bar Q)^2 |\xi|^2]dt\le C J^2+\epsilon_R$，仅用 $|Q|\le1$ 和 $E|Q|^2\le J^2$。由条件及时间 Cauchy、$\pi|N-\pi N|^2\le\pi|N|^2$ 即得 (20)。特别地，对 $K$ 向量方程亦有
$$
 E\int k|u|\, |\operatorname{Cov}_\pi(Q,N)|dt\le CpJ+\epsilon_R.
$$

## 2. 不剥离投影项的真实中心乘积方程

对 $R_m=\xi^TM\xi$，原低历史增益 $a_M$ 和混合增益 $H_K,H_c$ 按 separated.md 定义，$dQ=\sqrt2\,q_F\cdot dB$。由 fn_field_actual_filter_retained_quartic 第 6 节的真实恒等式，
$$
\begin{aligned}
 dC_c={}&\left[2\operatorname{Cov}_\pi(Q,\xi^TM(b_H-\pi b_H))
       +4\pi(\xi^TM q_{F,H})-\tfrac12 a_M\cdot G_Q
       -\sum_j G_j^TM H_{K,j}\right]dt
       +H_c\cdot dI/\sqrt2 .
\end{aligned}
$$
可直接从原 $h=H^TMH$ 的条件乘积公式减去 $2m^T M K$ 得到，最后的负项来自这两个随机量的共变。先乘 $u$ 再取漂移，另加 $G_U\cdot H_c/2$。由 separated.md 的 (16)，三项创新已经分别可付。直接高臂亦有
$$
 E\int k|u|\,|\pi(\xi^TM q_{F,H})|dt
 \le(E\int k^2u^2\pi |\xi|^2dt)^{1/2}(E\int |q_F|^2dt)^{1/2}
 \le CpJ/R+\epsilon_R .
$$
其中 $2E\int|q_F|^2\le J^2$。固定任意时刻 $E|u C_c|\le CpJ+\epsilon_R$，由条件 Cauchy 和 $E u^2\pi|\xi|^4\le Cp^2+\epsilon_R$ 得到。以 $k$ 对 $d(u C_c)$ 分部积分，端点与 $\int k'\le1$ 均可付。有限盒下相关鞅可先截停再用上述矩估计去停。最后
$b_H-\pi b_H=A\xi+N-\pi N$，由 (20) 得 (21)。

## 3. 剩余的线性各向异性项究竟包括什么

在固定宽度壳，$A=-(9R^2+r_R)\mathbf1 + E_K + A_{\rm nl}$，$\|E_K\|_{\rm op}\le C_w R$。由径向和标记的已有矩，标量部分的 (21) 左端即使把绝对值放在积分里面也至多 $CpJ+\epsilon_R$，$E_K$ 部分至多 $CpJ/R+\epsilon_R$，故
$$
 A_{\rm nl}\xi=P_H\left[-(u_R/2)(L+m)^2\xi
                  +18g_R R^2 D(L+m)\cdot D\xi\right]
$$
仍满足 (21)。此式正是实际投影下三次势与主动二次力在中心处的一次变分联合项。无需将 $P_H$ 换成局部乘法，也没有对原物理 UV 壳做可移动界面平均。不同于分别给两种力的绝对值估计，这里保留两项以及不同时刻间的抵消。

**仍需控制。** 该界借助已知的中心条件协方差端点，适于其他恒等式复用同一个积分。不能倒过来当作中心振幅更小或有非零下界的独立证据。对普通 $H^TMH$ 仍需另付 $2m^TMK$ 及其反馈。$m$ 具有真实历史依赖，不是确定性压缩，不能直接塞入 (21)。式 (20)–(21) 也没有证明低历史条件均值在原含噪读数条件下的抵消、实际临界归一或 Gate D。
