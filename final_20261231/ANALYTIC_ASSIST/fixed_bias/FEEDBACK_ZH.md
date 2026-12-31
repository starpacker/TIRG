# 固定负质量下，完整切向演化必须克服的净衰减

原 M1 零外场、$\beta=-\tau\in[0,.234]$。承接 [均方场证书](ENERGY_ZH.md)，不改变尖球、真实动力学和噪声。令 $V=R^3$、$D=1/V$，$Z=\int X^2$，$K=-\Delta$。$\partial$ 是场坐标微分，$\nabla$ 是空间微分。记真实向量生成元为 $\mathcal A=L+(Db)^T$，$u_s=S_s f$；若 $f=\partial q$ 则 $u_s=\partial P_s q$。空间范数均为归一化。

**结论。** 存在权重 $1\le w(X)\le C$，上下界一致于体积和质量。令
$$
 B(X,r)=a KX(r)-(X(r)^2-Z(X))/6,\qquad \int B(X,r)\,dr=0.
$$
对充分大的 R 及任意 T，
$$
 \int_0^T E_\mu w\langle B,|u_s|^2\rangle ds
 \ \ge\int_0^T E_\mu w\left(.132\|u_s\|^2+9\|\nabla u_s\|^2\right)ds
             -\tfrac12 E_\mu w\|f\|^2 . \tag{1}
$$

因此任一涨落易感度发散的方向 $q$，只要 $E_\mu\|\partial q\|^2$ 一致有界，其全时间积分切向能量对这个**空间零均值场**的归一化加权重叠下极限至少为 .132，另加梯度代价。这一要求与体积无关。忽略模式间反馈、用空间平均场代替 $X^2$，或仅保留一个复平面波，都会漏掉这一必须存在的机制。

## 1. 有界修正量消除全局均方的时间涨落

对固定大 M 取 $Y=MZ/(M+Z)$。由 (1) 的均方场定理，先选固定大 H，再选 M，可使
$$
 \bar Y_H(x)=H^{-1}\int_0^H P_s Y(x)ds>6\beta+.798
 \tag{2}
$$
对所有充分大 R、任意初态一致成立。具体地，在 $[1,H]$ 上以 Markov 性使用上一份定理，再用 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 的 $E_xZ_s^2\le C$ 及 $Z-Y\le Z^2/M$。首个单位时段仅用非负性。

对 $0<c\le1/6$ 定义
$$
 \chi_c(x)=\frac cH\int_0^H (H-s)P_s Y(x)\,ds,\qquad
 w_c=e^{2\chi_c}.
$$
故 $L\chi_c=c(\bar Y_H-Y)$，$0\le\chi_c\le cHM/2$，且
$\|\partial\chi_c\|\le C(H,M)$。末式用 $Y$ 的全局 Lipschitz 性和真实切向流至多 $C e^{.234 s}$。常数不随 R 变，但其数值不小。它是证明用的权重，不改变稳态。

## 2. 真实非可逆演化中的方向

取 $G$ 为与 K 交换的常正矩阵，$U_t=S_{T-t} f(X_t)$。在原稳态路径上，
$dU_t=-(Db_t)^T U_tdt+\sqrt{2D}\,\partial U_t\,dW_t$。沿这个方向用 Itô 得

$$
\begin{aligned}
\tfrac12 \tfrac d{dt}E[w_c\|U_t\|_G^2]
= E w_c\big[ &-\Re\langle U_t,Db\,G U_t\rangle
 +(L\chi_c-2D\|\partial\chi_c\|^2)\|U_t\|_G^2\\
 &+D\|\partial U_t+2U_t\otimes\partial\chi_c\|_{G,{\rm HS}}^2\big].
\end{aligned}\tag{3}
$$

范数 $\|u\|_G^2=\langle u,Gu\rangle$。这里 $\partial U_t$ 是对当前场坐标微分。可先对光滑数据局部化，再取极限。有限维、有限时间上由多项式矩、切向共同上界与导数方程可作此操作。以 $t$ 递增积分时，终端为 $f(X_T)$，初端为 $S_T f(X_0)$。这一方向很重要，非可逆过程不能将 L 当成稳态自伴算子。

取 $G=I,c=1/6$。空间分部积分给
$$
 -\Re\langle u,Db\,u\rangle
 =9\|\nabla u\|^2+(Z/6-\beta)\|u\|^2-\langle B,|u|^2\rangle .
$$
$Z\ge Y$，对充分大 R 有 $2D\|\partial\chi_c\|^2\le.001$。由 (2) 得 $.798/6-.001=.132$。丢掉 (3) 中平方及初端非负项得到 (1)。单个复指数方向的**标量对角**只余 $L+\beta-Z/6-9|k|^2$ 和可能的纯虚项（此模型平均梯度为零，虚项也消失）。按 [定理 2](ENERGY_ZH.md) 即有 $.13+9|k|^2$ 的 $L^2$ 衰减。实正弦余弦块仍允许正负频率互相反馈。

## 3. 即使考虑主动项，仍须偏向低平方场区

在 (3) 中换用 $G=I-sK,\ s=.065,\ g=1-s,\ c=(1-4s)/6$。沿用 [共同耗散配方](../response/RESPONSE_ZH.md) 的逐场不等式
$$
 -\Re\langle u,Db\,Gu\rangle
 \ge-\beta \|u\|_G^2+c\|Xu\|^2+
      (9-6a^2/s)\langle u,GKu\rangle .
$$
令 $p=|u|^2/\|u\|^2$（零向量任取均匀密度），$d_Y=Y-\int X^2p$。代入 (3)，并记 $\int_T F=\int_0^T E_\mu w_c F(u_s,X)ds$，则

$$
\begin{aligned}
 \int_T d_Y\|u\|^2 \ \ge\ &
 .29\int_T\|u\|_G^2+
 \int_T(.20+sY)\|\nabla u\|^2
 - E_\mu w_c\|f\|_G^2/(2c). \tag{4}
\end{aligned}
$$

因为 $(c(6\beta+.798)-\beta-.001)/c>.29$ 及 $(9-6a^2/s)g/c>.20$。左边的 Y 可换成更大的 Z，但保留 Y 给出更强的分量结论。
对 $f=\partial q$，若 $\chi_q=V\,{\rm Var}_\mu q\to\infty$ 且 $E_\mu\|f\|^2=O(1)$，由稳态平方恒等式及有限盒遍历性，
$\int_0^\infty E_\mu\|u_s\|^2ds=\chi_q/2$。每盒选有限 T 使积分至少为 $\chi_q/4$ 即可，无需预设无穷时乘积可积。归一化 $\int_T\|u\|^2$ 得概率 $\pi_T$，由 (4) 有
$$
 \liminf E_{\pi_T} d_Y\ge .29g>.27,\quad
 \liminf\pi_T\left\{\int X^2p<Z-.135\right\}
 \ge \frac{.27-.135}{M-.135}>0.
$$
第二式用了 $d_Y\le M$。这排除了全部贡献仅来自体积分数趋零的**能量加权时间与状态事件**。它未限制一个给定状态内灵敏度能否高度局域，也没有保证未加权稳态事件概率。对 (1) 的下极限同样按有限 T 解释，权重须换回 $w_{1/6}$。

这个必要条件同时适用于零模和非零模观测。下一步必须直接约束真实 $S_s f$ 对低平方场区的选择性。单凭平均平方高，不能判 Gate D 通过。
