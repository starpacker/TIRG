# 低密度区对真实可观测时钟的代价

沿用 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md) 和同目录 STEIN_CLOCK_ZH.md 的原零外场 M1。记 $q=\int X,\ f=q-m,\ m=E q,\ s^2=E f^2,\ V=R^3$，真实边缘密度 p，$B(x)=k(x)p(x)=\int_x^\infty(u-m)p(u)du$。标量基准时钟 $T_m=V E k^2/s^2$ 只由静态边缘定义。以下三个量均取**真实稳态的零模过程**，
$$
 \begin{aligned}
 T_{\rm pred}&=\frac1{s^2}\int_0^\infty
 E\big|E[f(q_t)\mid q_0]\big|^2dt,\\
 T_{\rm abs}&=\frac1{s^2}\int_0^\infty|\operatorname{Cov}(q_0,q_t)|dt,\\
 T_\triangle(H)&=\frac1{s^2}\int_0^H(1-t/H)\operatorname{Cov}(q_0,q_t)dt
 =\frac{H}{2s^2}\operatorname{Var}\left(H^{-1}\int_0^H q_tdt\right).
 \end{aligned}
$$
第一项仅使用零模的二时刻联合律，无须知道初始完整场。$T_\triangle(H)$ 非负且在每个固定盒随 $H\to\infty$ 收敛到 R115 的真实有号积分时钟 $T_q$。以下不要求 $T_\triangle(H)$ 单调或协方差非负。

**定理。** 存在 $C<\infty$，对任意充分大的 R 和全质量窗 $0\le-\tau\le.234$，
$$
 \boxed{\quad
 T_m\le C V T_{\rm pred},\qquad
 T_m\le C V(1+\log V)\sup_{H>0}T_\triangle(H)
 \le C V(1+\log V)T_{\rm abs}.
 \quad} \tag{1}
$$
此定理不需要条件 Poincaré 或有号响应证书。尤其，若标量时钟随体积指数增长，则真实可观测时钟也必须至少以相同的指数速度增长。定理不能把 $\sup_H T_\triangle(H)$ 无条件换成 $T_q$，因为更远时间的负相关仍可抵消。下文还给出可定位到具体边缘低谷的有限窗。全程纯解析，不运行模型或读取确认集。

## 1. 阈值信息的变化速率

固定充分大物理常数 M，只考虑 $x\in I=[-M,M]$。取一个固定非负光滑概率密度 $\varphi$，支撑于 $[-1,1]$，设 $h_x$ 是从 0 增到 1 的平滑台阶，
$$
 h_x'(u)=V\varphi(V(u-x)).
$$
由 STEIN_CLOCK_ZH.md，$l=-V^{-1}\log p$ 在稍大紧区间上一致 Lipschitz，故 $|u-x|\le 2/V$ 时有 $p(u)\asymp_M p(x)$。同样有
$$
 B(u)\asymp_M B(x),\qquad |u-x|\le1/V . \tag{2}
$$
事实上，写 $d=|x-m|$。在距离 x 介于 $1/V$ 和 $2/V$ 且远离 m 方向的区间上，用同侧尾积分得到 $B(x)\ge c_M p(x)(d+1/V)/V$。对 $B'=-(x-m)p$ 积分，得 $B(u)\le C_M B(x)$，交换 x 与 u 即得另一侧。此处不需要 $p(x)$ 在物理紧区内有体积一致正下界。

记 $C_x(t)=E[h_x(q_0)f(q_t)]$。由分部和 (2)，$C_x(0)=\int h_x' B\ge c_M B(x)$。对所有 $t\ge0$，
$$
 |C_x'(t)|=\left|E\left[(P_t f)
   \{D h_x''+(2D S_0-b_0)h_x'\}\right]\right|
 \le C_M p(x). \tag{3}
$$
此处 $P_t$ 为原完整半群，$S_0$ 为全态零模方向得分。大括号是原生成元在真实稳态内积中的伴随作用于标量台阶，未假设可逆或零模 Markov 性。固定盒下用光滑截断和有限时间流矩作分部即可。逐项的界如下。真实径向上界给任意完整起点 X、全部 $t\ge0$ 的 $|P_t f(X)|\le C(1+\|X\|)$，由 $dE\|X_t\|^2/dt\le -c(E\|X_t\|^2)^2+C$ 比较。由 STEIN_CLOCK_ZH.md 式 (4)、(5)，$1+\|X\|$ 和 $2D S_0-b_0$ 的条件二矩在上述紧区间内一致有界。$|D h_x''|+|h_x'|\le C V$ 且支撑宽 $2/V$，结合密度比即得 (3)。

因此存在 $c_M>0$，对每个阈值有
$$
 C_x(t)\ge c_M B(x),\qquad 0\le t\le H_x:=c_M B(x)/p(x)=c_M k(x). \tag{4}
$$
台阶在过去，其与未来零模的实际协方差必须在此时间窗保留确定比例的初始值。

## 2. 同时使用所有阈值，得到预测时钟下界

对任意中心化 $v\in L^2(p)$，设 $B_v(x)=\int_x^\infty v(u)p(u)du$。有一维不等式
$$
 \int_{\mathbb R}\frac{B_v^2}{B}\,dx\le\int v^2p . \tag{5}
$$
直接证明如下。对有紧支撑导数的光滑 F 和独立同分布的 $q,q'$，
$$
 \operatorname{Var} F(q)=\tfrac12 E[F(q)-F(q')]^2
 \le \tfrac12 E\left[|q-q'|\int_{\min(q,q')}^{\max(q,q')} F'(x)^2dx\right]
 =\int B F'^2.
$$
最后等号来自 $E[(q-q')\mathbf1_{\{q>x\ge q'\}}]=B(x)$。于是
$|\int F' B_v|=|E[Fv]|\le\sqrt{E v^2}\sqrt{\int B F'^2}$。任意紧支撑光滑函数均可作为 $F'$，对偶即得 (5)。

现在取 $v_t(x)=E[f(q_t)\mid q_0=x]$，则 $C_x(t)=\int h_x'(u) B_{v_t}(u)du$。由 Jensen、(2) 和 (5)，
$$
 \int_I C_x(t)^2/B(x)\,dx
 \le C_M\int B_{v_t}(u)^2/B(u)\,du\le C_M E v_t(q_0)^2 .
$$
对时间积分，左边每个 x 只取 (4) 的区间，得
$$
 s^2 T_{\rm pred}\ge c_M\int_I B(x)^2/p(x)\,dx. \tag{6}
$$
由 STEIN_CLOCK_ZH.md 的尾界，$E[k^2\mathbf1_{q\notin I}]\le C s^4e^{-cV}$。因 $E k^2\ge s^4$，充分大盒上可吸收此尾。这就证明 (1) 第一式。

## 3. 低谷位置确定有限窗和指数加权尺度

写 $\pi_+=P(q>x),\ \pi_-=P(q\le x),\ r_x=\pi_+\pi_-$。由端点附近的密度比，$\pi_\pm\ge c_M p(x)/V$ 且 $P(|q-x|\le 1/V)\le C_M p(x)/V$。故
$$
 \operatorname{Var}h_x(q)\le\min\{E h_x^2,E(1-h_x)^2\}
 \le C_M\min(\pi_+,\pi_-)\le C_M' r_x .
$$
两侧条件均值的间隔满足
$$
 \frac{B(x)}{r_x}=E[q\mid q>x]-E[q\mid q\le x]
 \ge c\big(|x-m|+V^{-1/2}\big). \tag{7}
$$
确实，x 和 m 都在两个条件均值之间。又由 $\sup p\le C\sqrt V$，右侧条件分布至少一半在距 x 不少于 $\pi_+/(2C\sqrt V)$ 处，左侧条件分布也有相应性质，故两者的平均距离之和至少为 $1/(4C\sqrt V)$。

对 (4) 在 $[0,H_x]$ 上取时间平均，所得协方差再用 Cauchy，得
$$
 \operatorname{Var}\left(H_x^{-1}\int_0^{H_x}q_tdt\right)
 \ge c_M B(x)^2/r_x,\qquad
 T_\triangle(H_x)\ge c_M\frac{B(x)^3}{s^2 r_x p(x)} . \tag{8}
$$
还可改用真实有号协方差的指数加权积分
$$
 T_{\rm Lap}(\lambda)=\frac1{s^2}\int_0^\infty
 e^{-\lambda t}\operatorname{Cov}(q_0,q_t)\,dt,\qquad\lambda>0.
$$
令 $\psi_\lambda=(\lambda-L)^{-1} f$，则 $E\psi_\lambda=0$ 且
$$
 s^2 T_{\rm Lap}(\lambda)=E[f\psi_\lambda]
 =\lambda E\psi_\lambda^2 +D E\|\partial\psi_\lambda\|^2.
$$
由 (3) 全时成立，
$$
 E[h_x\psi_\lambda]=\int_0^\infty e^{-\lambda t}C_x(t)\,dt
 \ge c_M B(x)/\lambda-C_M p(x)/\lambda^2.
$$
取足够大的固定 $K_M$ 和 $\lambda_x=K_M p(x)/B(x)$，右端至少为 $c_M' B(x)/\lambda_x$。结合台阶方差上界，得到
$$
 T_{\rm Lap}(\lambda_x)\ge
 \frac{\lambda_x |E[h_x\psi_{\lambda_x}]|^2}{s^2\operatorname{Var}h_x}
 \ge c_M''\frac{B(x)^3}{s^2 r_x p(x)} . \tag{9}
$$
指数核满足
$e^{-\lambda t}=\int_t^\infty \lambda^2 H e^{-\lambda H}(1-t/H)\,dH$，其中 $\lambda^2 H e^{-\lambda H}dH$ 是概率测度，故 $\sup_\lambda T_{\rm Lap}(\lambda)\le\sup_H T_\triangle(H)$。由 (7)、(9)，
$$
 \int_I\frac{B^2}{s^2 p}\,dx
 \le C_M\sup_{\lambda>0}T_{\rm Lap}(\lambda)
 \int_I\frac{dx}{|x-m|+V^{-1/2}}
 \le C_M'(1+\log V)\sup_{\lambda>0}T_{\rm Lap}(\lambda).
$$
像第 2 节一样吸收尾部即得增强版
$$
 \boxed{\quad
 \frac{T_m}{C V(1+\log V)}
 \le\sup_{\lambda>0}T_{\rm Lap}(\lambda)
 \le\sup_{H>0}T_\triangle(H)\le T_{\rm abs} .
 \quad} \tag{10}
$$
这里所有积分与极限均先在固定盒处理，固定盒所需实半群可积衰减沿用 R115。特别地，若有一列有界物理位置满足 $p(x)\le e^{-a_0 V},\ B(x)\ge V^{-b_0}$，则 $H_x$ 与 $\lambda_x^{-1}$ 均至少为 $c_M e^{a_0 V}V^{-b_0}$，相应真实的两个加权时钟均至少为 $c_M e^{a_0 V}V^{-3b_0}/s^2$。这是指定时间尺度上的观测后果，尚无理由令 $\lambda\downarrow0$ 或 $H\to\infty$ 后保持这些下界。未判定固定负质量的临界性。
