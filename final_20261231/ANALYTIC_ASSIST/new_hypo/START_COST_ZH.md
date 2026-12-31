# 单位转移起点就能检查的缩短条件

采用[单位费用](UNIT_COST_ZH.md)的全部设定。取实偶光滑内带乘子 $S$，另要求在某个零频邻域恒为 1。令
$$
 \alpha_x=\frac{\int |S\partial P_\tau f(x)|\,dy}{\| \partial P_\tau f(x)\|_G},
 \qquad R_x=1+\log(1+\|x\|^2).
$$
在 $r_\tau(x)>0,\ \tau\ge1$ 上，单位转移的真实有号费用满足
$$
 \boxed{\quad
 C_{\tau,1}(x)\ge \tfrac12(a_x+b_x)
       \ge c_S\min\{\alpha_x^{12},\ \alpha_x^2/R_x\}.
 \quad}                                                            \tag{1}
$$
右边只需在**起点**检查方向的内带空间一范数和场半径。无需预知末端状态及中间方向。更直接地，写 $d=a_x+b_x$，有
$$
 \frac{\int|SU_0|dy}{\sqrt{L_x}}
    \le C_S(d^{1/12}+\sqrt{R_x d}).                                 \tag{2}
$$
其中 $U_0=\partial P_\tau f(x)$，$L_x=E_x\|\partial P_{\tau-1}f(X_1)\|_G^2$。常数对本模型全窗、充分大的盒以及所有 $\tau\ge1$ 一致。

## 证明

原场满足 $\mathcal L\rho\le C-c\rho^2$，$\rho=\|X\|^2$。由凹函数链式法则
$$
 \mathcal L\log(1+\rho)\le C-c'\rho,\qquad
 \int_0^1 E_x(1+\rho_s)ds\le C R_x.                                 \tag{3}
$$
后一步用非负函数的停时积分与 Fatou。

固定实函数 $\phi=S(\operatorname{sign}(SU_0))$。它在原球内，且 $\|\phi\|_\infty+\|\nabla\phi\|\le C_S$，$\langle U_0,\phi\rangle=\int |SU_0|dy$。由[两阶耗散的式 (2)](ACTIVE_TENSOR_ZH.md)，
$$
 |\langle U_s,(Db(X_s)-\beta I)\phi\rangle|
   \le C_S(1+\|X_s\|)\sqrt{B(U_s)} .
$$
确实三次项用 $\|X_sU_s\|\,\|X_s\phi\|$，主动项用 $\|U_s\nabla X_s\|\,\|\nabla\phi\|$，Laplacian 用两侧的一阶梯度。沿原路径对 $e^{\beta s}\langle U_s,\phi\rangle$ 积分，其鞅部分均值为零。由 Cauchy、(3) 与[单位转移精确式 (2)](UNIT_COST_ZH.md)得对任意 $0\le s\le1$，
$$
 \int |SU_0|dy
   \le e^{\beta s}E_x\int|SU_s|dy+C_S\sqrt{L_x d R_x}.
$$
在 $1/3\le s\le2/3$ 上平均，第一项由 Cauchy 和[单位费用式 (1)](UNIT_COST_ZH.md)至多为 $C_S\sqrt{L_x}\,d^{1/12}$。这就证明了 (2)。

若 $d<1/2$，由 $r_\tau^2(x)/L_x=e^{2\beta}(1-d)$，(2) 给 $\alpha_x\le C_S(d^{1/12}+\sqrt{R_xd})$，即得 (1)。若 $d\ge1/2$，$\alpha_x$ 本身一致有界，取更小的常数即可。第一条费用下界由[离散定义](RESET_ZH.md)和 $-\log(1-d)\ge d$ 得出。

因此在离散重置的每个单位段，可以对起点的整个可达梯度超水平集取 (1) 右边的上确界。特别地，全场幅度有界且该方向读出离零时，损耗不可能趋零。这里只控制缩短相对于 $e^\beta$ 的差距。要超过真实固定的负质量预算，还需要额外信息。
