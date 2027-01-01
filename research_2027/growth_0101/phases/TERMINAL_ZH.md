# 从任意初态到单时刻的稀有相排除

原三维 M1、零外场、$a=.18\sqrt3$、半径 1 尖球、归一化空间 Haar 平均，$D=V^{-1}=R^{-3}$，$K=-\Delta$。保留原漂移与噪声
$$
dX=(-9KX+\beta X-PX^3/18+aP|\nabla X|^2)dt+\sqrt{2D}\,dW .
$$
写 $q(X)=\int X$，$Z(X)=\int X^2$，$A(X)=Z(X)-q(X)^2$。

**结论。** 对下表每行存在 $R_*,t_*,c>0$，使 $R\ge R_*,t\ge t_*$ 时从任意完整初态出发，
$$
\Pr_x\{q(X_t)\le q_{\min}\}\le e^{-cV}.
$$

| $\beta=-\tau$ | $q_{\min}$ | $c_0$ 的保守下界 | $\alpha$ | $T$ 的保守下界 |
|---|---:|---:|---:|---:|
| .15625 | .05 | −.379446 | 153/670 | .954308 |
| .234 | −.40 | −.808976 | 203/982 | .997100 |

按真实不变律混合初态即得同样的稳态单帧结论。第一点的负均值相质量指数小，第二点排除了均值低于 −.40 的相。对任意固定 $p\ge1$，稳态 $E[|q|^p{\bf1}_{q\le q_{\min}}]\le C_p e^{-c_pV}$，由二次能量的指数尾与 Cauchy 得到。因而这部分对零模归一化方差、对其任一快照条件均值的归一化方差均可删去，误差至多 $C e^{-c'V}$。后者对原信号和截断信号使用同一条件信息，应用条件期望的二范数收缩和方差差公式即可。

还有联合约束。对任意固定 $\epsilon>0$，下式的失败概率至多 $e^{-c_\epsilon V}$，仍对每个上述单时刻成立（按需增大两个阈值），右端可直接用表中保守值。
$$
 q(X_t)\ \ge\ c_0+\alpha\left[Z(X_t)+\frac{T^2}{A(X_t)}\right]-\epsilon .        \tag{1}
$$
把 $A$ 改成删去任意固定个额外 Fourier 坐标后的剩余能量也成立。这里总保留 $Z$ 项。

已有[任意初态长窗平均证明](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/fixed_bias/BIAS_ZH.md)本身不控制终时。以下保留指数时间权的末端项，与真实终端平移的同一批得分配方。

## 1. 时间权和端点

若不存在一致的充分大盒、充分长时刻阈值，可取 $R,t\to\infty$ 且初态任意变化。把终时平移至 0。在终时之前 $s\le0$ 取权 $\lambda e^{\lambda s}ds$，$\lambda>0$ 固定，只保留从原初态出发已满一个时间单位的区间。沿用上引长窗证明中的统一正时间四矩和流导数界。以下尖括号为上述积分、空间平均、真实噪声期望之积的子列极限，权的总量趋于 1。令
$$
 m=\langle X\rangle,\ z=\langle X^2\rangle,\ Q=\langle X^4\rangle,\
 G=\langle|\nabla X|^2\rangle,\ C_3=\langle X^3\rangle,\ n=4\pi/3 .
$$
用 $q_0,Z_0,A_0$ 表示终时三个量的期望极限。相应子列由一致矩界取得。在固定初态下 $q,\sqrt Z,\sqrt A$ 的终时方差均为 $O_t(1/V)$，但下文只在最后返回到**固定**烧入时间时使用浓缩。

用 $q$ 和 $Z$ 的 Itô 公式，首端因指数权趋零，终端保留，得到
$$
 C_3=18aG+18(\beta+\lambda)m-18\lambda q_0,\qquad
 Q+9\lambda Z_0+162G
 =18n+(18\beta+9\lambda)z+9a\langle X^2 KX\rangle .               \tag{2}
$$

## 2. 终端平移的费用有一项精确扣除

实 Fourier 基取 $K e_i=k_i e_i$，每个径向壳取常数 $d>0,\Omega>0$，令 $\omega=\Omega+\lambda/2$。在某个终点 $s\le0$ 前时刻 $r\le s$ 用 $\theta=e^{-\omega(s-r)}$ 沿 $e_i$ 平移。在实际有限窗起点 $s_*$（原初态后 1），乘上 $\min(1,r-s_*)$，只取 $s\ge s_*+1$。得分为
$$
 \xi_i(s)=\sqrt{V/2}\int_{s_*}^s [\theta'e_i-\theta Db(X_r)e_i]\cdot dW_r .
$$
在这里 $\theta$ 表示已乘截断的形状。上引证明第 2 节的分部给 $E[\xi_i(s)F(X_s)]=E[\partial_i F(X_s)]$。首单位截断对得分平方归一化积分与终点 0 的费用都产生 $o(1)$，因为初段有统一四矩、壳数固定、$2\omega>\lambda>0$。取
$$
 U=V^{-1}\sum_i d_i\xi_i e_i,\quad J=\int_*d,\quad g=\int_*kd,
 \quad \int_*f=4\pi\int_0^1 u^2 f(u^2)du .
$$
于是 $\langle U f(X)\rangle=J\langle f'(X)\rangle$，$\langle U KX\rangle=g$，$\langle X^2 KU\rangle=2mg$。

按简并度对每个精确半径求和。将每个得分的 Itô 等距中 $\|P(\cdot)\|^2$ 用未投影平方上包。除 $e^{-2\omega(s-r)}$ 外的核等于
$$
 F_k(r)=\tfrac12\big[(\omega+9k-\beta)^2+
 (\omega+9k-\beta)E Z(X_r)/3+
 E\int X_r^4/36+4a^2 k E\|\nabla X_r\|^2/3\big].
$$
该核非负，平方已按 $V$ 归一化。交换 $r\le s\le0$ 积分，用
$$
 \int_r^0 \lambda e^{\lambda s}e^{-2\omega(s-r)}ds
 =\frac{\lambda}{2\Omega}\big(e^{\lambda r}-e^{2\omega r}\big).
$$
故时间加权费用的上包为
$$
 I_{\rm int}(k)=I(k)-\frac{\lambda}{2\Omega}I_0(k),\qquad
 I(k)=\frac{(\Omega+y)^2}{4\Omega}
 +\frac{\Omega+y}{12\Omega}z+\frac{Q}{144\Omega}+\frac{a^2k}{3\Omega}G,\quad
 y=9k-\beta+\lambda/2.                                                 \tag{3}
$$
这里 $I_0(k)$ 是 $\int_{s_*}^0 e^{2\omega r}F_k(r)\,dr$ 的极限，也是末时得分平方的上包。**两处都用同一未投影核**，没有用一个上界替换负号后的真实费用。由于每壳只有有限个多项式系数且有一致矩界，可取子列使这些系数同时收敛，格点和收敛为径向积分。丢弃固定个坐标也不改变此极限，单个坐标的归一化费用由带内规范基的一致上确界和四矩控制。

## 3. 单点测试和联合端点

记 $B=\int_*d^2 I/J^2$、$H=2g-\int_*kd^2I$，两者系数按 $(1,z,Q,G)$ 从 0 编号。换 $I$ 为 $I_{\rm int}$ 定义 $B_{\rm int},H_{\rm int}$。由第 2 节
$$
 G\ge H_{\rm int},\quad \langle|\nabla(X-U)|^2\rangle\le G-H_{\rm int},
 \quad \langle U^2\rangle/J^2\le B_{\rm int}.
$$
用 $\langle X^2KX\rangle\le 2mg+\sqrt{(Q-z^2)(G-H_{\rm int})}$，再令 $C=a^2/8$，由 (2) 得
$$
 (1-C)Q+9\lambda Z_0+162H_{\rm int}+Cz^2
 \le18n+(18\beta+9\lambda)z+18a m g.                                  \tag{4}
$$
若 $2f'-f^2+\sum_{j=1}^4 p_j x^j\ge E_*$，得分平方配方给
$$
 E_*\le B_{\rm int}+p_1m+p_2z+p_3 C_3+p_4 Q .
$$
取 $\gamma,b,z_*>0$，$r=(B_3-18ab-162\gamma)/(1-H_3)$，脚本核实 $r+162\gamma<0$。加上 $\gamma$ 乘 (4) 的非负剩余，代入 $C_3$，再加 $( -r-162\gamma)(G-H_{\rm int})$。用 $z^2\ge2z_* z-z_*^2$，取
$$
 \begin{split}
 p_1&=18(\beta+\lambda)b-18a\gamma g,&
 p_2&=-B_1-(18\beta+9\lambda)\gamma-rH_1+2C\gamma z_*,\\
 p_3&=-b,& p_4&=-B_2+(1-C)\gamma-rH_2 .
 \end{split}
$$
所有内部状态矩的系数抵消。写
$$
 E_0=B_0+18n\gamma+rH_0+C\gamma z_*^2,\quad
 w(k)=J^{-2}-rk,\quad
 c_0=(E_*-E_0)/(18\lambda b),\quad\alpha=\gamma/(2b).
$$
则
$$
 q_0\ge c_0+\alpha\left[Z_0+
      \int_*\frac{w(k)d^2}{18\gamma\Omega}I_0(k)\right].               \tag{5}
$$
末时对所有保留在 $A$ 中的坐标用 $E[X_i(0)\xi_i(0)]=1$ 与 Cauchy，得
$$
 T^2:=\left(\int_* d\sqrt{w/(18\gamma\Omega)}\right)^2
 \le A_0\int_*\frac{wd^2}{18\gamma\Omega}I_0 .
$$
尤其 $A_0>0$。因 $Z_0\ge A_0$，(5) 给 $q_0\ge c_0+\alpha(Z_0+T^2/A_0)\ge c_0+2\alpha T$。表中保守值仍使最后一项严格超过 $q_{\min}$。

## 4. 核验和概率

运行 [check_terminal.py](check_terminal.py)。两行输入 $(\lambda,\gamma,b,z_*,Q_*,E_*)$ 依次为
$$
 (.131,.306,.670,3.09,12,-1.352),\qquad
 (.103,.203,.491,3.2,18.1,-1.443).
$$
384 个等宽半径壳，在壳中点取 $\Omega=\sqrt{y^2+yz_*/3+Q_*/36}$、$d=2/(y+\Omega+z_*/6)$，逐个向下截至八位。$Q_*$ 只用于选权。式 (3) 各系数的壳积分是多项式积分，$T$ 用每壳左端点的 $w$ 下包。脚本用有理区间向外舍入，$\pi$ 用 Machin 公式与交错级数夹住。

Riccati 证书在 $[-8,8]$ 取步长 $1/4096$，以整数核对每格线性 $f$ 的两端点，已扣除系数舍入误差和四次势的二阶插值误差。$-f^2$ 在每格凹。区间外 $f=0$，四次势非负。首端从零开始，末端非正，跳至零只增加非负分布导数。可先用平滑卷积，平方凸性保留同向测试，四阶矩允许再去平滑。

上述任意序列的极限给出了期望的一致严格余量。尤其 (1) 在期望形式下对固定 $\epsilon/2$ 也成立，且 $E A$ 一致离零。选充分大而**固定**的烧入时长 $t_*$，共同度量流界给终态关于 Brownian 的 Cameron–Martin Lipschitz 常数至多 $C_{t_*}/\sqrt V$。$q,\sqrt Z,\sqrt A$ 全为 1-Lipschitz，故各自偏离均值固定宽度的概率至多 $2e^{-cV}$，各自方差 $O(1/V)$。结合统一二矩和 $E A$ 下界，先得 (1)，再由 $q_0$ 的严格余量得主结论。任意更晚时刻只在最后 $t_*$ 长度上条件化，常数无需依赖总时长。

**范围。** 这些界控制单帧的稀有均值区间。它们允许剩余区间内存在具有发散归一化方差的中心涨落，尚未决定 $P_B,\Delta_B$ 的总体积阶。
