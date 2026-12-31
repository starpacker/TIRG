# 深负两个原质量点的有号主动响应区间

采用原 M1、$a=.18\sqrt3$、零外场、物理尖球、$R\to\infty$，$q=\int X$，$D=1/V$。取真实 Poisson 解 $\psi=(-L)^{-1}(q-Eq)$，$u=\partial\psi$，$R_F=E\int u$，$R_a=E\int|\nabla X|^2u$，$\chi=V\operatorname{Var}(q)$，$T_q$ 是实际有号积分时钟，$E\|u\|^2=\chi T_q$。不假设响应的符号、可逆性、Stein 核矩或条件谱隙。

**定理。** 令 $|R_F|\to\infty$。若表中第二列的真实时钟比上界成立，则主动响应严格同号且不可在首阶抵消，定量结论见第三列。

| 固定 $\beta=-\tau$ | $\limsup \chi T_q/R_F^2$ 至多 | $\liminf R_a/R_F$ 严格大于 |
|---|---:|---:|
| .234 | 1.30 | .002 |
| .15625 | 1.57 | .0015 |

因此若 $R_a/R_F\to0$，则 $\liminf\chi T_q/R_F^2$ **严格大于**相应的 1.30 或 1.57，取达到下极限的子列即可。若再有 $R_F/\chi\to1$ 且 $\chi\to\infty$，可把时钟比写成 $T_q/\chi$。定理只对表内时钟区间排除抵消，尚未证明原模型满足任一上界。即使没有极限的响应符号，结论也针对同一子列的有号比值。

由 [联合反馈分解](SCHUR_ZH.md) 式 (2)，$R_a/R_F$ 包含原 $J_\psi$、条件零模涨落和全部非零模反馈。本篇以真实场的方向导数同步控制这三个部分的**和**。它将 [时钟间隙](../fixed_bias/CLOCK_GAP_ZH.md) 的 $1.0865$ 和 [直接主动通量](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 的畸变必要条件加强到上述固定质量、有消磁要求的情形。没有将 $R_F$ 与 $\chi$ 无条件等同。

## 1. 从真实向量方程同时支付两项损失

设 $v=u/R_F$，$\theta=E\|v\|^2=\chi T_q/R_F^2$，故 $E\int v=1$。真实静态方程 $-(L+Db^*)v=e_0/R_F$ 在固定盒成立，见 [Poisson 梯度](../fixed_test/RESPONSE_WARD_ZH.md)。取度量 $\mathcal G=I-K/4$，$K=-\Delta$，设
$$
 c_0=3/4,\qquad c_1=1/24-a^2/9>0 .
$$
有
$$
 c_0 D E\|\partial v\|_{\rm HS}^2+c_1 E\int|\nabla X|^2v^2
 \le \beta\theta+1/R_F .                                      \tag{1}
$$
确实，空间乘积 $Xv$ 带宽最多 2，所以
$$
 \langle X^2v,\mathcal G v\rangle
 =\|Xv\|^2-\tfrac14\|\nabla(Xv)\|^2+\tfrac14\|v\nabla X\|^2
 \ge \tfrac14\|v\nabla X\|^2.
$$
实际 $-\langle v,Db\,\mathcal G v\rangle$ 的线性空间项 $9\langle v,K\mathcal G v\rangle\ge9\|\nabla\mathcal G v\|^2$。用它支付 $2a\langle v,\nabla X\cdot\nabla\mathcal G v\rangle$，损失 $a^2\|v\nabla X\|^2/9$。最后生成元项用稳态平方恒等式，右端为 $1/R_F$。可先在有限时间积分的梯度上计算，再取固定盒极限。

## 2. 用同一组真实终端平移处理主动方向

记无权稳态矩
$$
 z=E\int X^2,\qquad Q=E\int X^4,\qquad G=E\int|\nabla X|^2,\qquad m=E q .
$$
下文沿表中时钟比有界的任一子列，取上述各矩收敛的子列，符号也表示相应极限。由已证四阶矩与 [正均值](../fixed_bias/BIAS_ZH.md)，$0\le G,z\le12,\ 0\le Q\le144,\ 0\le m\le4$。

直接使用正均值证明第 2 节的真实末窗变量 $U=D\sum_i d_i Z_i e_i$，其中 $e_i$ 是实正交 Fourier 基，$K e_i=k_i e_i$。在固定盒内，终端分部给
$$
 E[Z_i F(X)]=E[\partial_i F(X)]
$$
对终态光滑函数成立。固定有限末窗下可先截断 v，(1) 与有限盒矩保证极限。取
$F_i(X)=\int (\nabla e_i\cdot\nabla X)v$，按全部保留指标求和，得到
$$
 E\int v\nabla X\cdot\nabla U
 = D\sum_i k_i d_i+D\sum_i d_i E\int(\nabla e_i\cdot\nabla X)\partial_i v .
$$
这里 $E\int v=1$，而且一壳中 $\sum|\nabla e_i|^2$ 为常数。保留第二项，不把真实响应当成与热噪声独立。同壳立方对称性给
$$
 D\sum_i d_i^2 E\int(\nabla e_i\cdot\nabla X)^2
 =\tfrac G3 D\sum_i k_i d_i^2.
$$
再加 $E\int v\nabla X\cdot\nabla(X-U)$ 即得 $R_a/R_F$。两个误差在同一个直和空间用 (1) 作 Cauchy。令末窗趋无穷，再取大盒极限，记
$$
 \int_* h=4\pi\int_0^1 r^2 h(r^2)\,dr,\qquad
 g_0=\int_* k d,\quad C_d=\int_* k d^2 .
$$
正均值证明的式 (3)、(4) 给 $E\|\nabla(X-U)\|^2\le G-H+o(1)$，所以沿任一 $\theta\to\theta_\infty$ 的子列，
$$
 \boxed{\quad
 \limsup |R_a/R_F-g_0|^2\le
 \frac{\beta\theta_\infty}{c_1}\,\mathcal L,\qquad
 \mathcal L=G-H+\frac{c_1 C_d}{3c_0}G.
 \quad}                                                      \tag{2}
$$
式中 $H$ 是壳投影下界。这里从真实稳态起步，末窗矩不含时间平均误差，使用 Itô 等距后再令末窗趋无穷即可。没有要求 U 本身以强范数沿时间收敛。

## 3. 两点有理证书

具体沿用 [check_bias.py](../fixed_bias/check_bias.py) 的 128 个等半径壳，参考质量取实际 $\beta$、$z_*=2.85,\ Q_*=14,\ G_*=.44$。各壳的 $d,\omega$ 是有理数。为便于复核，在本节写
$$
 I(k)=\frac{(9k-\beta+\omega)^2+(9k-\beta+\omega)z/3+Q/36+4a^2kG/3}{4\omega},
 \quad B=\frac{\int_*d^2 I}{(\int_*d)^2},\quad H=\int_* k(2d-d^2 I).
$$
B、H 对 $(G,z,Q,m)$ 仿射。以下四条均为 $R\to\infty$ 后的必要仿射约束。

* **径向平衡。** 记 $d_X=Q-z^2$。由正均值证明的式 (1)–(4)，
  $$
  Q+162G\le24\pi+18\beta z+18a m g_0
              +162\delta(G-H)+\frac{a^2}{8\delta}(Q-6z+9),
  \qquad\delta=.15 .                                         \tag{3}
  $$
  这是对 $9a\sqrt{d_X(G-H)}$ 用 Young 界，再用 $z^2\ge6z-9$。

* **单点 Fisher。** 对认证四次势 $P(t)=p_1t+p_2t^2+p_3t^3+p_4t^4$，同一真实末窗分部给
  $$
  E_*\le B+(p_1+18\beta p_3)m+p_2z+p_4Q+18ap_3G .             \tag{4}
  $$
  两个质量分别取 [时钟证书](../fixed_bias/check_clockgap.py) 的零起始第 6、8 行，把该行第五个系数加到第二个系数。脚本重做相应四次势的整格 Riccati 核验。势可用于任何产生 B 的末窗权，不需要沿用原选势的参考质量。

* **第三条约束。** 在 $.234$，再取正均值脚本零起始第 4 行的 (4)。在 $.15625$，将 $U$ 除以 $J_0=\int_*d$，写 $\widehat U=U/J_0$。对 $p_*=-.5,\ h_*=3,\ e_*=3.5$ 展开 $E\int(X^2-p_*X-h_*\widehat U-e_*)^2\ge0$。用真实分部、$E\int X^3=18\beta m+18a G$ 及 $E\int\widehat U^2\le B$，得到
  $$
  \begin{aligned}
  0\le{}&Q-36p_*(\beta m+a G)-4h_*m-2e_*z+p_*^2 z\\
        &+2p_* h_*+2p_*e_*m+h_*^2B+e_*^2 .
  \end{aligned}                                               \tag{5}
  $$

* **真实 Ward 约束。** 若 $\theta_\infty\le t$，真实常平移式 $E\int X^2v=6\beta+6/R_F$ 和 $E\int(v-1)^2=\theta-1$ 强制
  $$
  Q\ge z^2+(z-6\beta)^2/(t-1).
  $$
  对右端在 $.234$ 取 $z_0=3.1$，在 $.15625$ 取 $z_0=2.9$，以切线作仿射下界。这是使用实际时钟上限的唯一额外矩约束。

把四式依次写成 $A_i x\le b_i$，$x=(G,z,Q,m)$，将 $\mathcal L$ 中 H 向下、$C_d$ 向上外包。乘子顺序如上表述，以下整数统一除以 $10^{12}$。

| $\beta$ | 径向 | Fisher | 第三条 | Ward | $\mathcal L$ 严格上界 |
|---|---:|---:|---:|---:|---:|
| .234 | 6738596589 | 8495935145 | 2889685397 | 1679630857 | .018979 |
| .15625 | 6815903009 | 6945021235 | 643654028 | 2110289616 | .022784 |

从 $\mathcal L$ 扣去四个非负乘子与 $A_i x-b_i$ 的乘积，剩余仿射式取前述粗矩盒上的上端即可。最后用 $g_0$ 的向下有理外包代入 (2) 给出开头两行。脚本 [check_signed.py](check_signed.py) 仅依赖标准库与同一目录树下的 fixed_bias 脚本，核验两组乘子及有向舍入。没有新物理积分，也没有读取确认集。
