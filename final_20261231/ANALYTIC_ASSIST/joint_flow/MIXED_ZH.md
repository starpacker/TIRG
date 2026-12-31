# 全向量主动响应的混合梯度检验

原三维 M1、实际稳态、零外场、固定 $a=.18\sqrt3$，$\beta=-\tau$，$D=R^{-3}$，$K=-\Delta$，P 为半径 1 的尖球正交投影。空间内积取归一 Haar 积分。写 $q=\int X$，$\chi=R^3{\rm Var}(q)$，
$$
 u=\partial(-L)^{-1}(q-Eq),\quad R_F=E\int u,\quad
 R_a=E\int u|\nabla X|^2,\quad \chi T_q=E\|u\|^2 .
$$
$L$ 是原生成元，$\partial$ 是全场坐标导数，$\nabla$ 是空间梯度。先在固定盒取静态极限，存在性和积分时钟见[真实静态响应](../fixed_test/RESPONSE_WARD_ZH.md)和[时钟间隙](../fixed_bias/CLOCK_GAP_ZH.md)。下文只需两个固定质量，未做任何新物理积分或确认集访问。

**结论。** 每行在对应质量和所有充分大盒成立。常数 $\omega>0$ 和 $h$ 在式 (8) 给出，$B_*$ 在表内。
$$
 \boxed{\quad
 R_aR_F\ \ge\ (.005+\omega B_*)R_F^2-\omega\,\chi T_q+hR_F .
 \quad}                                                       \tag{1}
$$

| $\beta$ | $B_*$ | $\omega$ 上界 | $h$ 下界 | 完全相消时 $\liminf\chi T_q/R_F^2$ 下界 |
|---|---:|---:|---:|---:|
| .234 | 3 | .084582 | −.211087 | 3.06 |
| .15625 | 5.5 | .041235 | −.158307 | 5.65 |

末列的假设是 $|R_F|\to\infty,\ R_a/R_F\to0$。该列用脚本内更精确的截距。若 $|R_F|\to\infty$ 且 $\limsup\chi T_q/R_F^2\le B_*$，则 $\liminf R_a/R_F\ge .005$。若另有 $R_F/\chi\to1$，比值 $\chi T_q/R_F^2$ 可在此极限陈述中换成 $T_q/\chi$。

本证明把同一个残余场的值与梯度同时用于主动项。关键在于保留梯度能量中的交叉项，使它和径向平衡中未知的三次矩精确相消。全向量的反号和条件电流都未先行排除。大盒阈值尚未量化。

## 1. 保留低频乘积和梯度配方

$R_F=0$ 时 (1) 直接成立。其余令 $v=u/R_F,\ w=v-1,\ \mathcal B=E\|v\|^2$，故 $E\|w\|^2=\mathcal B-1$。采用参数
$$
 s=\tfrac14,\quad M=I-sK,\quad C=(1-s)/6,\quad b=6a/s,\quad
 p=(1-s)[9-6a^2(1-s)/s+s\beta].
$$
有 $E\int X^2v=6\beta+6/R_F$。令 $Y=v\nabla X-b\nabla Mv$。对任意常数 $f$ 有
$$
\begin{split}
 &(1-s)D E\|\partial v\|_{\rm HS}^2+C E\|P[X(v-f)]\|^2
       +\tfrac{s}{6}E\|Y\|^2+pE\|\nabla w\|^2\\
 &\qquad \le \beta\mathcal B+C(f^2 z-12\beta f)+(1-12Cf)/R_F ,
 \qquad z=E\int X^2 .                                         \tag{2}
\end{split}
$$
确实，令 $F(X)=-9KX+\beta X-PX^3/18+aP|\nabla X|^2$，将 $-(L+DF^T)v=1/R_F$ 与 $Mv$ 配对。使用
$\langle Kv,X^2v\rangle=\|\nabla(Xv)\|^2-\|v\nabla X\|^2$。乘积项是
$\langle Xv,(I-sK)Xv\rangle/6$，带宽至多 2，故非负且至少为 $C\|P(Xv)\|^2$。主动项和另一个平方配为 $s\|Y\|^2/6$，剩下的空间梯度系数在 $k\in[0,1]$ 上为
$9(1-sk)-6a^2(1-sk)^2/s+s\beta$，由凹性及端点代入至少为 p。最后平移 $P(Xv)$ 即得 (2)。上述计算可先做有限时积分，再按固定盒的响应证明送走端点，平方项用下半连续性即可。

## 2. 同一末端得分的两条分部路径

取实 Fourier 基 $Ke_i=k_i e_i$，$S_i=\partial_i\log\rho$ 为实际稳态密度得分。用[终端平移](../fixed_bias/BIAS_ZH.md)的 128 个等半径壳，权 $d_i,\omega_i$ 由[壳脚本](../joint_ward/check_residual.py)的 weights 取 ref 等于本行质量，$U=-D\sum_i d_i S_i e_i,\ Z=X-U$。得分等价于终端平移鞅在终态下的条件平均，故 $E[U_i F]=D d_i E[\partial_i F]$，且平方上界保持。记
$$
\begin{aligned}
 &g=D\sum_i k_i d_i,\quad J_j=D\sum_i k_i^{j/2}d_i^2,\quad
 m=E q,\quad Q=E\int X^4,\quad d=Q-z^2,\quad G=E\|\nabla X\|^2,\\
 &B_X=P(X^2-z),\qquad l=E\langle B_X,KZ\rangle .
\end{aligned}
$$
$J_2,J_4$ 仅用于得分微分项。设 $0<\lambda<1,\ \eta=1-\lambda,\ 0<\theta<1/2$。分别对 $v\nabla X\cdot\nabla U$ 和 $Xv KU$ 作场坐标分部。第二条路径使用 $|\nabla X|^2=XKX-K(X^2)/2$。由两式的凸组合得到
$$
\begin{split}
 \frac{R_a}{R_F}
 &=g+\eta f(G-g)+\frac{\eta\theta}{2}(z-6\beta-6/R_F)+\mathcal T\\
 &\quad +\eta E\langle P[X(v-f)],KZ\rangle+\lambda E\langle Y,\nabla Z\rangle
     + E\langle w,\mathcal D\rangle,\\
 \mathcal T&=D E\sum_i d_i\langle\partial_i v,\eta k_i X e_i
                     +\lambda\nabla X\cdot\nabla e_i\rangle,\\
 \mathcal D&=-\tfrac{\eta}{2}(K-\theta)B_X+\lambda b K MZ .       \tag{3}
\end{split}
$$
这里 $E\langle X,KU\rangle=g$，$E\langle B_X,KU\rangle=2mg$。每壳 $\sum e_i\nabla e_i=0$，梯度张量和为该壳 $\sum k_i$ 乘单位阵的三分之一。故 $\mathcal T$ 相对于 (2) 首项的对偶代价至多 $(\eta^2 J_4 z+\lambda^2 J_2G/3)/(1-s)$。

## 3. 梯度与跨模扰动的联合平方

记 $\alpha=\theta^2/(1-2\theta),\ m_0=(1-2\theta)(1-s)/(1-\theta)$，
$$
 \gamma(k)=\frac{1-2\theta}{(1-\theta)^2}
 \left[(1-k)(1-s\theta)^2+k(1-s)^2\right].
$$
对每个保留频率 $k$ 和实数 $x,y$ 有
$$
 \frac{|-\eta(k-\theta)x/2+\lambda b k(1-sk)y|^2}{k+\alpha}
 \le\frac{\eta^2(1-2\theta)}4x^2
     -\eta\lambda b m_0 kxy+\lambda^2 b^2 k\gamma(k)y^2.         \tag{4}
$$
核对时取 $F(k)=(k-\theta)(1-sk)/(k+\alpha)$。右侧减左侧的 $x^2$ 系数为 $\eta^2 k(1-k)/[4(k+\alpha)]$，且
$$
 \gamma(k)=\frac{k(1-sk)^2}{k+\alpha}
           +\frac{k+\alpha}{1-k}[F(k)-m_0]^2,\quad k<1 .
$$
故差为非负完全平方，端点由连续性得出。复数按实虚部分开。

把 (4) 用于 $x=(B_X)_i,y=Z_i$。为在 (2) 使用 $p(K+\alpha)$，右侧同步增加 $p\alpha(\mathcal B-1)$。给定 $\ell>0$，对 (3) 后四项用 $2ab\le\ell a^2+b^2/\ell$，其两侧分别由 (2) 和对偶代价支付。设 $e\ge E\|\nabla Z\|^2$，定义
$$
\begin{aligned}
 D_0&=\eta^2(1-2\theta)/(4p),\qquad W=\eta\lambda b m_0/(9ap),\\
 E_0&=6\lambda^2/s+\max_{k=0,1}
       \{\eta^2 k/C+\lambda^2 b^2\gamma(k)/p\},\\
 Z_0&=\eta^2J_4/(1-s),\qquad
 G_0=\lambda^2 J_2/[3(1-s)]-2\ell\eta f .
\end{aligned}
$$
$E_0$ 只需两端，因为 $\gamma$ 仿射。令
$$
 \begin{aligned}
 \mathcal P={}&D_0d+E_0e-9a Wl+Z_0z+G_0G
       -2\ell(1-\eta f)g-\ell\eta\theta(z-6\beta)\\
 &+\ell^2[\beta B_*+C(f^2 z-12\beta f)+p\alpha(B_*-1)].
 \end{aligned}                                                \tag{5}
$$
于是 $R_a/R_F\ge-\mathcal P/(2\ell)-\omega(\mathcal B-B_*)+h/R_F$。$\omega,h$ 在式 (8)。至此仍为有限盒公式，且没有在未知符号的 $l$ 上取绝对值。

## 4. 径向平衡精确消去交叉项

现在只需核对 (5) 的静态系数。沿任意大盒子列再取子列使有界矩收敛，记 $n=4\pi/3$。按[单点证书](../fixed_bias/BIAS_ZH.md)式 (1)–(4)，在此极限有
$$
 Q+162G=18n+18\beta z+18amg+9a l,\qquad E\int X^3=18aG+18\beta m .
$$
在 (5) 加上 $W[18n+18\beta z+18amg+9al-Q-162G]$，$l$ 的系数恰为零。取 $B=B_0+B_1z+B_2Q+B_3G$ 和 $H=H_0+H_1z+H_2Q+H_3G$ 为壳脚本 bounds 的仿射外包，可用 $e=G-H\ge0$。这里 $B$ 与 $\mathcal B$ 不同。沿固定盒先以实际 $E\|\nabla Z\|^2$ 入式 (5)，极限上包再改用 e，故无需任何得分的逐模式收敛假设。

对脚本给出的 $p_i,E_*$ 取实际单点 Fisher 检验，即
$$
 0\le B-E_*+(p_1+18\beta p_3)m+p_2 z+p_4 Q+18a p_3G .          \tag{6}
$$
这是因为单点分部公式 $\langle U F(X)\rangle=J\langle F'(X)\rangle,\ J=D\sum d_i$ 给单点 Fisher 上界 $B$。若 $2F'+\sum_{i=1}^4 p_i x^i-F^2\ge E_*$，则平方配方即给 (6)。脚本调用已有的 [Riccati 有理核验](../fixed_bias/check_energy.py) 验证该逐点式，未采用近似特征值。

把 (6) 的右侧乘 $\xi>0$ 加入上包。设
$$
 U_0=\frac{G_0+\xi(B_3+18ap_3)-162W}{1-H_3},\quad
 M_0=\max(0,18aWg+\xi(p_1+18\beta p_3)).
$$
按单点证书 $0<m\le\sqrt z\le 3/4+z/3$。代入 $G=(H_0+H_1z+H_2 Q+e)/(1-H_3)$，有
$$
\begin{aligned}
 \mathcal P&\le A_0+A_1z+A_2z^2+(E_0+U_0)e+(D_0+A_2)d,\\
 A_0&=U_0 H_0+\xi(B_0-E_*)+18nW+3M_0/4\\
    &\quad+\ell^2[\beta B_*-12C\beta f+p\alpha(B_*-1)]
           +6\ell\eta\theta\beta-2\ell(1-\eta f)g,\\
 A_1&=U_0H_1+\xi(B_1+p_2)+18\beta W+M_0/3+Z_0
          +\ell^2 Cf^2-\ell\eta\theta,\\
 A_2&=U_0 H_2+\xi(B_2+p_4)-W .
\end{aligned}                                                  \tag{7}
$$
取 $a$ 的有理下端用于 $p_3<0$ 那一项，先对非负 G 外包再消元。g 的上下端分别用于 $-2\ell(1-\eta f)g$ 和 $M_0$。完整参数及逐项复算见 [check_mixed.py](check_mixed.py)。两行均有 $E_0+U_0<0,\ D_0+A_2<0$。故
$$
 c_*=-\frac{A_0-A_1^2/(4A_2)}{2\ell},\quad
 \omega=\ell(\beta+p\alpha)/2,\quad
 h=6\ell Cf-3\eta\theta-\ell/2 .                              \tag{8}
$$
所得 $-\mathcal P/(2\ell)$ 的极限下界 $c_*$ 在 .234 超过 .005134，在 .15625 超过 .006502，均有严格余量可返回所有充分大盒得到 (1)。式 (5) 中关于 $\mathcal B$ 和 $1/R_F$ 的系数从一开始就与格点误差分开，故不需要这两个量有统一先验界。若外场响应不发散或实际时钟远大于表中门槛，当前结论仍允许抵消。
