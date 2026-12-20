# 零模质量波动为何昂贵，怎样精确去掉第一项

[试探余项](PROOF.md)的线性比较已精确消去。在它的首个变化量中，即使先对立方群平均，再把梯度的贡献全部去掉，带一条零模腿的指定分量仍有 $5.0490\cdot10^{-5}$ 的比较二范。它比本试探解对真实一形式的一个充分精度大一数量级。下面给出在真实恒等式中移去这一分量的方法。涉及比较二范的数字只诊断分解方式。

## 取出单一分量

记 $D=B-B^0$，引入计算参数 $L_t=L_0+t D\cdot\nabla$，$t=1$ 对应原物理生成元。令 $r_t$ 为[式 (1)](PROOF.md)中全部真实漂移同步替换后的余项。用 $\gamma$ 下的 Wick 序，$z=X_0-.824$，$M_1=z,\ M_2=z^2-1/2.974$。考虑 $\partial_t r_t|_{t=0}$ 中的四条非零腿 $a,c,d,d$ 加 $n=1,2$ 条零腿，微分指标也计作一条腿。

此处只求一次插入的有限系数，可按 $P_t^{\rm phys}-P_t^0=\int_0^t P_{t-s}^{\rm phys}(D\cdot\nabla)P_s^0 ds$ 直接分出。对左侧传播再用一次该式即可写出含两次插入的有限余项，无收敛级数假设。只有单条原腿 $i$ 变为 $X_i M_n$ 的项可进入指定分量。对一次插入，若以其他非零模替代 i 就无法恢复原多重集。Wick 收缩减去两条腿，不能由五或六条腿得到同次数的别项。系数为 $-l_n$，其中 $l_1=.824,l_2=1/2$，来自立方势。主动二次项遇零梯度为零。

写 $\Phi=acd^2$，取基 $e_i=(\Phi/X_i)M_n\,\mathrm dX_i$ 对 $i=a,d,c$，$e_0=\Phi\,\mathrm dM_n$。除法表示删去因子。记 $\nu=2.974n$，$U(s)=(1-e^{-\nu s})/\nu$。对速率 $p_j$、次数 $m_j$ 的 $f_j$，一步变化量为 $-l_n m_j e^{-p_j s}U(s)f_j M_n$，故 $P_s Lf_j$ 的变化由对 $s$ 求导得到。

令 $q=\theta uh,r=(1-\theta)uh,s=\varphi vh$，$E=e^{-q(P-p_i)-rp_i-sp_j}$。把 $g_{ij}$ 的数值系数写为 $v_{ij}$。初始系数向量为 $l_n(-2+x-y,2-x,y,0)$，已含试探解中的 $\iota_DH$。对每项按 $l_n v_{ij} W_{uv} E/3$ 积分累加下列分量，积分在两个单位区间上。

* 在 $a,d$ 分量，取 $f_i$ 中相应的次数乘
  $m_j(e^{-\nu s}-p_jU(s))-p_j[(4-m_i)U(q)+m_i U(r)]$。
* 在零分量，取 $-p_jm_i U(r)$。这是 $M_n$ 本身被外微分命中的项。

[程序](sector.py)按两个一维指数差商直接包围积分，输出系数 $C$。设 $G=(1,2,1,1)$，$Q'=(q_a,q_d/2,q_c,\nu)$，则 $\mathrm d(\Phi M_n)=G\cdot e$。各分量正交，平方权为 $Q'_i$ 乘 $2n!/(2.974^n q_a q_d^2 q_c)$。对立方群平均后除以 24，每个总腿多重集正交，反号取向已含在内。Wick 基上外微分只把一条腿变为微分指标，故任意梯度在本块的投影均在 $G$ 的张成空间中。最小二范选择 $\zeta=\sum Q'_i C_i G_i/\sum Q'_i G_i^2$。外导数平方范数还应恰为最小平方范数的 $P+\nu$ 倍，程序同时核验。

| 零腿数 | 去梯度后的比较二范 | 外导数比较二范 |
|---:|---:|---:|
| 1 | .00005049045 | .00051705281 |
| 2 | .00002617022 | .00027177244 |

## 不产生额外静态泛函的一种移项

令 $\delta_0=\delta_{B^0}$，$h_i=-(C_i-G_i\zeta)/\nu$，其中 $i=a,d,c$。定义
$$
 H_n=\sum_i h_i(\Phi/X_i)M_n'\,\mathrm dX_i\wedge\mathrm dX_0 .
$$
由于 $(2.974z-\partial_z)M_n'=\nu M_n$，且 $\sum q_i h_i=C_0-\zeta$，有
$$
 C\cdot e=\delta_0 H_n+\zeta\,\mathrm d(\Phi M_n),\qquad
 \langle\mathrm dB,H_n\rangle=\beta_n\Phi M_{n-1},\quad
 \beta_n=2gn\sum k_i h_i.
$$
这里 $M_0=1$。两系数约 $-.000726966,-.000480469$。以下利用原截球的动量几何消掉它们。取 $u=-a,v=-2d,t=a$，令
$$
 J_n=d^2 M_{n-1}\,\mathrm dX_u\wedge\mathrm dX_v\wedge\mathrm dX_t .
$$
$u+v=c$，$v+t$ 在球外，$k_u=k_t$。三条腿均不与多项式因子相反。因此
$$
 \langle\mathrm dB,\delta_0J_n\rangle=2g(k_u-k_v)q_a\Phi M_{n-1}=-2.52q_a\Phi M_{n-1}.
$$
高斯漂移是梯度，故 $\delta_0^2=0$。令 $\widehat H_n=H_n+\beta_n\delta_0 J_n/(2.52q_a)$，则 $\delta_0\widehat H_n=\delta_0 H_n$，$\langle\mathrm dB,\widehat H_n\rangle=0$ 逐场成立。

最后在真实有限驱动下，把 $r$ 替换为
$$
 r^{\rm new}=r-\sum_{n=1,2}\{\delta_B\widehat H_n+\zeta_n\,\mathrm d(\Phi M_n)\}.
$$
$\mu(v\cdot r^{\rm new})=\mu(v\cdot r)$ 精确成立。若追踪计算参数，每项前乘 $t$，并使用 $\delta_{B^0+tD}$。在一次变化量上，上述两个块全部消失。**代价是二次插入的 $+\iota_D\widehat H_n$**，它不能在 $t=1$ 忽略。其余动量块与全部高阶传播同样未消失。这个试探解验证了消去机制，没有给全余项二范的上端。
