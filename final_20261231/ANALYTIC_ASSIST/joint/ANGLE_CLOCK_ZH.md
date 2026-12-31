# 真实零模电流与静态偏离的最优联合角度界

原 M1，零外场、物理尖球、真实稳态。沿用[电流时钟](../joint_flux/DYNAMIC_CURRENT_ZH.md)和[静态检验](../joint_flux/CONE_ZH.md)的实际梯度空间。令 $f=q-Eq,\ \chi=VE f^2$。只需两个标量
$$
 J=V\langle j_0,(-L)^{-1}j_0\rangle,\qquad
 S=\frac{V}{\chi^2}\langle f,(-L_s)^{-1}f\rangle,\qquad L_s=(L+L^\dagger)/2.
$$
前者是原不可逆过程的零模电流有号自相关积分，后者只由原稳态决定。S 可由 $S=\sup_G(V E[fG]/\chi)^2/E\|\partial G\|^2$ 计算。两个量不含所求主动响应。记
$$
 r=R_F/\chi=1-EJ_\psi/{\rm Var}(q),\qquad
 p=R_F/\sqrt{\chi T_q}.
$$
尤其 J 与条件记忆 $J_\psi$ 是不同的量。

**定理。** 在每个固定盒 $0\le J<1,\ S\ge1$，且
$$
 \boxed{\quad |r-(1-J)|\le\sqrt{J(1-J)(S-1)} .\quad}             \tag{1}
$$
当 $J S<1$ 时有更强的联合结论
$$
 \boxed{\quad p\ge
 \frac{\sqrt{1-J}-\sqrt{J(S-1)}}{\sqrt S}>0 .\quad}             \tag{2}
$$
两个下界可以在同一二维反对称算子上同时取等，故仅凭两个标量和反对称结构不能普遍改进。没有假定外场响应恢复平衡值。

结合[两次平移有号证明](../joint_flow/CENTERED_ZH.md)，沿任意 $\chi\to\infty$ 且 $\limsup R_a/\chi\le0$ 的序列，若 $\limsup S\le S_0<B$，则
$$
 \boxed{\quad\liminf J\ \ge\
 \frac{(\sqrt{B-1}-\sqrt{S_0-1})^2}{B S_0} .\quad}              \tag{3}
$$
固定 $\beta=.234,.15625$ 可分别取 $B=4.16,8.36$。下表为必要下界的向下舍入，第一列仅为条件。反过来，若实测或严格证明的上极限 J 低于相应数值且 S 条件成立，则 $\liminf R_F/\chi$ 和 $\liminf R_a/\chi$ 同时严格为正。

| 静态上界 $S_0$ | .234 所需最小 J | .15625 所需最小 J |
|---:|---:|---:|
| 1 | .7596 | .8803 |
| 1.10 | .4667 | .6246 |
| 1.25 | .3139 | .4686 |
| 1.50 | .1836 | .3208 |
| 2 | .0726 | .1754 |
| 3 | .0105 | .0672 |
| 4 | .0001 | .0287 |

## 1. 把两个通量放在同一张球面上

梯度空间内积含真实稳态平均，取 $e=e_0$，$M=\partial(-L_s)^{-1}(f/\chi),\ x=\partial(-L)^{-1}f/\chi$。由[实际反对称分块](../joint_flux/SCHUR_ZH.md)，有界反对称算子 $\mathcal K$ 满足
$$
 (I-\mathcal K)x=M,\qquad
 (M,e)=1,\quad\|M\|^2=S,\quad (x,e)=r,\quad \|x\|^2=T_q/\chi .
$$
$J=\|(I-\mathcal K)^{-1}\mathcal K e\|^2$，由 $\mathcal K e=\partial(-L_s)^{-1}j_0$。令
$$
 O=(I+\mathcal K)(I-\mathcal K)^{-1}.
$$
O 正交，$2x=M+OM$，$4J=\|Oe-e\|^2$。特别 $(Oe,e)=1-2J$，且 J 不能等于 1，否则 $(I+O)e=0$，与 $I+O=2(I-\mathcal K)^{-1}$ 可逆矛盾。对 $r=(1+(O^Te,M))/2$，将 $O^Te$ 与 M 都沿 e 正交分解即得 (1)。

令 $\alpha=\arcsin\sqrt J,\ \theta=\arccos(1/\sqrt S)$。e 与 M 夹角为 $\theta$，e 与 Oe 夹角为 $2\alpha$，所以 e 与 OM 夹角 $\gamma\le2\alpha+\theta$。在 $JS<1$ 下，$\theta+\alpha<\pi/2$。两个等长向量 $M,OM$ 的和沿 e 分量为 $\sqrt S(\cos\theta+\cos\gamma)>0$，垂直分量长度至多 $\sqrt S(\sin\theta+\sin\gamma)$。故 x 与 e 的夹角至多 $(\theta+\gamma)/2\le\theta+\alpha$，取余弦即得 (2)。

若给定 J、S 且 $JS<1$，在平面令 O 为角 $2\alpha$ 的正向旋转，$M=(1,\sqrt{S-1})$，$e=(1,0)$。它来自 $\mathcal K$ 等于正向直角旋转乘 $\tan\alpha$。此时两垂直分量同向，以上两式下端同时取等。尖锐性仅指这个抽象几何问题。

## 2. 推出真实消磁所需代价

若某个子列的 J 比 (3) 右侧低固定余量，则
$\alpha+\theta\le\arccos(1/\sqrt B)-\varepsilon$，其中 $\varepsilon>0$ 可选为常数。由 (1) 的下端 $r\ge\sqrt{1-J}\sqrt S\cos(\theta+\alpha)$，有 $r$ 一致为正，故 $R_F\to+\infty$。式 (2) 给 $1/p^2\le B-\epsilon'$。代回真实联合界
$$
 R_a/R_F\ge c-\omega/p^2+h/R_F,\qquad c/\omega>B ,
$$
导出 $R_a/\chi$ 一致为正，矛盾。该子列论证也证明表中所说的逆向充分条件。

[check_angle_clock.py](check_angle_clock.py) 用有理数核验 14 个严格舍入以及旋转取等。目前只知 J 的一般上界 1。电流不消失及整球平均正下界都没有提供 (3) 所需的两个上界。本检验保留真实条件电流与跨模项，未将静态相消标为已经排除，未新增物理积分或读取确认集。
