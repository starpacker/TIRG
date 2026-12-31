# 只用正向联合统计恢复整条真实条件电流及跨模反馈

原 M1、零场、固定物理驱动、尖球，记 $q=\int X,\ f=q-Eq,\ s^2=Ef^2,\ D=1/V,\ \chi=Vs^2$。$b_0=Lq,\ A=P|\nabla X|^2,\ \psi=(-L)^{-1}f,\ u=\partial\psi$。本篇延伸[两条自相关](../joint_ward/DRIFT_SPECTRUM_ZH.md)的平均式。下文只用原正向轨道。固定盒先取无限窗，有限窗的版本在第 4 节。

**结论。** 只需记录初时的 $q,b_0$ 及未来的 q，就可以在弱意义下恢复整条真实条件电流 $J_\psi(q)=E[j_0\psi\mid q]$。加入初时的全场多项式测试，就能同时给出原 $R_a$ 的严格双侧外包，固定盒下收敛。需要的是总体期望或其严格包络，不能用单条轨道的点估计当成证书。

## 1. 任意读出和任意方向的有号分部

给定当前完整场的任意光滑测试 F，定义
$$
 I(B)=\int_0^\infty E[B(X_0) f(X_t)]\,dt,\qquad
 d(F)=\frac V2\{ E[F f]-I(LF)\}.
$$
则
$$
 \boxed{\qquad E\langle\partial F,u\rangle=d(F).\qquad}       \tag{1}
$$
直接用 $E L(F\psi)=0,\ -L\psi=f$。只在固定盒要求 $F,LF,\partial F$ 二阶可积及乘积公式合法，多项式和下述紧支撑导数原函数均满足，见[固定盒论证](../fixed_test/RESPONSE_WARD_ZH.md)。这里的负号和时间方向不可交换。

取任意光滑紧支撑 h，$H(q)=\int_0^q h(y)dy$。对真实零模边缘密度 p，记 Stein 核 k 使 $E[h k]=E[H f]$。由 $L H(q)=h b_0+D h'$ 和[真实条件通量](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)，有
$$
 \boxed{\quad
 2E[h J_\psi]= E[H f]+I(h b_0+D h'),\qquad
 2D E[h u_0]= E[H f]-I(h b_0+D h').
 \quad}                                                      \tag{2}
$$
第一式也可由 $j_0=b_0-D\partial_0\log\mu$ 在全场坐标直接分部得到。写
$$
 P(q)=\int_0^\infty E[f(X_t)\mid q_0=q]dt,\qquad
 B(q)=\int_0^\infty E[b_0(X_0)f(X_t)\mid q_0=q]dt.
$$
这些积分可先在一范数取极限。于是作为分布
$$
 2 p J_\psi=p(k+B)-D(pP)' .
$$
这完全指定了 $p\,dq$ 几乎处处的 $J_\psi$。实际检验应优先用 (2)，不必微分拟合密度。取 $h=1$ 得到 $2EJ_\psi=s^2+I(b_0)$。此时对时间分部可回到两条自相关的无条件均值式。

## 2. 联合外包直接针对主动响应

取有限组 $F_i$，$G_{ij}=E\langle\partial F_i,\partial F_j\rangle,\ d_i=d(F_i)$。给定任意原扰动 C，包括 $A,\ e_0,\ -X$ 或它们的实线性组合，令 $a_i=E\langle C,\partial F_i\rangle$。设
$$
 N^2=V I(f)=\chi T_q,\quad b=N^2-d^tG^+d,\qquad
 e=E\|C\|^2-a^tG^+a .
$$
全部只需实际静态矩和当前的 $LF_i$ 对未来 f 的正向相关。不需要 $L_s^{-1}$、得分、Poincaré 常数、未知投影或反向实验。
$$
 \boxed{\qquad |R_C-a^tG^+d|^2\le b e .\qquad}               \tag{3}
$$
$N^2=E\|u\|^2$ 来自真实稳态平方恒等式。将 u 与 C 同时正交投到 $\partial F_i$ 的张成空间，只对剩余两项用 Cauchy 即得。重复列用伪逆，两个右端列必须与 G 的核正交。实数有理矩可用[精确脚本](moment_interval.py)的 bounds(G,d,N2,[a],[[E_norm_C_squared]],[1])，**本篇的中心须取其返回值的相反数**。多列方向时最后的 D 输入原 $E\langle C_i,C_j\rangle$。若各输入只有区间，应保留整个半正定约束
$$
 \begin{pmatrix}G&d&a\\d^t&N^2&R_C\\a^t&R_C&E\|C\|^2\end{pmatrix}\succeq0 .
$$
正规化至 $u/\chi$ 时，d 除以 $\chi$，$N^2$ 除以 $\chi^2$。沿某个候选族若中心减半径后有严格正下极限，即排除该族的联合抵消。用旧的全窗有号界、质量方向及各 Ward 等式作交集仍然有效。

若先取全部 $F=H(q)$，由 (2) 已知精确投影 $\overline u(q)e_0=V(k-J_\psi)e_0$，而 $A$ 的相应投影为 $\bar G(q)e_0=E[\int|\nabla X|^2\mid q]e_0$。于是主动响应中心为 $E[\bar G\,\overline u]$，两残差平方为
$$
 N^2-E\overline u^2,\qquad E\|A\|^2-E\bar G^2 .
$$
这一步以正确方向保留了真实电流与热梯度的相关性。增加全场 F 时，先将 $\partial F$ 减去 $E[\partial_0 F\mid q]e_0$，并相应扣掉已知配对，再对新残差用 (3)。若逐阶取全场多项式，固定盒 b 递减至零，因为真实梯度在多项式梯度的闭包，见[矩逼近](MOMENTS_ZH.md)。因此整个区间收缩到真实值，即使 A 本身有非梯度分量也成立。


## 3. 原场上的低阶选择

除 q、常平移、$\int X^2/2$ 外，取三次测试
$$
 F_3=\int X|\nabla X|^2,\quad
 \partial F_3=A+K P X^2,\qquad
 L F_3=\langle b,A+K P X^2\rangle+2D\operatorname{tr}(K)q .
$$
导数由空间分部得 $2XKX-|\nabla X|^2=|\nabla X|^2+KX^2$，Laplacian 由 $\sum e_i\nabla e_i=0$ 和 $\sum|\nabla e_i|^2=\operatorname{tr}K$ 得出。可直接以 $C=A,\ F=F_3$ 做扣减。也可利用 $KP X^2$ 的零模为零，得到独立的有号区间
$$
 |R_a-d(F_3)|^2
 \le E\|\nabla P X^2\|^2\ \frac{R_F+\beta N^2}{p_0},\qquad
 p_0=\tfrac34[9-18a^2].
$$
这里用[梯度配方](../joint_flow/DISK_ZH.md)式 (5) 在零频先将 $\beta E\|u\|_M^2$ 移回右侧，得到 $p_0E\|\nabla u\|^2\le R_F+\beta N^2$。这条区间不涉及对尖球的四范数估计。无须将 $d(F_3)$ 误当成完整主动响应。

## 4. 无穷尾与有限窗不可混用

若目标本身是长度 H 的阶跃，取 $\psi_H=\int_0^H P_t fdt$。在 (1) 中以 $I_H$ 替换 I，首项改为 $E[F(X_0)(f(X_0)-f(X_H))]$。式 (2) 同样把 $E[H(q)f]$ 改成对应的两时刻差，条件记忆改用 $\psi_H$。式 (3) 的 $N^2$ 可用[有限窗上界](../joint_ward/CROSSING_ZH.md)替代。若目标仍是静态量，则必须另付尾部。例如固定盒的[显式上界](POINCARE_ZH.md)直接给
$$
 |I(B)-I_H(B)|\le P_* e^{-H/P_*}\sqrt{{\rm Var}(B){\rm Var}(q)} .
$$
常数可能极大。冻结的五帧相机不能直接观测 $b_0$ 及全部 $LF_i$，不能将以上公式当成已算出的原大盒上下界。脚本 [check_polarized.py](check_polarized.py) 核对带旋转过程的非恒定条件记忆、时间方向和双投影。没有新增物理积分或访问确认集。

