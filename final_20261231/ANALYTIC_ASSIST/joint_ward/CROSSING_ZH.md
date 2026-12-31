# 真实有限时滞的正通量与半衰时刻的隐电流下界

**在真实零模协方差降到一半时，如果所用时间不超过易感度的量级且比例至多为 1，主动阶跃响应仍相对易感度消失，那么真实隐电流必须有确定正号。** 在 $\beta=.234$ 其贡献至少占 $\chi$ 的 6.7%，在 $\beta=.15625$ 至少占 16.0%。此处沿 $\chi\to\infty$ 的序列，不假设 FDT、投影过程可逆或零模为 Markov 过程。

## 1　原非可逆过程的每个有限滞后都有正标量通量

沿用 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)、[R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md) 及[全频响应定理](DYNAMIC_ZH.md)的原物理 M1 和质量窗，$q=\int X,\ f=q-Eq,\ s^2=E f^2,\ \chi=V s^2,\ D=1/V$。$q_t$ 指原完整稳态轨迹上的零模。令
$$
 \rho(t)=E[f(X_t)f(X_0)]/s^2,\qquad d_t=1-\rho(t)\in[0,2].
$$
在每个固定盒，记 $p$ 为真实零模密度，$j_0$ 为全态稳态电流速度的零模分量。对 $T>0$ 定义阶跃响应
$$
 \psi_T=\int_0^T P_t f\,dt,\quad U_T=\partial_X\psi_T,\quad
 R_F(T)=E\int U_T,\quad R_a(T)=E\int|\nabla X|^2 U_T,
 \quad J_T(q)=E[j_0\psi_T\mid q].
$$
$U_T$ 为时间积分后的梯度。下面的 $u_t=\partial_X P_t q$ 仅指脉冲梯度。R113 有限时 Poisson 通量满足
$$
 D E[U_{T,0}\mid q]+J_T(q)=k_T(q),\qquad
 p(x) k_T(x)=E[(q_T-q_0)\mathbf 1_{\{q_0\le x\}}].
$$
有更强的逐阈值身份
$$
 \boxed{\quad p(x)k_T(x)=
 E[(q_T-x)(\mathbf 1_{\{q_0\le x\}}-\mathbf 1_{\{q_T\le x\}})]\ge0,
 \qquad E k_T=\tfrac12 E(q_T-q_0)^2=s^2 d_T .\quad}             \tag{1}
$$
第一式仅用两个边缘相同。被积量对每条路径非负，它在向上或向下穿越时等于终点距阈值的绝对值。对阈值积分即得第二式。有限盒正时间真实椭圆转移使两向穿越都有正概率。无须协方差单调、非负或任何时滞预测符号。特别
$$
 R_F(T)/\chi=d_T-E J_T/s^2 .                                    \tag{2}
$$

这给出正的有限时间测度，其总质量由**真实双时刻方差**决定。用 $G=\int|\nabla X|^2,\ g(q)=E[G\mid q],\ A=P|\nabla X|^2,\ w_T=U_T-E[U_{T,0}\mid q]e_0$，有
$$
 R_a(T)=V E[g k_T]-
 \big(V E[g J_T]-E\langle A-ge_0,w_T\rangle\big).             \tag{3}
$$
这里 $w_T$ 保留同一 q 下的零模变化。

## 2　亚指数长的任意滞后都有严格正的载荷

无须任何长时混合假设，对 $\log(1+T)=o(V)$，包括趋于零的 T，
$$
 \boxed{\quad
 \liminf\frac{E[g k_T]}{E k_T}\ge .3459,\qquad
 \liminf\frac{E[\Lambda k_T]}{E k_T}\ge 6.02447112 .
 \quad}                                                       \tag{4}
$$
$\Lambda$ 是[正交形变](../fixed_bias/ORTHOGONAL_WARD_ZH.md)的逐状态非负量。第二个载荷属另一分解，未在 (3) 中相加，也未删除有限时间正交形变的端点。

先证 $\|k_T\|_{L^2(p)}\le C T$。由 [条件电流控制](../fixed_test/HIDDEN_COST_ZH.md) 第 3 节及其引用的 R108 全局矩与零模终端平移，$\|j_0\|_4+\|f\|_4\le C$。所以 $\|J_T\|_2\le C T$。$T\le1$ 时共同度量给 $\|u_t\|_{L^2(\mu)}\le C$，$T\ge1$ 时 $E\|U_T\|^2\le T\chi/2$ 且 $s^2\le C$。这证明 $D\|U_T\|_{L^2(\mu)}\le CT$，代入通量即可。

再证 $E k_T\ge c D\min(T,1)$。取 $\ell=\min(T,1)$，仅在 $[T-\ell,T]$ 令终端平移方向为零模、振幅线性从 0 到 1。由[末窗平移](../fixed_bias/BIAS_ZH.md)的分部，令
$$
 Z=(2D)^{-1/2}\int_{T-\ell}^T
 \left[\ell^{-1} e_0-\frac{t-T+\ell}{\ell}Db(X_t)e_0\right]\cdot dW_t .
$$
则 $E[Z(q_T-q_0)]=1$，因为 $q_0$ 在末窗开始时已知且 $Z$ 条件均值为零。真实 $Db\,e_0=\beta e_0-PX^2/6$ 和全局四阶矩给 $E Z^2\le C/(D\ell)$。由 Cauchy 与 (1) 得下界。

因此 $\|k_T/E k_T\|_2\le C V\max(1,T)$。[逐时热梯度](../fixed_bias/CLOCK_OR_LOAD_ZH.md)给 $\Pr_\mu(G<.3459)\le e^{-2cV}$。由 (1) 的非负性及 Cauchy，
$$
 E[G k_T]/E k_T\ge .3459\,[1-C V\max(1,T)e^{-cV}].
$$
再用逐状态 $\Lambda\ge17.4168G$ 得 (4)。这也直接推广至任意非负滞后混合，只要所有滞后均小于同一个亚指数上限、总载荷正且有限。这里没有用 $T\to\infty$ 与大盒极限的交换，(4) 不能无条件外推到静态核。

## 3　从脉冲的剩余方差得到有限滞后的联合符号限制

令 $B_*,W,h,c$ 为[全频响应定理](DYNAMIC_ZH.md)的同一行，$c=.001+B_*W,\ 0<W<.17,\ -.39<h<0$。在任意 $\chi\to\infty$ 序列上假设 $T/\chi$ 有界，则
$$
 \boxed{\quad
 \frac{R_F(T)R_a(T)}{\chi^2}
 \ge c\left(d_T-\frac{E J_T}{s^2}\right)^2
    -\frac{W T}{2\chi}d_T(2-d_T)-o(1).
 \quad}                                                       \tag{5}
$$
左边可用 (2)–(3) 展开。与仅对两条反馈取范数不同，它们的**联合有号配对**在 (5) 中出现。

先按真实半群的稳态平方等式和 $P_T f$ 在 $f$ 上的投影，
$$
 E\|U_T\|^2\le T\int_0^T E\|u_t\|^2dt
 =\tfrac12 T V(s^2-E|P_T f|^2)
 \le\tfrac12 T\chi [1-\rho(T)^2] .                            \tag{6}
$$
投影保留了真实协方差平方，不需要 $T$ 以前的相关曲线单调。又
$\sup_{t\ge0}\|u_t\|_{L^2(\mu)}\le C(1+\sqrt\chi)$。确实，单位时段内共同度量限制其增长因子，$t\ge1$ 时与前一个单位时段的平均能量比较即可。

在全频响应定理第 2–4 节取阶跃输入 $\xi=1,\ u=U_T,\ \dot u=u_T$，精确得到
$$
 R_F(T) R_a(T)\ \ge\
 c R_F(T)^2-W E\|U_T\|^2+h R_F(T)+\frac d{dT}\mathcal D_{U_T}.
$$
由 (6) 及脉冲上界，$|R_F(T)|\le C\chi$，
$|\frac d{dT}\mathcal D_{U_T}|\le C\chi(1+\sqrt\chi)=o(\chi^2)$。
故 (5) 成立。

若 $R_a(T)=o(\chi)$，则
$$
 \left|d_T-E J_T/s^2\right|^2\le
 \frac{(T/\chi)d_T(2-d_T)}{2(B_*+1/170)}+o(1).              \tag{7}
$$
这里除以 $c\ge.001$，用 $W/c\le1/(B_*+1/170)$。同样结论适用于响应乘积的上极限非正，即 $\limsup R_F(T)R_a(T)/\chi^2\le0$。

**半衰检验。** 若 $\rho(T)=1/2$，包括实际第一次达到的时刻，(7) 给出下列保守数值。后两列各自额外假设 $R_a(T)=o(\chi)$，不把第一时刻数值当作模型已知参数。

| 质量窗 | $B_*$ | 若 $\limsup T/\chi\le1$，则 $\liminf E J_T/s^2$ 至少 | 若 $\limsup E J_T/s^2\le0$，则 $\liminf T/\chi$ 至少 |
|---|---:|---:|---:|
| 全窗 | 2 | .067 | 1.337 |
| $[0,.15625]$ | 3.25 | .160 | 2.170 |

最后一列沿 $T/\chi$ 有界的子列用 $d_T=1/2$ 即得，若其下极限无穷则自动成立。更直接地，若 $\limsup E J_T/s^2\le0$ 且 $\limsup T/\chi\le 2B_*/3$，则
$\liminf R_a(T)/\chi\ge .0005$。这是把 (5) 除以最终为正且下极限至少 $.5$ 的 $R_F(T)/\chi$ 得到。未预设实际电流非正。

## 4　完整阶跃曲线的约束只需标量双时刻数据作上包

写 $\bar d=\int_0^1 d_{rT}dr,\ b_d=\int_0^1 r d_{rT}dr-\bar d^2/2$。有
$$
 \int_0^T R_F(t) R_a(t)dt
 \ge c\int_0^T R_F(t)^2dt + h\int_0^T R_F(t)dt
       -W\chi T^2 b_d .                                      \tag{8}
$$
这是任意有限 T 的不等式，不要求 $T=O(\chi)$。由第 3 节未丢弃导数的精确不等式积分，端点 $\mathcal D_{U_0}=0,\ \mathcal D_{U_T}\ge0$。另一方面，真实过程上
$$
 \int_0^T f(X_t)dt=\psi_T(X_0)+\sqrt{2D}\int_0^T U_{T-t}(X_t)\cdot dW_t.
$$
用时变 Itô 公式即可，右边两项正交。因此
$$
 \int_0^T E\|U_t\|^2dt
 =\tfrac V2\left[\operatorname{Var}\!\left(\int_0^T f(X_t)dt\right)
                 - E\psi_T^2\right]\le\chi T^2 b_d .
$$
最后一步用 $E\psi_T^2\ge s^2(\int_0^T\rho(t)dt)^2$，并展开真实方差。因而 $b_d\ge0$。若 $T$ 是第一次半衰时刻，$0\le d_{rT}\le1/2$，将全部质量放到最右的长度 $2\bar d$ 区间给 $\int_0^1 r d_{rT}dr\le\bar d-\bar d^2$，故 $b_d\le\bar d-3\bar d^2/2$。

例如 $\chi\to\infty$，第一次半衰前 $\bar d\to1/4$，$\int_0^T E J_t\,dt=o(s^2 T)$，且 $\int_0^T R_F(t) R_a(t)\,dt=o(\chi^2 T)$。在 $T/\chi$ 有界的子列代入 (8) 和 Jensen 得
$\liminf T/\chi\ge (B_*+1/170)(1/4)^2/(1/4-3/32)$，全窗大于 .802，较浅窗大于 1.302。该例只用平均电流条件，未对每个时滞假设 (2) 右边的电流项消失。

[check_crossing.py](check_crossing.py) 以非对称同边缘耦合及有理数核对 (1)、方差扣减和时钟常数。证明另依赖同目录两份证书。未新增物理积分或确认集访问。这些是有限时滞的必要关系，未由其推断静态消磁、实际半衰时刻或深负质量临界性。
