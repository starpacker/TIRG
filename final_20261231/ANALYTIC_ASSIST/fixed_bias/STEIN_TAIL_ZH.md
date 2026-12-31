# R113 的 Stein 通量尾部可以由原场直接控制

承接主线 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md)。以下保持原 M1、固定驱动、尖球、零外场、$\beta=-\tau\in[0,.234]$ 和真稳态。令 $q=\int X$，$m=E q$，$s^2={\rm Var}\,q$，$D=V^{-1}$，$Z=(q-m)/s$。本篇的 Z 专指标准化零模。令 $p(q)$ 为边缘密度，$S_q=(\log p)'$，$Q=\int X^4$。空间积分归一化。

**主要改进。** 大盒中有与质量、体积一致的常数
$$
 E_\mu[Q\mid q]+D|q S_q(q)|+|\Omega(q)|\le C(1+|q|^4) . \tag{1}
$$
条件版本按 Lebesgue 几乎处处理解。即使在极稀有的零模取值也适用。这里 $\Omega$ 是 R113 中的完整条件磁性系数，包含密度得分项。

因而若 $Z^2$ 一致可积，在 R113 的正规窗口正号与局部密度收敛条件下，**无需再假设磁性系数与 Stein 核乘积有额外的尾部控制**。实际全局的第一条通量满足
$$
 \liminf \frac{V E[\Omega(q) k(q)]}{\chi_R}\ge 4.5866,\qquad
 \chi_R=V s^2.                                                   \tag{2}
$$
标准化密度若局部一致收敛到具有单位二阶矩的正概率密度，$Z^2$ 一致可积自动成立。仅有一阶矩收敛时不这样断言。本结果仍保留 R113 的两项真实非平衡反馈。

## 1. 全局四次能量的体积速度指数界

直接用 [R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md) 的势能
$$
 W=C_0+\tfrac92\int|\nabla X|^2-\tfrac\beta2\int X^2+Q/72,
 \qquad g=\partial_X W.
$$
$W\asymp 1+Q$，$LW\le-\|g\|^2/2+CW$，$\|g\|^2\ge cW^{3/2}-C$，常数均一致。这里仅对 W 强化指数，不能将同样的强化直接应用于漂移平方。取固定 $0<\theta<1/4$，
$$
 \frac{L e^{\theta V W}}{\theta V e^{\theta V W}}
 =LW+\theta\|g\|^2\le -c_1 W^{3/2}+C_1 .
$$
充分大固定 $M$ 以上右端至多 $-1$。对 $e^{\theta VW}$ 先取导数从 1 单调降至 0 的光滑凹截断，稳态积分，截断的二阶项非正。再令阈值升至无穷，用 Fatou 得
$$
 E_\mu e^{\theta V W}\le(1+C_1)e^{\theta VM}\le e^{C V} .\tag{3}
$$
特别有 $E_\mu[ (1+|q|^k)\mathbf1_{|q|>A}]\le C_k e^{-c V A^4}$，对所有充分大固定 A 和任意固定 k 成立。

## 2. 密度下界由自身得分闭合

取 $0<\epsilon<\theta/3$。对 $F=e^{\epsilon V W}$ 记 $h(q)=p(q)E_\mu[F\mid q]$。令 $\rho$ 为全态密度，$S_0=\partial_{e_0}\log\rho$ 为其常数方向得分。稳态终端平移（同 [单点证书](BIAS_ZH.md)）用单位时窗线性权给
$E S_0^2\le C V$，因 $Db\, e_0=\beta e_0-PX^2/6$ 及 $E Q\le C$。故在弱导数意义
$$
 \|h'\|_{L^1(dq)}
 \le E_\mu F\left(|S_0|+\epsilon V |\partial_{e_0}W|\right)
 \le e^{C V}.
$$
最后一步由 Cauchy、(3) 与 $|\partial_{e_0}W|\le C(1+Q^{3/4})$。可先对全态密度截断，再用可积性取极限。$h\in W^{1,1}(\mathbb R)$，于是 $h(q)\le e^{CV}$。设 $\ell(q)=-V^{-1}\log p(q)$，条件 Jensen 给
$$
 E[Q\mid q]\le C(1+\ell(q)_+).                               \tag{4}
$$

仅用 (4) 不能控制可能很低的 p。真实零模边缘稳态方程给
$$
 D S_q(q)= E[b_0\mid q],\qquad
 b_0=\beta q-\int X^3/18+a\int|\nabla X|^2 .
$$
边缘通量常数为零，因为 $p',pE[b_0\mid q]$ 均可积。由真实带宽，$\int|\nabla X|^2\le\int X^2\le Q^{1/2}$，故
$$
 |\ell'(q)|\le C(1+\ell_+^{3/4}),\qquad
 |[(1+\ell_+)^{1/4}]'|\le C .
$$
固定盒 p 在紧区有正下界，由正光滑全态密度在一个紧余场球上积分即可，所以局部链式法则合法。又 $E q^2\le C$，某个固定紧区上有一点 $q_*$ 满足 $p(q_*)\ge c>0$。从该点积分，得
$$
 \ell_+(q)\le C(1+|q|^4),\qquad D|S_q(q)|\le C(1+|q|^3).
$$
代回 (4) 得第一项。这一步同时给出 $p(q)\ge\exp[-CV(1+|q|^4)]$，并未假设势能的 Gibbs 形式。

R113 的
$$
 \Omega(q)=2n+6\beta^2+
 E[-Q/9+\|PX^2\|^2/6-2a\int X|\nabla X|^2\mid q]-4D(qS_q+1)
$$
满足 (1)，因为 $\|PX^2\|^2\le Q$ 且 $|\int X|\nabla X|^2|=|\int X^2 KX|/2\le Q^{3/4}/2$。同理，由 (3) 的密度包络可得任意固定 $j\ge1$ 的条件界 $E[Q^j\mid q]\le C_j(1+|q|^{4j})$，只需将条件指数尾界与 1 取小再积分。

## 3. Stein 变换自带尾积分

写 $p_R(z)=s p(m+sz)$，$\kappa_R(z)=k(m+sz)/s^2$，则
$$
 \kappa_R(z)p_R(z)=
 \begin{cases}
 \int_z^\infty u p_R(u)\,du,& z\ge0,\\
 \int_{-\infty}^z (-u)p_R(u)\,du,&z<0 .
 \end{cases}
$$
故以 (1) 和 Tonelli，有
$$
 E[|\Omega(q)|\kappa_R(Z)\mathbf1_{|Z|>L}]
 \le C E[Z^2(1+|q|^4)\mathbf1_{|Z|>L}].                        \tag{5}
$$
事实上，从 0 到 u 之间有 $|m+sz|\le\max(|m|,|m+su|)$，积分区间长不超过 $|u|$。右边 $|q|\le A$ 部分由标准化二阶矩的一致可积性控制。$|q|>A$ 部分至多 $C s^{-2}e^{-cVA^4}$，而 $s^2\ge c/V$，后一条由 $E[(q-m)S_0]=-1$ 和 $E S_0^2\le CV$ 得到。故 (5) 的极限上界随 L 增大趋零。由于 $\int\kappa_R p_R=1$，极限核没有丢失质量。

沿用 R113 的正规窗口假设和局部密度收敛，任意固定非负光滑紧支撑 $\varphi$ 都有
$$
 \liminf E[\varphi(Z)\Omega(q)\kappa_R(Z)]
 \ge 4.5866\int\varphi(z)\kappa(z)p_\infty(z)\,dz.
$$
这里可用 4.5866，因为 R113 第 2 节下界严格大于此数，$\varphi\kappa$ 可在紧区用非负光滑函数一致逼近，误差由 (1) 控制。取逐渐覆盖实线的截断，再用 (5)，得到 (2)。

若只知局部密度收敛，极限二阶矩是 $\lambda<1$，则仍有精确的缺失质量 $\lim_{L\to\infty}\lim_{R\to\infty} E[\kappa_R(Z)\mathbf1_{|Z|>L}]=1-\lambda$。此时没有直接推出 (2)。若极限二阶矩是 1，局部收敛与 $E Z^2=1$ 相减即给所用的一致可积性。

## 4. 给主线的判据

固定盒先做 Poisson 极限的存在性见 [静态响应推导](../fixed_test/RESPONSE_WARD_ZH.md)。沿满足 (2) 且 $\chi_R\to\infty$ 的候选族，若 $R_a=o(\chi_R)$，则 R113 式 (3) 必须满足
$$
 \liminf\frac{ V E[\Omega J_\psi]-E\langle\widetilde C-c(q)e_0,w\rangle}{\chi_R}
 \ \ge\ 4.5866 .
$$
此处 $w=\partial\psi-E[\partial_q\psi\mid q]e_0$ 按 R113 定义。若临界质量随驱动移动，应另计该响应。结果给出了**全局**需要抵消的量，但仍需控制电流记忆与随场变化的协方差，未据此宣称 Gate D 通过。
