# 两条真实反馈对应同一个漂移残差时钟

承接 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md) 和 [主动场分解](HODGE_ZH.md)。原 M1，固定驱动，零外场，$0\le\beta=-\tau\le.234$。记 $D=1/V,\ q=\int X,\ m=Eq,\ f=q-m,\ s^2=E f^2,\ \chi=Vs^2$，真实边缘密度 p，$k$ 为 Stein 核，$\kappa=k/s^2$。所有算子先在每个固定盒定义。考虑
$$
 b_0^\circ=b_0-E[b_0\mid q],\qquad
 r=\kappa b_0^\circ,\qquad r^-=\kappa(b_0^\circ-2j_0).
$$
这里 $j=b-D\partial\log\rho$ 是真实电流，$r^-$ 用真实逆向漂移的零模残差。两个观测的条件均值都为零。对实际 Markov 半群、中心化实观测定义有方向的配对
$$
 \mathcal T(v,w)=V\langle v,(-L)^{-1} w\rangle_\mu
              =V\int_0^\infty E[v(X_0) w(X_t)]\,dt .
$$
固定盒下的可积性同 [固定盒 Poisson 解](../fixed_test/RESPONSE_WARD_ZH.md) 和 [真实尾界](../fixed_test/STEIN_CLOCK_ZH.md)。不假设任何体积一致混合速率。

**主要结论。** 取 $\psi=(-L)^{-1}f,\ u=\partial\psi,\ w=u-E[u_0\mid q]e_0$，$J_\psi=E[j_0\psi\mid q]$。有
$$
 \boxed{\begin{aligned}
 T&:=\mathcal T(r,r)= E\|w/\chi\|^2+ E(J_\psi/s^2)^2,\\
 \mathcal T(r^-,r)&=T_q/\chi-E\kappa^2,\\
 2 E[\kappa J_\psi/s^2]&=\mathcal T(r,r)-\mathcal T(r^-,r).
 \end{aligned}} \tag{1}
$$
第一式只需要真实正向漂移的中心化观测。它把非零模式与条件零模波动、隐流记忆两项相加后精确表示为真实漂移残差的有号积分。该 T 与边缘参照时钟 $T_m$ 及真实 $T_q$ 均不同。第 3 节将两条反馈连成一个算子关系，第 4 节给出联合有号约束与只需要静态分布的充分检验。

## 1. 直接证明

记 $\gamma(q)$ 是中心化原函数，$\gamma'=\kappa$，则 $-L_m\gamma=f/\chi$。由真实边缘零流 $E[b_0\mid q]=D(\log p)'$，有
$$
 r=L\gamma+f/\chi,\qquad r^-=L^\dagger\gamma+f/\chi,\qquad
 \xi=(-L)^{-1}r=\psi/\chi-\gamma ,
$$
其中 $L^\dagger$ 表示真实稳态内积的伴随。因 R113 通量，
$$
 \partial\xi=w/\chi-(J_\psi/s^2)e_0 .                          \tag{2}
$$
两项在稳态梯度二范数中正交。用 $V\langle r,\xi\rangle=E\|\partial\xi\|^2$ 即得第一式。又 $\langle L^\dagger\gamma,\xi\rangle=-\langle\gamma,r\rangle=0$，故第二式来自 $V\langle f/\chi,\xi\rangle$。最后 $r-r^-=2\kappa j_0$，$E[j_0\mid q]=0$，得第三式。若把 $L,L^\dagger$ 及 $r,r^-$ 一同交换，则真实 $T_q$ 不变，电流改号，得到相应的逆向式。没有把 $\mathcal T(r,r^-)$ 错当成 $\mathcal T(r^-,r)$。

## 2. 先得到一条可使用的物理检验

令 $A=P|\nabla X|^2,\ g=E[\int|\nabla X|^2\mid q]$，$\Phi=(H+D\log\rho)/a$ 为 HODGE_ZH.md 的真实梯度势。记 $R_a=E\langle A,u\rangle$。由 (2) 与 $\partial\Phi=A-j/a$，
$$
 R_a/\chi=E[g\kappa]+E\langle\partial\Phi,\partial\xi\rangle .
$$
因而
$$
 |R_a/\chi-E[g\kappa]|^2\le
 T\,\big(E\|A\|^2-E\|j\|^2/a^2\big).                             \tag{3}
$$
在 [时钟或载荷定理](../fixed_bias/CLOCK_OR_LOAD_ZH.md) 任一次指数时钟条件下，$E[g\kappa]\ge .3459-o(1)$。如果 $R_a=o(\chi)$，则必有
$$
 \liminf T \ \ge\
 \begin{cases}
 .3459^2/(5\cdot4.81)>.00497 &\text{在 R112 的无权矩窗内},\\
 .3459^2/(5\cdot144)>.000166 &\text{在整个质量窗内}.
 \end{cases}
$$
这里用了 [主动项矩界](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 式 (6)，保守丢掉了不可逆耗散扣项。也可只对右侧的 $T$ 用后文的静态上界。没有次指数前提时，[末态熵估计](../fixed/ENTROPY_LOAD_ZH.md) 仍给 .118 的直接正载荷下界，可将上式的 .3459 换成 .118。

## 3. 反对称流的分块消元

记 $\mathscr G$ 为真实梯度的闭子空间，内积 $(v,w)=E\langle v,w\rangle$。固定盒 Poincaré 保证其每个元素都是某个中心化 $H^1(\mu)$ 函数的梯度。分解为
$$
 \mathscr G=\mathscr G_q\oplus\mathscr G_h,\qquad
 \mathscr G_q=\{h(q)e_0:h\in L^2(p)\}\simeq L^2(p).
$$
一维紧支撑光滑 h 有有界原函数，取闭包即得上式。正交投影由 $v\mapsto E[v_0\mid q]e_0$ 给出，因此 $\mathscr G_h$ 也包括零模的条件涨落。

在 $\mathscr G$ 定义反对称算子 $\mathcal K$，
$$
 (\mathcal K\partial F,\partial G)=V E[(j\cdot\partial F)G],
 \qquad
 ((I-\mathcal K)\partial F,\partial G)=V E[(-L F)G].                \tag{4}
$$
第一式对常数代表元无关，因为真实电流散度为零。固定盒下 $\mathcal K$ 有界。确实，[真实密度尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 式 (3)、(11) 给 $|j(X)|\le C_R(1+\|X\|^3)$ 及 $\|j G\|_{L^2(\mu)}\le C_R\|\partial G\|_{L^2(\mu)}$，后者对中心化 G 用了固定盒 Poincaré。这里绝不要求 $C_R$ 体积一致。第二式对形式域用弱意义。

由 $E[j_0\mid q]=0$，有分块
$$
 \mathcal K=\begin{pmatrix}0&-B^*\\ B&C\end{pmatrix},
 \qquad C^*=-C,\qquad
 (Bh,\partial G)=V E[h(q) j_0 G].
$$
令 $v_r\in\mathscr G$ 是 $G\mapsto V E[rG]$ 的梯度表示，即
$v_r=\partial(-L_s)^{-1}r,\ L_s=(L+L^\dagger)/2$。这里 $L_s$ 是真实稳态的对称部分，与一维 $L_m$ 不同。$E[r\mid q]=0$ 保证 $v_r\in\mathscr G_h$。把 (2) 代入 $(I-\mathcal K)\partial\xi=v_r$，取 $y=w/\chi,\ z=J_\psi/s^2$，得到
$$
 \boxed{\qquad z=B^*y,\qquad (I+BB^*-C)y=v_r.\qquad}             \tag{5}
$$
这表明两条反馈并非任意独立的向量。$I+BB^*$ 是由电流压缩产生的真实非负修正，剩下的 C 仍然反对称。特别地
$$
 T=\|y\|^2+\|z\|^2=(y,v_r),\qquad
 \|y-v_r/2\|^2+\|z\|^2=\|v_r\|^2/4 .                              \tag{6}
$$
于是隐流记忆单项的二范数至多是 $\|v_r\|/2$。这里和下文对梯度用 $\mathscr G$ 范数，对标量用 $L^2(p)$ 范数。

## 4. 静态有号界与实际时钟的额外收缩

令 $\mathscr W=\{(-B^*y,y):y\in\mathscr G_h\}$，$\Pi$ 为其正交投影。给定 $U=(U_q,U_h)\in\mathscr G$，有
$$
 \|\Pi U\|^2=\inf_h\{\|U_q-h\|^2+\|U_h-Bh\|^2\}
  =\|(I+BB^*)^{-1/2}(U_h-BU_q)\|^2.                              \tag{7}
$$
第一式因正交补恰为所有 $(h,Bh)$，第二式由最小二乘或直接参数化 $\mathscr W$。取
$$
 \Theta=\|\Pi v_r\|^2,\quad
 M=\|\Pi\partial\Phi\|^2,\quad
 F=(\Pi v_r,\Pi\partial\Phi),\quad L_0=E[g\kappa].
$$
这些量全由静态真实密度、原漂移与给定系数定义，不涉及真实前向 Poisson 解。式 (5)、(6) 说明
$$
 \partial\xi\in\mathscr W,\qquad
 \|\partial\xi\|^2=(\partial\xi,\Pi v_r)=T,\qquad 0\le T\le\Theta.
$$
因此有**只用静态量**的区间
$$
 \boxed{\quad
 |R_a/\chi-L_0-F/2|\le \sqrt{M\Theta}/2 .
 \quad}                                                       \tag{8}
$$
证明只需将 $\partial\xi$ 减去 $\Pi v_r/2$，差的范数为 $\sqrt{\Theta}/2$。保留真实 T 再投影到 $\Pi v_r$ 的正交补可得
$$
 \boxed{\quad
 |R_a/\chi-L_0-T F/\Theta|^2
 \le T(1-T/\Theta)(M-F^2/\Theta).
 \quad}                                                       \tag{9}
$$
$\Theta=0$ 时 $T=0,\ R_a/\chi=L_0$，不需要除法。即使只知道 $v_r$ 和 $\partial\Phi$，也可将 $\Pi$ 同时换为恒等算子，得到相同形式的较宽区间，且此时 $F=V E[\Phi r]$，$M=E\|A\|^2-E\|j\|^2/a^2$。这里保留的是混合有号项 F，不能从总熵产生率推出 F 的符号。

沿任一固定负质量候选族，若 $\liminf(2L_0+F-\sqrt{M\Theta})>0$，则原主动响应有 $\liminf R_a/\chi>0$。这一检验也适用于任何固定线性组合的真实扰动，只须把 $A,g,\partial\Phi$ 换成该扰动、条件零模投影和真实梯度投影。例如质量混合 $A-\sigma X$ 使用 $\Phi-\sigma\|X\|^2/2$。式 (9) 对所有固定线性组合同时成立，可以加入 $PX^2-6\beta e_0$ 这一 Ward 方向，其实际响应恒为 6，无须假设 $R_F$ 的符号。

**局限与复核。** 以上未证明两个深负点满足充分条件。固定盒的 $\Theta$ 虽有限，却可能随体积增大。精确分块、两向积分恒等式与有号区间的算术在同目录 check_schur.py 用有理有限维例子复核，没有做物理积分或访问确认集。
