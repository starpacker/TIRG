# 静态响应的非零模式代价与整条 Stein 通量逼近

原三维 M1，零外场，$a=.18\sqrt3$，$D=1/V$，$\beta=-\tau\in[0,.234]$。沿用 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md) 的 $q=\int X,\ m=E q,\ s^2=\operatorname{Var}(q),\ \chi=Vs^2$、真实边缘 Stein 核 $k$ 及电流记忆 $J_\psi$。令 $Z=\|X\|^2,\ Q=\int X^4,\ G=\|\nabla X\|^2,\ A=P|\nabla X|^2,\ B=PX^2-Ze_0$。固定盒先取静态 Poisson 解 $\psi=(-L)^{-1}(q-m)$，写
$$
 u=\partial\psi,\qquad u_0=\langle e_0,u\rangle,\qquad
 u_H=u-u_0e_0,\qquad U=(E\|u_H\|^2)^{1/2}.
$$
这里的 H 包括全部非零模式，无最低物理波数假设。以下 $C,c$ 是充分大盒与质量一致的正常数。无新增积分、抽样或确认集访问。

**结论。** 对真实静态梯度，
$$
 \|u_0\|_{L^2(\mu)}\le C(1+U),\qquad
 \left\|\frac{k-J_\psi}{s^2}\right\|_{L^2(p)}\le C(1+U)/\chi. \tag{1}
$$
因此若 $\chi\to\infty$ 而 $U=o(\chi)$，则整条电流记忆必须在均方意义下跟踪正的 Stein 通量。只对差取二范数，不要求两项各自有一致二矩。进一步有
$$
 \boxed{\quad
 \chi\le C(1+U)+CV\,\omega\,\|\psi-E[\psi\mid q]\|_{L^2(\mu)},
 \qquad \omega=\min\{s^{1/2},s^{3/5}(1+\log V)^{2/5}\}.
 \quad} \tag{2}
$$
这两式不需要先假定 $R_F$ 发散或与 $\chi$ 同阶。下文还将正交形变 Ward 的全部高分量组合估到 $C(1+U)$。

## 1. 以任意小的系数支付正交模式的场导数

由 [R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md)，对任意 $\epsilon>0$ 有体积一致的 $C_\epsilon$ 使
$$
 E[Q\|f\|^2]\le \epsilon D E\|\partial f\|_{\rm HS}^2+C_\epsilon E\|f\|^2 .
$$
因为该文指数系数可固定，转移 LSI 中 $(e^{.468t}-1)/.468$ 随 $t\downarrow0$ 趋零。对任意选定的正时间，从任意初态出发的指数矩常数仍有限。只使用全局 $Q$，无局域乘子假设。

由 [静态响应推导](RESPONSE_WARD_ZH.md) 式 (2)，
$$
 (-L+Z/6-\beta)u_0=1-\langle B,u_H\rangle/6 .
$$
由 [均方场定理](../fixed_bias/ENERGY_ZH.md) 的压缩半群估计，左侧算子在 $L^2(\mu)$ 的逆有一致界 $C_0$。于是
$$
 E|u_0|^2\le 2C_0^2\left(1+
    [\epsilon D E\|\partial u_H\|_{\rm HS}^2+C_\epsilon U^2]/36\right).
$$
这里 $\|B\|^2\le Q$，故前式足够。由共同度量配方，$-(L+Db^T)u=e_0$ 给
$$
 .935D E\|\partial u\|_{\rm HS}^2
 \le\beta E\|u\|^2+R_F\le C_1(1+E|u_0|^2+U^2).
$$
可先对有限时间积分使用能量式，再按固定盒的指数衰减取极限。取 $\epsilon$ 足够小吸收 $E|u_0|^2$ 即得 (1) 第一式。第二式来自 $D E[u_0\mid q]=k-J_\psi$ 和 Jensen。由此对任意随盒长变化、在 $L^2(p)$ 一致有界的条件乘子 $\Omega(q)$，
$$
 |V E[\Omega J_\psi]-V E[\Omega k]|\le C\|\Omega\|_2(1+U).
$$
例如 [正交形变 Ward](../fixed_bias/ORTHOGONAL_WARD_ZH.md) 的正载荷与 [直接主动通量](CONDITIONAL_ACTIVE_ZH.md) 的条件梯度载荷都适用。

## 2. 形变的高分量只需非零模式与有界常数

沿用上述正交形变 Ward 的记号
$$
 \Lambda=18G+\|B\|^2/6-2a\langle B,KX\rangle,\qquad
 \lambda(q)=E[\Lambda\mid q],\qquad
 18R_a=E[\Lambda u_0]+\mathcal H_B .
$$
对任意实际全态标量 $h$，记 $g_h=\int_0^\infty\mathcal K_t^*h\,dt$ 为 [静态响应推导](RESPONSE_WARD_ZH.md) 的零模伴随核。令 $h=18G-\Lambda$，则有严格恒等式
$$
 \mathcal H_B=E g_h+
 E\langle18(A-Ge_0)-g_hB/6,u_H\rangle .
$$
这是将 $18R_a=18E\langle A,u\rangle$ 与上式相减，再对 $E[h u_0]$ 使用标量伴随公式。$E\|g_hB\|^2\le C$ 来自 $|h|\le C(1+Q)$、R108 和对角半群的 $L^{4/3}$ 衰减。因此 $|\mathcal H_B|\le C(1+U)$，消去了对 $u_0$ 及 Hessian 范数的依赖。另一个条件协方差 $E[(\Lambda-\lambda)(u_0-E[u_0\mid q])]$ 恰为 $E[(\Lambda-\lambda)u_0]$，同样以 $h=\Lambda-\lambda$ 得到相同上界。使用这两个分解时，$\Lambda$ 的附加正项也相应改变了有号反馈，两套抵消要求不能相加。

## 3. 电流的代价与条件慢变量

沿用 CONDITIONAL_ACTIVE_ZH.md 第 4 节和 [漂移增量推导](../drift/REPORT_ZH.md) 第 4 节。对真实 $j_0=b_0-D\partial_q\log\rho$ 有 $\|j_0\|_2\le C\omega$。这个界可以保留任意固定次数的 q 权重。确实，对固定充分大 M，$|q|>M$ 的概率由势能的体积指数界至多为 $C e^{-cV}$。$j_0$ 各固定阶矩一致有界，由 R108 的漂移矩与沿零模的鞅得分表示可得。因此对任意固定 $b>0$，$\|(1+|q|^b)j_0\|_2\le C_b\omega$，指数尾可由 $s\ge c/\sqrt V$ 吸收。原边缘平稳流 $E[j_0\mid q]=0$ 给
$$
 |E[\Omega(q)J_\psi(q)]|\le C_b\omega\,\|\psi-E[\psi\mid q]\|_2
$$
对所有 $|\Omega(q)|\le1+|q|^b$ 成立。特别地，取 $\Omega=1$，用 $R_F=\chi-V E[j_0\psi]$ 及 (1) 即得 (2)。对 R113 原条件组合 $\Omega$ 也能用 [条件矩控制](../fixed_bias/STEIN_TAIL_ZH.md)，只须乘上该文的固定常数。

作为直接检验，设 $\chi\to\infty$。若 $U=o(\chi)$，则
$$
 \|\psi-E[\psi\mid q]\|_2\ \ge\
 c\max\{s^{3/2},s^{7/5}(1+\log V)^{-2/5}\}. \tag{3}
$$
把真实条件方向的 Rayleigh 比记为
$$
 \mathcal P_\psi=\frac{E\operatorname{Var}(\psi\mid q)}{D\,U^2}.
$$
这是一个实际试探函数的比值，不声称它是最佳条件常数。若 $U=0$，光滑正密度与 $u_H=0$ 给 $\psi$ 只依赖 q，(2) 便排除 $\chi$ 发散，故沿发散序列最终 $U>0$。由 (2)，
$$
 U\big(1+\omega\sqrt{V\mathcal P_\psi}\big)\ge c\,\chi.
$$
例如 $s^2\asymp R^{-1-\eta}$，$0\le\eta<8/7$。若 $\mathcal P_\psi$ 一致有界，则
$U\gtrsim R^{(8-7\eta)/10}(1+\log V)^{-2/5}$。若 $U=O(1)$，则
$\mathcal P_\psi\gtrsim R^{(8-7\eta)/5}(1+\log V)^{-4/5}$。这里没有假设所有条件测度有统一 Poincaré 常数。结果表明若非零模式静态响应范数有限，则沿真实等 q 切片必须出现一个可量化的慢方向。

**边界。** 此处的 $U$ 是静态 Poisson 梯度的非零模式二范数。它不等于时间积分的平均平方灵敏度，后者直接决定涨落。以上仍允许充分大的条件慢方向或非零模式反应，没有证明 Gate D 通过。
