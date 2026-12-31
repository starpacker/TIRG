# 临界慢化需要同向的非零模力，也会留下可辨识的静态结构

[单快照等价](SNAPSHOT_ZH.md)不要求慢化。这里研究同时有慢化的情形，进一步得到原测度下带符号的下界，并给出只用一次非零模快照预测零模的方法。若最佳预测仍保留固定比例误差，空间平均平方本身就必须出现宏观涨落。

沿用 $A,F,Z,q,\psi,s,\chi$ 的记号，$m=E_\mu q,\ Q=(q-m)/s$，$B_m=F+(\beta-A/6)m-m^3/18$。假设 $\chi\to\infty$，且对每个固定物理时长 $t$，
$$
 E|q_t-q_0|^2/s^2\to0 .                                              \tag{1}
$$
这是实际零模的慢化条件。所有结论保持原稳态，不作熵倾斜。下文 (2) 不需要 $s\to0$ 或 $Q^2$ 的一致可积性。

## 1. 等时有号界，无额外测度权

有
$$
 \boxed{\quad
 \liminf \frac{\operatorname{Cov}_\mu(q,F-m A/6)}{s^2}
                 \ \ge\ .004/24>0 .
 \quad}                                                              \tag{2}
$$
若另有 $s\to0$，且 $Q^2$ 一致可积，则右边提高到 $1.04/6$。同一正向反馈在每个典型涨落区间都必须存在。具体地，在 $s\to0$ 时，对任意固定一阶连续可微紧支函数 $p$ 且 $p(x)x\ge0$，有
$$
 \liminf\left\{\frac{E[p(Q)B_m]}s-\frac{1.04}6 E[p(Q)Q]\right\}\ge0     \tag{3}
$$
该式同时约束正负两侧的光滑局部测试。

证明从真实零模的稳态生成元开始。置
$\lambda=A/6-\beta+(q^2+qm+m^2)/18$。对 $p$ 的原函数代入生成元得
$$
 \frac{E[p(Q) B_m]}s=E[p(Q)Q\lambda]-\chi^{-1}E p'(Q).                 \tag{4}
$$
此处允许 $p(x)=x$，此时左边即为 (2) 的被估计量。写 $\ell=(Z+3A)/24-\beta\le\lambda$，$Z=q^2+A$。若 $w=Q^2$ 或 $w=p(Q)Q$ 为有界 Lipschitz 非负测试，则
$$
                   E[w_t\ell_t]-E[w_0\ell_t]\longrightarrow0
$$
对每个固定 $t$ 成立。因为 (1) 与 Cauchy 给 $E|w_t-w_0|\to0$，而 $\ell_t$ 在 $Z_t$ 有界的部分有界。在固定大阈值以上，[指数尾](SNAPSHOT_ZH.md)给指数小贡献，因为 $E Q^4\le C V^2$，由 $\chi\to\infty$ 即可。相同估计给固定时间区间的支配收敛，也适用于 $Z_t/6-\beta$。

在一个充分长、但随盒长保持固定的区间取平均。由平稳性，第一项的平均等于 $E[w\ell]$。第二项利用 $w_0$ 在起点可测及[真实割线式 (5)](../new_normal/SECANT_ZH.md)，至少是 $.004\,Ew/24$。这证明 (2)。若 $s\to0$，则 $\lambda-(Z/6-\beta)\to0$ 于概率。有界测试下可直接替换。对 $Q^2$ 权，在 $Z$ 有界部分用一致可积性，其余仍用指数尾。由[原长窗下界](../fixed_bias/CLOCK_GAP_ZH.md)，对 $Z_t/6-\beta$ 的同一步给出 $1.04/6$，故有加强版与 (3)。

## 2. 若单快照不能重建，场的均方必须发生宏观异常

以下假设 $s\to0$ 且 $Q^2$ 一致可积。记 $r_\psi=(A+m^2)/6-\beta$。则
$$
 \boxed{\quad
 \lim_{\varepsilon\downarrow0}\limsup_R
 E\!\left[\operatorname{Var}(Q\mid\psi)
                 {\bf1}_{|r_\psi|>\varepsilon}\right]=0 .\quad}      \tag{5}
$$
因此，若 $E\operatorname{Var}(Q\mid\psi)$ 沿一条子列离零有界，在该子列必有
$$
 \liminf\operatorname{Var}_\mu A>0,\qquad
 \liminf\operatorname{Var}_\mu Z>0 .                                 \tag{6}
$$
实际上还要求 $A+m^2$ 在 $6\beta$ 附近具有宏观概率质量。于是只要隐藏二阶能量自平均，单次非零模快照就能以 $o(s^2)$ 的均方误差恢复原零模，包含其正负涨落。

**证明。** 对 $0<h\le1$ 定义
$$
 W_h(X)=\frac{P_h q(X)-q(X)}h,\qquad B^{(h)}(\psi)=W_h(m+\psi).
$$
每个固定 $h$ 由条件 Jensen 和 (1) 有 $\|W_h(X)\|_2=o(s)$。使用 $b_0=\int b$ 以及 $W_h=h^{-1}\int_0^h P_t b_0\,dt$，有对任一初场 $z$
$$
 \left|\partial_q W_h(z)-(\beta-\|z\|^2/6)\right|
       \le C\sqrt h\,(1+\|z\|_4^4).                                 \tag{7}
$$
核验如下。初值切向 $v_t$ 从常量 1 出发。[单快照证明第 3 节](SNAPSHOT_ZH.md)给 $E_z\|v_t-1\|^2\le Ct^2(1+\|z\|_4^4)$ 和 $E_z\|\partial b_0(X_t)\|^2\le C(1+\|z\|_4^4)$。在 $E_z\langle\partial b_0(X_t),v_t\rangle$ 中换成常量 1，余项不超过 $Ct(1+\|z\|_4^4)$。剩下为 $\beta-E_z\|X_t\|^2/6$，对 $\|X_t\|^2$ 用 Itô 及同一四矩估计，变化也至多 $Ct(1+\|z\|_4^4)$。这甚至给出 (7) 右边的 $h$ 阶界。

将 (7) 沿初值从 $m+\psi$ 积到 $q+\psi$，由大场指数尾的同一分割，
$$
 \limsup_R\|B^{(h)}(\psi)/s-r_\psi Q\|_2\le C\sqrt h.                 \tag{8}
$$
其中沿割线出现的 $(q-m)(q+2m)Q$ 型误差趋零，因 $q-m\to0$ 于概率，$Q^2$ 一致可积，固定大场阈值之外仍用指数尾。精确割线的平方平均为 $(q^2+qm+m^2)/3$。

现在 $B^{(h)}(\psi)$ 是静态快照函数，故条件最小二乘给
$E[r_\psi^2\operatorname{Var}(Q\mid\psi)]\to0$，先取大盒再令 $h\downarrow0$，即证 (5)。若预测误差不消失，则对任意固定小 $\varepsilon>0$，$E[Q^2{\bf1}_{|r_\psi|\le\varepsilon}]$ 在该子列均有同一正下界。一致可积性使相应概率也离零有界。另一方面 $E r_\psi\ge (1.04-s^2)/6$，且 $Z-(A+m^2)\to0$ 于二范数，由径向指数尾和 $q-m\to0$ 得出。于是 (6) 成立。

在无上述异常质量时，显式估计可用 $m+B^{(h)}(\psi)/r_\psi$，在 $|r_\psi|\le\varepsilon$ 时取 $m$，先选阈值再选小 $h$。这里使用了给定盒的中心 $m$。若只关心发散的双向判定，[单快照式 (2)](SNAPSHOT_ZH.md)连 $m$ 也不需要。

**仍待排除。** 完整模型的非零模本身可能携带临界信息。即使 $A$ 自平均，式 (8) 并未证明 $B^{(h)}$ 的方差为 $O(D)$。故没有用“可以重建”代替“无临界点”。
