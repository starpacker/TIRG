# 零模方向的真实联合耗散

在原三维有限体积连续稳态和[同一 Stein 耦合](../stein_diss/PROOF.md)上，三次力还控制了零模位移在局部高曲率区域的代价。保留该项并按零模和非零模分配检验函数，可以压低全场位移的高次矩。这里没有估计相机 KL，也没有对初态或时间离散作替代。

| p | 原全场半径 | 新全场半径 | 新零模位移半径 |
|---:|---:|---:|---:|
|2|.174035|.154485|.149606|
|4|.303714|.273053|.273053|
|6|.442332|.407080|.407080|
|8|.581944|.544203|.544203|
|10|.727284|.688545|.688424|
|12|.877780|.837674|.836914|
|14|1.033632|.997137|.995929|

各列为 $L^p$ 上包，旧列用 [block.json](../stein_diss/block.json)。从仓库根运行以下命令核对 [checked.json](checked.json)。

~~~text
python -B -X utf8 goal03_dynamic/u_project/bound.py
~~~

## 1　变权探针及局部三次力

沿用 $W=X-Z=d+u$，$d=W_0$，$\int u=0$，$w=\|u\|_2$，$T=\|\nabla u\|_2^2$，$9w^2\le T\le81w^2$，$s^2=d^2+w^2$。空间积分归一化，梯度带物理波数。$X$ 与比较高斯 $Z$ 的耦合由共同扩散的生成元恒等式给出，不假设二者独立。对 $0<\delta\le1$，置
$$
 \chi^2=d^2+\delta w^2,\qquad H_\delta=d+\delta u,\qquad
 J=\delta W^2+2(1-\delta)d W-bd^2,\quad b=.94 .
$$
取 $\chi^p/p$ 的联合生成元，漂移项有权重 $\chi^{p-2}H_\delta$。关键是 $\nabla J=2H_\delta\nabla u$，故平方场可以任意减去空间常量 $bd^2$，驱动力代价不受影响。

给定程序表中的 $\alpha,\tau,\epsilon,m,l$，定义
$$
 F(Z)=\int [m\min(Z^2/l^2,1)-\epsilon Z^2] .
$$
本节使用的局部下界为
$$
 \int H_\delta\frac{(Z+W)^3-Z^3}{6}
 \ge \alpha\|J\|_2^2-\tau w^2+d^2 F(Z). \tag{1}
$$
若 $d\ne0$，令 $r=W/d$，$A=\delta r^2+(1-\delta)r$，$v=\delta r^2+2(1-\delta)r-b$，$k=.078$。除以 $d^2$ 后，三次项为
$A(Z^2/2+drZ/2+d^2r^2/6)$。扣除 $\alpha d^2v^2+kd^2(r-1)$，后一个线性项在空间平均时为零。剩余二次式中的 $d^2$ 系数为
$$
 P=Ar^2/6-\alpha v^2-k(r-1).
$$
完成平方后，加上 $\epsilon Z^2$ 就至少剩下 $Q Z^2/(16P)$，其中 $Q=16P(A/2+\epsilon)-A^2r^2$。程序以有理多项式实根计数检查
$$
 P>0,\qquad Q>0,\qquad
 l^2 Q+16P[\tau(r-1)^2-m]>0
$$
对一切实 $r$ 成立。于是 $Q Z^2/(16P)+\tau(r-1)^2$ 在 $Z^2=0,l^2$ 两个端点都控制截顶曲线，之后斜率为正。这就证明了 (1)。$d=0$ 可直接取极限，另有 $\delta/24>\alpha\delta^2$ 的检查。

对驱动差使用 $\int H_\delta|\nabla u|^2=\tfrac12\int\nabla J\cdot\nabla u$ 和 $2\int H_\delta\nabla Z\cdot\nabla u=\int\nabla J\cdot\nabla Z$。投影后的最大波数是 9，故带系数 .02 的自驱项至多 $.09\sqrt T\|J\|_2$。交叉项在 $z=\|\nabla Z\|_2$ 的超额 $(z-H)_+$ 部分至多 $.18(z-H)_+\|J\|_2$。对余下部分展开 $J=\mathrm{const}+2du+\delta u^2$，由[带限卷积](../../goal03r13/THEORY.md)有 $\|\nabla\Pi u^2\|_2\le1.529T$。分配 $(1-\beta)\alpha\|J\|_2^2$ 和 $\beta\alpha\|J\|_2^2$ 支付前两项，分别完成平方。记 $a=.02H$，则
$$
 -H_\delta\cdot[B(X)-B(Z)]
 \ge (1+F)d^2+(\delta-\tau)w^2+cT-2a|d|\sqrt T
       -\frac{.0081}{\alpha\beta}(z-H)_+^2,\qquad
 c=\delta(1-1.529a)-\frac{.002025}{\alpha(1-\beta)}. \tag{2}
$$

## 2　非零模高斯下尾

只需 $\log E_\gamma\exp(-h F)\le B$。首先按 $\exp(h\epsilon\|Z\|^2)$ 倾斜，令 $H'=h\epsilon$，程序检查 $2H'<2.974$。该步的精确对数费用为
$$
 \tfrac12\sum_i\log\frac{q_i}{q_i-2H'}+
 \frac{.824^2 H'}{1-2H'/2.974},
 \qquad q_i=2.974+K_i .
$$
倾斜后的非零模依旧独立实高斯，方差 $(q_i-2H')^{-1}$，与新的零模独立。其空间点方差 $v_*=\sum_{i\ne0}(q_i-2H')^{-1}$ 恒定。

取均匀空间网格，逐轴点数大于 6。给定零模后，场值写成 $z_0+\sqrt{v_*}P_x G$，$G$ 是标准实高斯，$P_x$ 是单位行向量。网格 Parseval 给
$$
 L\,\mathrm{avg}_x P_x^\top P_x\preceq I
 \quad (0<L\le (11.974-2H')v_*).
$$
对任意光滑有界且有正下界的标量函数 $f$，令 $g=\log \mathcal P_t f$，$\mathcal P_t$ 是一维标准高斯 OU 半群。对 $E\exp(L\,\mathrm{avg}_x g(P_xG))$ 求导并对 $G$ 做分部，指数外的因子为
$$
 L\,\mathrm{avg}_x |g'(P_xG)|^2-
 \|L\,\mathrm{avg}_x P_x^\top g'(P_xG)\|^2\ge0.
$$
不等式来自矩阵范数条件。令 $t\to\infty$ 得 Gaussian Brascamp–Lieb 上包 $(Ef(G_1))^L$，$G_1$ 为标准一维高斯。以一致逼近用于
$f(y)=\exp[-hm\min((z_0+\sqrt{v_*}y)^2/l^2,1)/L]$，再令网格加密。空间积分极限由连续性和有界收敛给出。该标量期望在 $z_0=0$ 时最大，因为每个非平凡上水平集都是居中的区间，平移只会降低其高斯质量。此时再将 $v_*$ 向下舍入成 $v$，并取 $L=(11.974-2H')v$，仍为上包。

故在倾斜费用上加 $L\log I$ 即可，其中 $y=hm/L,\ z=l^2/(2v)$，
$$
 I=e^{-y}+\sqrt{2/\pi}\,\frac{l}{\sqrt v}
 \left[\int_0^1 e^{-(y+z)t^2}dt-e^{-y}\int_0^1 e^{-zt^2}dt\right].
$$
程序用 49、50 阶 Taylor 多项式逐项积分夹逼；由余项符号可对任意非负参数使用。方括号非负，$\pi>3.14159$。有理对数上包取自 [coupled.py](../stein_perp/coupled.py)。该步骤覆盖完整高斯尾，不需要从历史样本选择分位点。

## 3　熵转移和检验的闭合

写 $M=E\chi^{p-2}(\chi^2+tT)$，$V=\chi^{p-2}d^2$，$m_0=EV$。对任意 $q>p$ 已知 $\|s\|_q\le Q_q$ 时，$EV^{q/p}\le Q_q^q$。用密度 $V/m_0$ 倾斜联合律，以 Jensen 上包其相对熵，再用第 2 节的对数矩，有
$$
 E[VF]\ge\frac{m_0}{h}\left[-B-\frac{p q}{q-p}
       \log\frac{Q_q}{m_0^{1/p}}\right].
$$
$m_0=0$ 时按连续极限。给定待证 $M\le x^p$，若 $M\ge x^p$，则 $m_0\log(m_0/x^p)\ge m_0-x^p\ge m_0-M$。因此
$$
 E[VF]\ge g m_0-\xi(M-m_0),\qquad
 g=\frac{-B-\frac{pq}{q-p}\log(Q_q/x)}{h},
 \quad \xi=\frac{q}{h(q-p)}. \tag{3}
$$

令 $D=\mathrm{diag}(1,\sqrt\delta I_\perp)$，$\zeta=1-2/p$，$\widetilde D=D(I+t K/\delta)^{-\zeta/2}$。对 Hessian 的方向项，由幂凹性
$$
 \|\widetilde D^{-1}D^2 W\|^2\le
 \chi^2(1+tT/\chi^2)^\zeta .
$$
故整个 Hessian 与比较噪声 $N^2$ 的收缩取期望后至多
$$
 M^\zeta\left[
 \delta\|\|N\|_{\rm HS}\|_p^2+(1-\delta)\|\|Ne_0\|\|_p^2
 +(p-2)\|\|N\widetilde D\|_{\rm op}\|_p^2\right].
$$
第一项和第二项直接用加权迹与 Hölder，第三项将 $\|ND^2W\|^2$ 乘 $\chi^{p-4}$ 后同样用 Hölder。$p=2$ 时省去该项。复用[分块迹幂证明](../stein_diss/PROJECTION.md)第 4 节，唯一变化是替换非零列平方权上界 $u=\delta(1+9t/\delta)^{-\zeta}$。将方括号的上包加上 $.0081\,\mathrm{exc}(p,H)/(\alpha\beta)$ 得 $C$，其中 [exc](../stein_diss/price.py) 是 $(z-H)_+$ 的 $p$ 范平方上端。常力项至多 $R M^{1-1/p}$，$R=.00141911$。

取 $\eta=C/x^2+R/x$，$r=\delta(1-\eta-\xi)-\tau$。由 (2)、(3)，若
$$
 1+g-\eta>0,\quad v_c=c-(\eta+\xi)t+\min(r/9,r/81)>0,\quad
 (1+g-\eta)v_c>a^2 ,
$$
则关于 $(|d|,\sqrt T)$ 的二次式正定，生成元恒等式要求
$\eta M<C M^{1-2/p}+R M^{1-1/p}$，与 $M\ge x^p$ 矛盾。程序只对满足严格不等式的候选值出具上端，二分选择无需假设搜索区间内条件单调。

最后写 $n=p/2$，$\rho=w^2/s^2$。将
$\{1-[1-(1-\delta)\rho]^n-9t\rho[1-(1-\delta)\rho]^{n-1}\}/\rho$
展开为 $n-1$ 次 Bernstein 多项式，取非负的系数最大上包，得到
$$
 E s^p\le x^p+\max\left\{0,\max_{0\le j<n}
 \left[\frac n{j+1}(1-\delta^{j+1})-9t\delta^j\right]\right\}
 \frac{E s^{p-2}T}{9}.
$$
末项用原 [block.json](../stein_diss/block.json) 的同耦合上端。程序从高阶向下递推，十四阶的 $Q_{20}$ 引自 [terms.json](../stein_leg/terms.json)，其余可直接用刚证得的更高阶 $s$ 半径。回执中 W0_root 为 $x$，A_upper 为 $x^p$ 的向上舍入，s_root 为最终全场半径。全程只用解析比较，未产生新轨迹、经验抽样或时间积分。
