# 单腿相位响应时距项的独立复核

原三维连续稳态下，单腿 c 相对于其余三腿的 OU 同刻修正保留了所需的相对符号。独立算法重建了[原输入](../density_phase_lag/static_lag.py)的全部 936078 个系数，逐整数一致。复核限于此同刻源、传递公式和它们接入已有低高阶表的方式。剩余传播价、密度证书和静态高阶逆矩阵仍按上游条件。

## 1　方向与传播次序

沿用[原相位时距](../density_phase_time/PROOF.md)中 \(f=X_c,\ g=X_aX_d^2\)，乘积均为双线性并在最后取实部。正反方向相减为
\[
 H(h)=\Re\mu(gP_h f-fP_hg).
\]
原噪声圆对称，d 是同向重复腿，交叉帧独立，所以该读数的噪声积分保持均值。设 \(L=L_0+D\cdot\nabla\)，\(P,Q\) 分别为真实和 OU 半群。取 \(\alpha=q_c,\ \beta=q_a+2q_d\)，\(F=(L+\alpha)f,\ G=(L+\beta)g\)。因 \(\nabla f\cdot\nabla g=0\)，
\[
 H'(0)=2J,\qquad J=\Re\mu(gLf)=
 \Re\mu\frac{\beta gF-\alpha fG}{\alpha+\beta}.
\]
\(H(0)=0\)，而 \((\partial+\alpha)(\partial+\beta)H=\Re\mu(G^-P_t F-F^-P_tG)\)。设 \(K(t)=(e^{-\alpha t}-e^{-\beta t})/(\beta-\alpha)\)。先取解算卷积，再用
\(P_s=Q_s+\int_0^sP_{s-w}(D\cdot\nabla)Q_w\,dw\)。因此
\[
 H(h)=2JK(h)+\Re\mu(G^- \widehat F-F^- \widehat G)
 +\Re\int_{\substack{u,w\ge0\\u+w\le h}}K(h-u-w)
 \mu\!\left[G^-P_u(D\cdot\nabla)Q_w F
       -F^-P_u(D\cdot\nabla)Q_w G\right]du\,dw ,
\]
其中 \(\widehat A=\int_0^h K(h-w)Q_w A\,dw\)。余项顺序必须先对 F、G 作 OU，再插入 D，最后取真实传播。有限多项式和稳态全阶场矩保证正向的 Itô 积分公式，逆端点按 \(\mu|v|^2<\infty\) 及 Hölder 分部，一腿速度与有限多项式的积分无需速度的更高矩。

对任意多项式 Z，由 \(\mu L(gZ)=0\) 和逆端点定义，
\[
 \mu G^- Z=\mu g(L+\beta)Z
 =\mu[(2\beta g-G)Z-2\nabla g\cdot\nabla Z].
\]
故同刻增量的源为
\[
 (F-2\alpha f)\widehat G+(2\beta g-G)\widehat F
 +2\nabla f\cdot\nabla\widehat G-2\nabla g\cdot\nabla\widehat F.
\]
[独立恒等式程序](identity.py) 采用不对易的二维线性扩散作纯代数核验，逐阶比较直接半群幂和上面的两次卷积至 14 阶，包含非零同刻项与余项。该例的 \(J=-1/49\)，余项内部把真实生成元与 OU 生成元各推进一次的两项系数分别为 \(193/49,330/49\)。它只检查次序与系数。

## 2　与原程序的逐项映射

令 \(\rho_\lambda=500000\int_0^hK(h-s)e^{-\lambda s}ds/K(h)\)。这是在 \(10^6 H/(2K)\) 的单位下加入静态 J 的系数。对任意两个非端点 Wick 词，先按 \(+\rho_G-\rho_F\) 配对。在左侧为 f 端点时，裸乘积系数 \(-2\alpha\rho_G\)。每条接触会在梯度交叉中返还 \(2q_i\)，因选中一条接触当导数就不再支付其 \(1/q_i\)。因此一次及以上接触的总系数为 \(-2\rho_G\sum_{\mathrm{未接触}~f}q_i\)。右侧为 g 端点时为 \(+2\rho_F\sum_{\mathrm{未接触}~g}q_i\)。原 [shift.c](../density_phase_lag/shift.c) 的 s 存 \(500q\)，故这两类对应 \(-u/250\)，并须将 g 的 u 取负。双方都未作漂移时不付该增量。完全接触且两词同频时相对权为零，最终没有零阶常数。

程序将所有词加至立方群代表。在真实平移、反演、立方变换不变的稳态下，每个有向词等价于轨道平均，原聚合系数无需另乘轨道大小。[低阶](../density_phase_lag/low.py) 对常数至六阶按轨道平均基直接相加，[高阶](../density_phase_lag/transfer7.c) 在每个定向词上先除轨道大小，再按轨道总质量开方。不属于新源的阶数没有改变。注意上游 trace.c 在 spool 之前已累计诊断矩阵 V，故 rank7、rank8 的 norm 是原生成元试探高阶范。合并后的正式高阶价来自 spool 添加新系数后的流文件和 grids。

## 3　整数误差

幅格 \(U=2^{58}\)，率格 \(R=2^{52}\)。输入系数绝对值小于 5、舍入误差至多 \(1/(2U)\)，率在 \([0,1100]\)，误差小于 \(1/R\)。两幅度先乘再向零截断，误差小于 \(7/U\)。再乘率差或单率并截断，绝对误差至多
\[
 1100\cdot7/U+25\cdot2/R+1/U .
\]
最多三条接触的 \(1/q_i<1\)，每次再计 \(1/U\)。端点因子最多 \(2\beta=107.844\)，最后再计 \(1/U\)。因此最终每个非零输出项的误差低于 \(5\cdot10^{-12}\)。

为同时覆盖向零截成零的项，可直接按所有原始配对做检验。非端点率差为零时，若两个频率不同却舍到同一格，简单的非零项计数便不够。独立率表检查不同频率有不同整数。零幅度和非零幅度截成零的检查见 [check.py](check.py)。端点全接触时未配权精确为零。对剩余全部接触，程序核验非零中间整数未被截成零。每项轨道基二范不超过 \(\max_{0\le n\le8}\sqrt{n!/2.974^n}<3\)，且 \(\|r\|_{2,\gamma}<2\)，由此可直接使用原计数乘 \(6\cdot5\cdot10^{-12}\)。

两幅整数相乘至多 \(25U^2\)，下一次整乘至多 \(25U\cdot1100R\)，都小于 \(2^{127}\)。接触及乘端点因子不超过 \(25\cdot1100 U\cdot500\beta\)。对约 240 万项的最坏有符号累加仍在 128 位内。

## 4　复算

[check.py](check.py) 只借用原全局 Fourier 表和 [Wick 顶点](../cubic_control/lift.py)。用未配槽与接触子集一次生成 F、G，独立于原 tr.marked。两指数卷积取差商，频率相等改用 \(h e^{-qh}\)，再对两支作差除 \(\beta-\alpha\)。41、42 阶 Taylor 界在两端给相同的最近整数。接触方式按左槽的标签子集枚举，右槽用每次可用的重数相乘，因此没有使用原双重递归。整数逐个与只读缓存比较，不依赖求解向量。结果见[回执](checked.json)。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_lag_audit/identity.py
python -B -X utf8 goal03_dynamic/density_phase_lag_audit/check.py (Join-Path $env:TEMP 'tirg-phasecore-0895ad/lag')
~~~

第二行的目录也可替换为同一输入的重建位置。
