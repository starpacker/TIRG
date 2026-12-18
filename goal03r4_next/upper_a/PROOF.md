# 五帧相机前的符号和共模误差分账

A 看不见驱动符号本身，准备期里互相抵消的符号信息只需按它对随后五帧方向的影响付费。固定原场、原离散门和原拍摄条件，这把 A 的条件上端推至 .002614826006826 nat，B 保留符号辨识费用后为 .008820516003819 nat。结果仍跨越多个数量级，不给出稳态时间箭头或三维指数。

## 一　相机方向泛函

用 [原路径比较](../../goal03r3/visible/ashen/proof.md) 第 1 节和 [更正后的成对门](../../goal03r3/gate_pair/proof.md)。在给定相机读数的正反密度 p,q 上取

\[
 m_y=(p+q)/2,\quad r_y=(p-q)/(p+q),\quad s_y=|\operatorname{atanh} r_y|,\quad
 D_v=\int m_y[1-v(\min(s_y,1.74))/\cosh s_y],
\]
\[
 \ell=(e^{1.37}-1)^{-1},\qquad
 v(s)=\sqrt{1+2\ell+\ell^2\cosh^2s}-\ell\cosh s .
\]

这两个密度均为等概率正负驱动的五帧电影。A 的全场反号配合第一轴半周期平移使电影同律，B 只借此控制偶部。D_v 支付的是条件读数方向差，既不分别估计两个大似然，也不假设读数马尔可夫。上游真实 K 使用原始接受门、拒绝原子和拒绝后虚提议，保持原被动 Gibbs 初态。下述改变限于制备项。沿 [联合换算](../../goal03r3/JOINT.md)，有

\[
 \begin{aligned}
 (1-e^{-1.37})D_v &\le E_\pi [C(e)+f(t)]+.000262754,\\
 I_A&\le 3.266 D_v+.00007526458,\\
 I_B&\le 4.1047 D_v+5.31638\,\kappa+.0008886666 .
 \end{aligned} \tag{1}
\]

末式保留旧的 \(\kappa\le .0008916096\)，参见 [四元后验系数](../../goal03r3/polytope/balance.py) 的 285 行参数。两个常数尾项覆盖非线性及大对数部分，不能把二次方向量直接当 KL。这里先界原真核，正核删失的次概率目标 J 由 \(J\le I+1.1\,10^{-19}\) 收回。不对正核重归一或由补数构造拒绝分支。若从 J 再转回 I，另需 \(1.8\,10^{-16}\)，直接使用 (1) 无需该来回转换。

记 \(\rho_\sigma=d(\pi K_\sigma^{48})/d\pi\)，\(w_\sigma\) 是 [原加性多项式](../../goal03r3/weakdual/test.md) 的第 48 步。取零模位移 \(a=(2.28/2.68)(1-.99732^{27})\)，在 x 的两个物理场 \(y_\sigma=x+\sigma a\) 上取值。置

\[
 R_\sigma=\pi(y_\sigma)/\pi(x),\quad \langle h\rangle=\sum_{\sigma=\pm}R_\sigma h_\sigma/2,\quad
 A=\langle1\rangle,\quad m=\langle\sigma\rangle/A ,
\]
\[
 u_\sigma=\rho_\sigma(y_\sigma),\quad x_\sigma=u_\sigma-w_\sigma(y_\sigma),\quad
 e=\langle u\rangle,\quad et=\langle\sigma u\rangle,\quad
 v=\langle w\rangle,\quad o=\langle\sigma w\rangle .
\]

局部 v 表示试探密度平均。不要把这里的 m 与电影背景 \(m_y\) 混淆。制备价格 \(f(t)=.007 d(t)+.034 d(t)^2,\ d(t)=t^2/(1-.4t^2)\)，\(C(e)\) 由原比较式给出，满足

\[
 C(e)\le e+1.37,\quad C(e)\le C_0(e)=e-1-\log e,\qquad
 C(e)\le-\log d+2\log[(1+\ell)/(\ell+v(1.74)\sqrt{e/d})]
             +(d-e)\ell/(1+\ell)+e-1\quad(d\ge e).
\]

## 二　把隐藏符号的正交投影接入相机支撑

先在一个真实正号物理场 z 上写 \(Jz=2a-z\)，仅这一段用 J 表示反射。沿 [交叠引理](../../goal03r3/orthogonal/overlap/PROOF.md)，S 投影到 \(\pi h=(\pi h)\circ J\)，\(S h(z)=\pi(Jz)[h(z)+h(Jz)]/[\pi(z)+\pi(Jz)]\)。记 \(Q=1-S\)，\(\lambda=1.75,\ g=4.6\)。令

\[
 {\cal T}=\sup_{\|h\|_\infty\le g}
 [2(h,\rho_+-w_+)_\pi-\|S h\|^2-\lambda\|Qh\|^2] .
\]

由于 \(\rho_-(-z)=\rho_+(z)\) 且试探同样协变，反射对 \((z,Jz)=(x+a,-x+a)\) 正对应上述两号移位。配对后 \(Qh_\sigma=\sigma\langle\sigma h\rangle/A\)。故 \({\cal T}=E_\pi H(x_+,x_-)\)，H 是对两实数 \(|h_\sigma|\le g\) 取

\[
 \max_h\{2\langle h x\rangle-\langle h^2\rangle-(\lambda-1)\langle\sigma h\rangle^2/A\}.
\]

唯一最大元可测，交换两点同时交换最优分量，故可从局部最大元重建全域测试。在 \(g_0=g/(1+\alpha|m|),\ \alpha=1-1/\lambda\) 内，即 \(\max |x_\sigma|\le g_0\)，无约束解 \(h_\sigma=x_\sigma-\alpha\sigma(et-o)/A\) 已可行。行绝对和至多 \(1+\alpha|m|\)。得到

\[
 H=\langle x^2\rangle-\alpha(et-o)^2/A . \tag{2}
\]

降低的恰是正交补分量。原来若直接代换旧支撑，等权对上的纯奇误差会失去控制。此处在新支撑中重新支付后验费用。B 的正号奇响应仍单独由 (1) 支付。

## 三　联合传播的有限时间谱界

设 P 为被动可逆单步，\(\Pi_o\) 为全场反号奇投影，\(N=48,\ Y=\sum_{j<N} P^{2j}\Pi_o h,\ E=(h,Y)_\pi\)。从 [调和交叠](../../goal03r3/orthogonal/overlap/HARMONIC.md) 取 \(\rho>.11729928,\ \epsilon<2.194\,10^{-10}\)，旧引理 (1) 给

\[
 \rho\|SY\|^2\le (Y,(1-P^2)Y)_\pi+\delta,\quad
 \delta=2\rho\epsilon N^2g^2/(1-\rho).
\]

新一步保留损失能量和剩余能量之间的关系。取 \(T(z)=\sum_{j<N}z^j,\ b=1.07/N\)，对于 \(0\le z\le1\) 有

\[
 (1-z)T(z)^2+bT(z)^2 \le C_* T(z),\qquad C_*=\sup_z[1-z^N+b T(z)].
\]

导数除以 \(z^{N-1}\) 后严格递减，故用 36 次有理二分夹住唯一极大点，分别取两端代入两项上包。对 \(P^2\) 应用谱定理得

\[
 (\rho+b)\|SY\|^2+b\|QY\|^2\le C_*E+\delta .
\]

由加权 Cauchy，\(E^2\le [\|Sh\|^2/(\rho+b)+\|Qh\|^2/b](C_*E+\delta)\)，解出

\[
 E\le U\|Sh\|^2+V\|Qh\|^2+\delta/C_*,\quad
 U=C_*/(\rho+b),\qquad V=C_*/b . \tag{3}
\]

旧的三角合并需交叉项且用到 \(\|Sh\|_\infty\le2g\)。这里仅对 Y 用 \(Ng\) 上界。

其余传播沿 [真核三分量二次型](../../goal03r3/orthogonal/overlap/PROOF.md) 第 2、3 节，保留真实 K 与被动 P 的差异。取 \(c_j=e^{2j\cdot568/10^5},\ p=1.09,\ \beta=.46\)。记 \(A_0=\sum c_j,\ B_0=\sum c_j\sum_{i=1}^j b_i\)，其中 \(b_i\) 按该引理以 g=4.6、[338 超额表](../../research338/excess.csv) 及 [已更正的被动事件](../../goal03r3/gibbs_fix/PROOF.md) 计算。取 \(W=N^{-1}\sum_{j<N}\beta c_j^2/[1-\beta(pc_j-1)]\)。因被动奇分量能量随 j 递减，用 (3) 得真核能量上界

\[
 \sum_{j<N}(\|\Pi_e K^jh\|^2+(1+\beta)\|\Pi_o K^jh\|^2)
 \le a_*(\|Sh\|^2+\lambda\|Qh\|^2)+b_* ,
\]
\[
 a_*=\max(A_0+WU,(A_0+WV)/\lambda),\qquad b_*=B_0+W\delta/C_* .
\]

沿 [pre_only](../../goal03r3/CERTIFICATE.json) 取
\(r_e=8(.000103678605638)+\sqrt{48}\cdot495\,10^{-9}\)，
\(r_o=8(.000220365286921)+\sqrt{48}\cdot955\,10^{-9}\)。
对真核望远镜残差分扇区 Cauchy 及配方，

\[
 {\cal T}\le (r_e^2+r_o^2/(1+\beta))a_*+b_*/a_*
 \le .000218666534211 .
\]

此处误差源是有界测试函数的真实 48 步传播。未对主动半群假设全域二范收缩。

## 四　同场保护与两分量支撑

令 \(\tau=.85,\ D=.1,\ \eta=\exp(-.00096\cdot470)\)，
\({\cal B}=\{.09,.14,.23,.36,.6,1,2,4\}\)。下面的保护在同一物理场 y 上计算，再代入移位后的 \(y_\sigma\)。

\[
 G_\sigma(u)=D\max_{b\in{\cal B}}(2\sqrt{\eta/b}-u/b-(w_{-\sigma}(y))_+)_{+}^2,\quad
 \psi_\sigma(u)=G_\sigma(u)-G_{-\sigma}(\eta/u).
\]

各项是给 \(\eta/u\) 的仿射下支撑所加的正部平方。对 \(\log u\) 的 Lipschitz 常数至多 \(2D\eta/.09\)，取最大保留这一常数。[同场条件 Cauchy](../../goal03r3/visible/common/proof.md) 给

\[
 E_\pi\langle\psi\rangle\le (3D\eta/.09)S_{470}\le .000003298912248.
\]

其中 \(S_{470}\) 是 338 对应行除以 \(10^{36}\)，2 号乘积约束使用同一场的两种驱动。逐号 \(G_{-\sigma}(\eta/u)\le D\min((x_\sigma)_+^2,K_*^2)\)，\(K_*=2\sqrt{\eta/.09}\)。目标为逐点上包

\[
 C(e)+f(t)-\tau H-\langle\psi\rangle \le U(x). \tag{4}
\]

**尾和全域。** 记 \(c_0=\tau/\lambda-D>0\)。用 \(\lambda\langle h^2\rangle\) 上界对偶惩罚得到逐号 Huber 下界 \(\lambda^{-1}L_{\lambda g}(x_\sigma)\)，其中 \(L_r(x)=\inf_z[z^2+2r|x-z|]\)。因 \(\min(x^2,K_*^2)\le z^2+2K_*|x-z|\)，可用

\[
 \tau H+\langle\psi\rangle\ge c_0\langle L_{r_*}(x)\rangle,\qquad
 r_*=(\tau g-DK_*)/c_0\ge g\ge g_0>1/(2c_0) .
\]

故全域 \(U_{\rm all}=1.37+f(1)+|v|+A/(4c_0)\)。若某号 \(|x_\sigma|>g_0\)，从上式扣 \(A(1+\sigma m)c_0(g_0-1/(2c_0))^2/2\)。若又有 \(-g_0<w_\sigma<g_0\)，则此号必为正误差，\(e\ge A(1+\sigma m)(w_\sigma+g_0)/2\)。扣费前可先用 \(C_0(e)\) 的对数下端，把 \(U_{\rm all}\) 与 \(v-1+f(1)+A/(4c_0)-\log[A(1+\sigma m)(w_\sigma+g_0)/2]\) 取小。

**核心区。** 令 \(X=e-v,\ Y=et-o,\ c=(\tau-D)/A,\ k=c/(1-m^2),\ r=\tau\alpha/A\)。由 (2) 和一侧 Jensen，(4) 左端不大于

\[
 C(e)+f(t)-cX^2-k(Y-mX)^2+rY^2-D(-X)_+^2/A-\langle G\rangle. \tag{5}
\]

低区 \(e\in[l,u]\subset[0,.94]\) 的 38 格逐格处理。用 \(e=u\) 代入 G 可得下界，因 \(u_\sigma=e(1+\sigma t)/(A(1+\sigma m))\)。其余二次项按固定 t 在两端插值，负曲率绝对上界 \(4\tau/[A(1-|m|)]\)，故加 \(\tau(u-l)^2/[2A(1-|m|)]\)。C 的两个凸上包在格上各自取端点，再对两次结果取小。比较 d 按 [原表](../../goal03r3/visible/common/rows.py) 选择且逐格检查 \(d\ge u\)。

每个端点上将 f 用关于 \(t^2\) 的弦上包。G 是分段二次，交点为相邻两条支撑线交于 \(u_\sigma=2\sqrt{\eta}/(1/\sqrt b+1/\sqrt{b'})\) 以及支撑降至零的位置。按两号交点及弦端点合并分段，各段只需考虑端点和凹二次曲线的可行顶点。

高区 \(e\ge T_0=.94\) 先做快速上包。舍 (5) 的末两项，用
\(C_0(e)\le C_0(v)+(1-1/v)X+hX^2\)，
\(h=C_0(T_0/v)/(T_0-v)^2\)，靠近奇点时用 \(1/[2\min(T_0,v)^2]\)。仅在 \(v>.05\) 时使用。令 \(z=|o/v|,\ s=.5\) 或 1。对 \(|t|\le s,\ z<s-.001\) 以 \(Y'=e(t-o/v)\) 写

\[
 f(t)\le f(z)+f'(z)|Y'|/T_0+
 \frac{f(s)-f(z)-f'(z)(s-z)}{(s-z)^2T_0^2}(Y')^2.
\]

由 f 的非负偶次展开，二阶导数在绝对值增大时不降。代入 \(Y=Y'+(o/v)X\)，取线性项及交叉项系数绝对值后求凹二次型无约束极大。对 \(|t|\ge .5\) 另用 \(f(t)\le f(1)(Y+o)^2/T_0^2\)，分别在 \(\pm(Y+o)\ge .5(X+v)\) 两半平面上求极大。设二次负矩阵的相反数为 M，中心为 z，限制 \(a^Tz\ge b\)，则无约束极大减去 \((b-a^Tz)_+^2/(a^TM^{-1}a)\)。所有二次矩阵对角元及行列式须超过 .001。每个快速上包不适用时用全域上包，组合为 \(\min(U_1,\max(U_{.5},U_{\rm outer}))\)。

快速上包达到全域价或 .00055 时，用 250 格覆盖 [.94,2.5]，只需 \(C_0\)。其外以 \(C_0(e)\le e-1-\log 2.5\) 和全域的线性支撑。最后取各区域上包最大值，再与全域上包取小并截负为零。[C 程序](project.c) 的实现使用上述全域及式 (5)，[独立核查](independent.py) 枚举所有折点和盒共轭的全部活跃边。

## 五　数量、条件与复算

按 [冻结文件](freeze.md) 取辅助高斯 K+2 和 \(W=\exp(\int X^2/2-\int X^4/24)\)。\(W\le e^{1.5}, WR_\sigma\le6.2\)，若试探绝对值截至 8，\(WU_{\rm all}\le60.233989552\)。价格截至 61 后，以十范界为超额另付 .000003475966330。用 \(h=.95/61\) 及理想独立的截后价格 \(V_i\)，

\[
 \Pr\!\left\{EV>\frac{7.72-\sum_i\log(1-hV_i)}{2^{24} h}\right\}
 \le e^{-7.72}<.00045 .
\]

这由独立乘积的一阶矩和 Markov 得到。分母继续保守取 1.273。未动 053、283 或任一旧统计行。

|量|上端或诊断值|
|---|---:|
|256 块下整和|−593233475278532|
|未截最大诊断值|.00705705401|
|截幅命中|0|
|截后期望上端|.000124592685549|
|静态 \(E_\pi U\)|.000128068651878|
|\(\tau{\cal T}\)|.000185866554079|
|同场保护|.000003298912248|
|后 16 步动态|.000262754|
|\(D_v\)|.000777575452182|

[报价](price.json) 和 [原始块](raw/) 可直接复查。形式积分四个 CPU 工作者，从 17:40:14 至 17:45:56，墙时 341.70 秒，工作进程分块 CPU 时间 1307.33 秒。每点两项主要成本为计算旧静态试探、按密度单元枚举有限个 t 段，最坏单点分段次数按 \(O((38+250)(n_t+2 n_b))\) 增长，未计常数因子。此成本不能用于推算新增模式或更多帧下的全相机边缘积分复杂度。

在本目录运行

    python -B -X utf8 price.py
    python -B -X utf8 independent.py
    python -B -X utf8 formal.py audit

最后一行冷复算原始块 0、119、255，完整下整行指纹和所有块摘要均与存档相同。[逐点核查](independent.txt) 独立比较 288 个静态点，263 个粗格分支价格匹配到 \(3.5\,10^{-17}\)，其余点还包括高区细格，逐项核查粗格未超过报告值。另核对 442368 组任意真实密度和盒共轭。完整重跑在无 raw 块的独立副本执行 [冻结命令](freeze.md)。已有块仅跳过，禁止将断点续跑当成全量复算。

抽样风险只新增单侧 .00045，仍要求旧上游事件、理想点及逐项浮点保护成立。截断含试探到真核、价格尾及两种方向对数尾，正核删失另列。初态严格按被动 Gibbs 后接 48 步真核处理，无主动稳态外推。时间步 .001 是冻结实验定义，未界连续时间误差。旧动态和方向尾均沿用，故即令制备端费用为零，这一上包仍至少报告 \(3.266\cdot.000262754/(1-e^{-1.37})+.00007526458\)。这是方法可达分辨率的限制，不能作为真实 KL 的下界。
