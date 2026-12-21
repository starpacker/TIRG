# 观测幅度加权的隐藏初态 Fisher 恒等式

在真实三维单盒连续稳态下，即使按首帧可见场的平方或四次方给高振幅片段加权，整段连续可见记录对隐藏初态的 Fisher 信息仍有可算上界。仅有这些权还不能把两端协方差的历史费用从约 .005 压到 .002。后一个数是本次费用筛查目标。五帧 KL 沿用[已核实的账本](../density_fisher_p/PROOF.md)。

## 加权恒等式

使用[原 Fisher 记号](../density_fisher_id/PROOF.md)。\(X=(Y,U)\) 为完整稳态，Y 是三个共轭对共六维无噪可见场，U 是隐藏坐标。\(H_t=Y_{[0,t]}\)，两向生成元 \(L^\pm=\Delta+B^\pm\cdot\nabla\)，可见漂移 \(B^\pm_Y=-QY+F_\pm\)。令 \(h_\pm=F_\pm-\pi F_\pm,\ \pi=E_\mu(\cdot\mid Y)\)，并定义
\[
 d_t=E_-[h_-(X_t)\mid H_t],\quad
 \Theta_t=E_+[F_+(X_t)\mid X_0,H_t]-E_+[F_+(X_t)\mid H_t].
\]
令 \(\ell_t=\log[p_+(H_t\mid X_0)/p_+(H_t\mid Y_0)]\)，\(Z_t=\nabla_{U_0}\ell_t\)，
\(I_a(t)=E_+a(X_0)\ell_t\)，\(J_a(t)=E_+a(X_0)|Z_t|^2\)。权重先取光滑紧支，再取非负多项式增长权，导数到二阶也至多多项式。对可积的有符号权 b 可线性延拓 \(I_b\)。以下等式可以交换正反方向，交换后出现的是另一个物理漂移。

第一个等式为
\[
 I_b'(t)=\tfrac14 E_+ b(X_0)|\Theta_t|^2 .
\]
这是固定初态后的创新似然比，随机积分对初态可测权均值为零。第二个等式为
\[
\boxed{
 J_a=\tfrac14\mu a|h_+|^2-I'_a+I_{L^- a}
 +\tfrac14 E_-\!\left[a(X_t)(|d_t|^2-2h_-(X_t)\cdot d_t)\right]
 -E_-\nabla_Ya(X_t)\cdot d_t . } \tag{1}
\]
对 \(a=a(Y)\)，末两项合计恰为 \(-E_-a(Y_t)|d_t|^2/4\)。对一般权重不能删掉可见导数。特别 \(a=1\) 退化为原恒等式。若 \(a=a(Y)\)，对 \(0\le t\le T\) 的积分中还有
\[
 \int_0^T (I_{L^-a}-I'_a)\,dt
 =\tfrac14\int_0^T E_+\{[(T-s)L^-a-a](X_0)|\Theta_s|^2\}\,ds ,
\]
故满足 \(L^-a\le a/T\) 的非负可见权不会增加该部分费用。

### 推导

时间反演后用反方向隐藏末态后验 \(p_t(u)\)，令 \(s_t=\nabla_U\log p_t\)，\(s_*=\nabla_U\log\mu\)，\(\eta_t=F_--\widehat F_{-,t}=h_--d_t\)。Bayes 给出 \(\ell_t=\log p_t(U_t)-\log\rho(U_t\mid Y_t)\)，\(Z_t=s_t-s_*\)，\(E_-[s_t\mid X_t]=s_*\)。此处倒放整个条件实验。第二项乘 \(a(X_t)\) 的期望与 t 无关。

对 \(\int a(Y_t,u)p_t\log p_t\,du\) 用 [隐藏滤波方程](../density_fisher_id/PROOF.md) 作 Itô 计算，\(dp_t=(L_U^-)^*p_t\,dt+p_t\eta_t^\top dB_t/\sqrt2\)，\(dY_t=\widehat B_Y^-dt+\sqrt2\,dB_t\)。隐藏坐标中分部一次，再用 \(\int p s_t\cdot\nabla_U a=-\int p\Delta_U a\) 整理对数系数。可见二次协变项是 \(p(\log p+1)\nabla_Ya\cdot\eta_t\)，其对数部分连同 \(dY\) 的条件漂移恢复完整的 \(B^-_Y\)。得到
\[
 I'_a=E_-\left[
 (\log p_t)L^-a+B^-_U\cdot\nabla_U a+
 a(B^-_U\cdot s_t-|s_t|^2)+
 \tfrac14 a|\eta_t|^2+\nabla_Y a\cdot\eta_t\right].
\]
这里 \(B^-_U\cdot\nabla_Ua\) 可等价改写为 \(L^-_Ua+\nabla_Ua\cdot s_t\)，后者在积分分部后给出前者。对数项减去 \(\log\rho\) 恰给 \(I_{L^- a}\) 及一个常数。其余除 \(-J_a\)、\(\eta_t\) 项外均为常数。减去 t=0 的同式，\(I_a'(0)=\mu a|h_+|^2/4,\ \eta_0=h_-,\ J_a(0)=0\)，得到 (1)。

### 可积性和极限

先作隐藏高斯卷积。可把平滑后验看成 \(U_t+\epsilon G\) 的条件密度，G 是独立标准高斯，卷积后的漂移和创新系数为给定该变量和历史的条件期望。先取紧支 a，对密度作上下截断得到上式的平滑版。去掉密度截断时用有限 Fisher 界、条件 Jensen 和以下对数控制。原对数似然比的任意固定阶矩在有限时间内一致有界，由创新积分的矩估计、稳态多项式矩和[真得分增长](../../research159/proof.md)得到。 \(\log\mu\) 的多项式增长由得分沿线段积分得出，\(\log\mu_Y\) 的负部可用任意有可积对数的高斯密度作比较，正部由 \(\mu_Y/\gamma_Y\) 的二范控制。故 \(\log p_t(U_t)\) 也有这些矩。卷积版本的正部用凸函数 \(z(\log_+ z)^k\) 和 Jensen，负部用与隐藏高斯密度的对数比，负尾的 k 次矩因 \(z(\log_-z)^k\) 在 \([0,1]\) 有界得到一致控制。

原未加权证明已给出隐藏后验弱分数在时空概率的二范可积性。卷积分数等于原分数在加噪隐藏坐标和历史下的投影，随噪声消失在该二范收敛，可先对有界连续测试验证再作稠密逼近。平滑对数在加噪点依概率收敛，由隐藏 Lebesgue 微分及平移连续性得出，再用上述一致矩去极限。故紧支权的积分式成立。对非负多项式增长权乘单调增大的光滑空间截断，导数项和 \(I_{L^-a}\) 用多项式矩控制，左侧用单调收敛，得到加权的时空可积性。给定初态后 \(Z_t=E_+[Z_S\mid X_0,H_t]\) 对任一足够长、加权二范有限的 S 成立，初态权不变，故 \(J_a\) 连续。其余条件投影的连续性和零点极限同原创新证明，用稳态高阶矩处理权重。这也允许在积分式中用零点右导数确定常数。

[weighted.py](weighted.py) 在原 2+3 维非可逆 Gaussian 校准中用有可见隐藏交叉的严格正权 \(a=1/5+X^\top H X\)。由正向信道 Fisher 矩阵 K，零时先验 P，倒放后验 \(R=(P^{-1}+K)^{-1}\) 及 \(N=P-R\)，有 \(J_a=(\mu a)\operatorname{tr}K\)、\(I_a=(\mu a) I+\operatorname{tr}(H_{UU}N)\)。前者源于高斯平移的分数独立初态，后者由对数行列式与两项高斯二次型取矩。用正向 Riccati 微分 \(I_a\)，右端另外解反向 Riccati 并按四阶高斯配对。两个方向各五个时长的[数值残差](weighted.json)均小于 \(10^{-60}\)，可见导数项非零。此项仅为公式校验。

## 三维真实正向费用

取 \(s=|Y|^2\)，\(a=s^m\)，\(m=1,2\)，\(q=11.974\)。以 \(A_\pm\) 表示[去纯可见再加线性项的多项式](../density_history_center/PROOF.md)。记 \(U=A_-+2OP_{\rm nl}+OQ_*\)，\(Z_*=2(T_r+P)+Q_*\)，\(G\ge\|U\|_{4,\mu}\)，\(L\ge\|OZ_*\|_2\)。G 使用三项四范之和，沿用[定向四矩](../density_fisher_p/PROOF.md)。有
\[
 Y\cdot B^-_Y\le -q s +\sqrt{s}(|U|+|OZ_*|).
\]
事实上删去 \(A_-\) 中的线性部分产生 \(-.575s\)，原漂移的一次 Wick 系数为负，P 线性系数各不超过 .003。纯可见三次项与 Y 内积为负空间四矩的六分之一再加 \(\tfrac12\sum_{\rm vis}q_i^{-1}s\)，至多 \(-s^2/6+.31s/2\)。纯可见二次部分 A 相机为零，B 相机三个无序对系数的绝对值和乘 \(2(s/6)^{3/2}\) 至多 \(.43s^{3/2}\)。用 \(.43\sqrt{s}-s/6\le1.5\cdot .43^2\) 即可吸收。所有系数从有理核核验。

记 \(V\ge\mu|h_+|^2,\ D\ge\mu|A_+|^4,\ H\ge\mu|A_+|^6\)。采用[真实二矩](../density_fisher_id/budget.json)、[四矩](../density_hist_scale/scale.json)和[高斯六顶点转移](../density_hist_increment/step.json)，后者只影响余速项。嵌套条件投影差在二范为收缩，在无穷范至多 2，故 \(\|\Theta_t\|_2^2\le V,\ \|\Theta_t\|_4^2\le2\sqrt D,\ \|\Theta_t\|_6^2\le(16H)^{1/3}\)。已知的可见漂移均在投影差中抵消。由
\[
 L^- s^m\le
 2m[(2m+4)s^{m-1}-q s^m]+
 2m s^{m-1/2}(|U|+|OZ_*|)
\]
以及 Hölder，
\[
 E_+(L^- s^m)(X_0)|\Theta_t|^2\le
 c_m V + 4m G(\mu s^{4m-2})^{1/4}\sqrt D
 +2m L(\mu s^{6m-3})^{1/6}(16H)^{1/3},
 \quad (c_1,c_2)=(12,64/q).
\]
在 \(m=1\) 时可用 \(-2qs+2\sqrt s |U|\le |U|^2/(2q)\)，把中项换为 \(G^2\sqrt D/q\)。记合计上端为 \(b_m\)。

首项 \(4a_m=\mu s^m|h_+|^2\le\sqrt{D\mu s^{2m}}\)。取 \(m=1\) 时还可用 \(4a_1\le\mu s |A_+|^2-[\mu(Y\cdot A_+)]^2\)。若 \(l\le\mu s\le u,\ v\ge\mu |A_+|^2\)，则第一项至多 \(uv+\sqrt{(D-v^2)(\mu s^2_{\rm up}-l^2)}\)，其中 \(\mu s^2_{\rm up}\) 表示 s 二矩上端。用协方差 Cauchy，替换 v 的单调性已检查。二矩由[可见低阶生成元试探](../density_hist_static/visible.py)另算，对 \(s^2\) 完整保留零、二、四次 Wick 项。更高次用 \(\mu s^n\le\gamma s^n+\sigma\sqrt{\operatorname{Var}_\gamma(\mathcal R s^n)}\)，立方平均的平方只需数一个旋转与原共轭对有哪些波矢对重合。每个独立圆高斯平方的两指数 i,j 若重合，矩相对独立时乘 \(\binom{i+j}i\)。

由 (1)，\(J_{s^m}(t)\le a_m+b_m t/4\)。[有理计算](radial.py)和[回执](prices.json)如下，数字向上显示。末列以 \(2(T-t)/T^2\) 加权平均，\(T=.016\)。

|相机|首帧权|末点上端|平均上端|三角平均上端|
|---|---|---:|---:|---:|
|A|s|.084915|.074872|.071524|
|A|s²|.092766|.077947|.073007|
|B|s|.083104|.073340|.070085|
|B|s²|.091024|.076560|.071738|

以上价格控制 \(E_+ a(Y_0)|Z_t|^2\)，没有把观测场条件下的 Fisher 当作其无条件值。若某个矩阵 \(W(X_0)\) 满足 \(\|W\|_{\rm op}^2\le c_0+c_1s+c_2s^2\) 且系数非负，则可分别套未加权及两项新价格。未证明后面筛查的高阶任意隐藏 W 满足此包络。

## 复算

在仓库根目录另起进程，默认只读。radial.json 留存最初未做旋转时的低阶试探，正式价格以 prices.json 为准。见[分支筛查](SCREEN.md)。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_fisher_loss/weighted.py
python -B -X utf8 goal03_dynamic/density_fisher_loss/radial.py
~~~

无新增抽样。谱截断及余速继承上游支出，连续稳态没有初始制备和离散步长的额外改进。该项不能外推至 .001 MH 启动。未读取确认集，不满足重开或 Gate D。
