# 时间方向后验的曲率余项

在原三维有限盒的连续稳态中，同向与倒放实验只有等先验后验远离零时才需要在四倍 JS 散度之外多付显著的方向 KL。对原 A、B 两个相机，经过完整五帧时长 \(T=.016\)，本节得到
\[
 D_{\rm cam}\le 4\,{\rm JS}_{\rm vis}+.000552714274449253\ {\rm nat}.
\]
vis 指连续无噪观测同三对 Fourier 模。也可把右侧换为四倍五帧相机 JS 加同一余项。尚须另证 JS 自身的上端。仅用连续稳态输入，不涉及启动、时间步、临界指数或重开。下述数值保留上游输入条件，不增加轨迹、经验高斯点或风险。

## 1　等先验曲率

对任意正反两律 \(P_\pm\)，令 \(\varepsilon=\pm1\) 等先验，\(x=E(\varepsilon\mid\text{数据})\)。若以 \(p,q\) 表示两律在同一支配测度下的密度，则 \(x=(p-q)/(p+q)\)。在混合律下，
\[
 f(x)=2x\operatorname{atanh}x,\qquad
 j(x)=x\operatorname{atanh}x+\tfrac12\log(1-x^2)
\]
的期望分别为双向 KL 的平均及等权 JS。稳态反转是对合，冻结相机噪声独立且在帧反转下不变，故两个 KL 相等。\(f''=4/(1-x^2)^2,\ j''=1/(1-x^2)\)。对 \(0\le a<1\) 取 \(F_a(0)=F_a'(0)=0\) 及
\[
 F_a''=\frac{4(x^2-a)_+}{(1-a)(1-x^2)^2}.
\]
于是 \(f\le4j/(1-a)+F_a\)。取 \(a=0\) 时处处等号。后验在投影及加独立噪声时取条件均值，故两个凸费用可分别比较，只有 \(F_0\) 需要提到全路径。

## 2　由后验回到同刻

全场两律从同一真实 \(\mu\) 出发，漂移 \(B\) 与 \(B-2v\)，扩散系数 \(\sqrt2 I\)，\(v=B-\nabla\log\mu\)，记 \(V=|v|^2\)。写 \(x_t\) 为前缀 \([0,t]\) 的后验。混合律下创新方差是 \(2I\,dt\)，局部似然公式给
\[
 d[x]_t=\tfrac12(1-x_t^2)^2 V(X_t)\,dt,\qquad
 E F_0(x_T)\le\int_0^T E[x_t^2 V(X_t)]\,dt .
\]
例如用对数似然比的半数 \(y\) 表示 \(x=\tanh y\)，\(dy\) 的鞅项为 \(v\cdot dW/\sqrt2\)。可先限制场半径、\(|y|\) 及累积能量。两扩散在每个紧集上光滑且局部等价，原正反平稳路径在有限时段几乎处处有界。故去截止时无剩余奇异质量。\(x\) 是有界鞅，能量均值 \(T\mu V<\infty\)，对 \(F_0\ge0\) 用 Fatou 即给上式。

给定当前 \(X_t=X\)，两律当前边缘都为 \(\mu\)，先验仍为一半。把前缀倒放，条件实验恰为从 X 出发、两漂移互换的前向实验。交换符号不改后验平方。对该实验再用后验鞅的等距公式，有
\[
 E(x_t^2\mid X_t=X)\le
 \tfrac14\int_0^t (P_s^++P_s^-) V(X)\,ds .
\]
定义 \(h(X)=T^{-1}\int_0^T E(x_t^2\mid X_t=X)\,dt\)，
\(P=T^{-2}\int_0^T(T-s)(P_s^++P_s^-)\,ds\)，\(c=T/4\)。
P 保持常数、保持 \(\mu\) 且自伴。于是 \(0\le h\le\min(1,cPV)\)。
取 \(l=\min(V,1/c)\)。对 P 耦合的 \(X,X'\)，\((l(X)-l(X'))(V(X)-V(X'))\ge0\)，故 \(\mu l PV\le \mu l V\)。结合 \(V-l\ge0\) 得
\[
 T^{-1}E F_0(x_T)\le\mu Vh
 \le\mu(V-l)+c\mu lV
 =\mu\phi_c(V),\qquad
 \phi_c(z)=\begin{cases}cz^2&z\le1/c,\\2z-1/c&z>1/c.\end{cases}
\]
右侧只要求 \(\mu V\) 有限，未要求真实速度具有四阶矩。

## 3　显式流的四次中心矩

按[高斯二形式](../hodge_force/PROOF.md)，\(v=U+T_{\rm rem}\)，\(Z=|U|^2\)。记 \(m=\gamma Z\)，\(q_i=2.974+K_i\)，\(K_i=9|i|^2\)。U 在中心白化有序 Fourier 坐标中的二阶 Wick 核为
\[
 b_{ij}=\frac{(K_i-K_{i+j})q_i+(K_j-K_{i+j})q_j}
 {50(q_i+q_j+q_{i+j})\sqrt{q_i q_j}},
\]
仅在 i、j、i+j 都在原球时保留。下标取负等于共轭。
\(m=2\sum b_{ij}^2\)。\(Z-m\) 的二、四阶有序实核在总动量为零时依次为
\[
 A_{i,-i}=4\sum_j b_{ij}^2,\qquad
 C_{ijkl}=(b_{ij}b_{kl}+b_{ik}b_{jl}+b_{il}b_{jk})/3 .
\]
将 d 阶核平方按首 r 腿合动量 p 分箱为 \(B_{d,r}(p)\)。对四个带标签顶点，\(d_i=2,4\)，边重数 \(n_{ij}\) 对顶点 i 的和为 \(d_i\)，配对次数为 \(\prod_i d_i!/\prod_{i<j} n_{ij}!\)。先选一组完美匹配，在配对 \(i,j\) 上收缩 \(r=n_{ij}\) 条边。总动量固定使展开矩阵按 p 分块，收缩后 HS 范平方至多 \(\sum_p B_{d_i,r}(p)B_{d_j,r}(-p)\)。另一对同理。剩余外腿全为两收缩核的内积，按 Cauchy 取两对范乘积。每图取三种完美匹配的较小上包。动量反号和取补槽均保持分箱质量。

[flux.py](flux.py) 中 \(10^{10} b_{ij}\) 向远离零的整数取整。二阶核非负。四阶核先按近似整数保留三项相对符号，再对每个乘积 \(ab\) 增加 \(|a|+|b|\) 的整数误差界，因为两输入绝对值只可能比上整值小。平方、分箱、图计数均用整数或分数。平方根以 \(10^{-24}\) 向上舍入。得到[回执](flux.json)
\[
 m\le1.054841076764200501,\quad
 \gamma(Z-m)^2\le .140932608095192261,\quad
 \gamma(Z-m)^4\le .196790377452179636 .
\]
取[密度标准差](../density_mark_center/mass_checked.json) \(\sigma\le.4251917227372341\)，由 \(\mu=r\gamma\)
\[
 \mu(Z-m)^2\le\gamma(Z-m)^2+\sigma\sqrt{\gamma(Z-m)^4}
 \le .329552169573306159 .
\]
同一密度及[梯度残差球](../density_multiplier_t/PROOF.md)给
\(\mu |T_{\rm rem}|^2\le\gamma |g|^2+\sigma\sqrt{\mathrm{Var}_\gamma |g|^2}\le.006197239411333028\)，其中 \(g=\iota_{D-U}H\)。

## 4　尾部上包与复算

\(\phi_c(z)=\max_{0\le u\le1}(2uz-u^2/c)\)。对 \(\lambda=3.4\)，先在 \(T_{\rm rem}\) 上配平方得
\[
 2uV\le\lambda |T_{\rm rem}|^2 + A(u)Z,\qquad
 A(u)=2\lambda u/(\lambda-2u).
\]
再取 \(d=.0245,\ C_0=.0054\)，则
\[
 A(u)Z-u^2/c\le d(Z-m)^2+
 A(u)m+A(u)^2/(4d)-u^2/c\le d(Z-m)^2+C_0.
\]
最后一步用 \(m\) 的上端，乘正数 \((\lambda-2u)^2\) 后成为四次多项式非负。[tail.py](tail.py) 在 2048 个等分子区间把幂基精确转为四阶 Bernstein 系数，全部大于 .00044756。得到[尾费](tail.json)。由[旧价](../density_stationary/checked.json)，若 \(4{\rm JS}_{\rm vis}/T\) 低于 .25209 或 .25066，分别可改进 A 或 B 的旧上端。这只是价格交叉位置。

从仓库根按顺序运行，默认只读取并比对已存回执。

~~~powershell
python -B -X utf8 goal03_dynamic/density_prefix/flux.py
python -B -X utf8 goal03_dynamic/density_prefix/tail.py
~~~
