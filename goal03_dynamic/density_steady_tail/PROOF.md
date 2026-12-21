# 五帧方向后验的静态尾项

在原三维开发盒的连续稳态中，A 的五帧方向 KL 条件上端从 \(90.974\) 降至 \(89.489\) 微纳特。B 的下端是 \(50.7307\) 微纳特，区间仍重叠。即使完全免除非线性尾费，原有 \(4{\rm JS}\) 上包也达 \(78.2923\) 微纳特。后续仍需降低可见历史项。

本节只更新同一时间反演、曝光与观测的 KL 上端。用 \(T=.016,\ R\ge 4{\rm JS}_{\rm vis}/T\)。可见无噪连续路径或原有噪五帧的 R 均可使用。以下是[逐行有理证书](checked.json)的向上显示值。取四个 \(T(JR+b)\) 的最小值即可。

|后验折点|J|尾费率 b|尾费 \(Tb\) 微纳特|
|---:|---:|---:|---:|
|.36|1.046822|.000479770|7.67631|
|.38|1.054298|.000434062|6.94499|
|.40|1.062700|.000407455|6.51927|
|.44|1.082644|.000378777|6.06043|

按 .40 行未截位费，若 \(R<.00260018292308949\)，即足以使 A 上端小于当前 B 下端。这只是对手头价格的算术要求。它不改变路线图与重开条件。

## 1　从连续后验到任意可见读数

沿用[稳态时间交换](../density_tail_transport/PROOF.md)与[折点证书](../density_tail_visible/PROOF.md)。写 \(f(x)=2x\operatorname{atanh}x\)，\(j(x)=x\operatorname{atanh}x+\tfrac12\log(1-x^2)\)。等先验下，原相机正反方向的似然互为倒放，方向后验均值 x 的两个函数期望分别为单向 KL 和 JS。单位速生成元 \(L=\tfrac14(1-x^2)^2\partial_x^2\)。给定折点 a，解 \(LF=(|x|-a)_+/(1-a)\)，\(F(0)=F'(0)=0\)。以上四个 J 都已经验证 \(f\le4Jj+F\)。凸性允许将 F 投影回全场，前缀交换给出
\[
 D_{\rm cam}\le T(JR+\mu g(V)),\quad
 V=|v|^2,\quad v=B-\nabla\log\mu,\quad
 g(z)=(e^{TzL}F)(0)/T .
\]
g 凸且斜率在 [0,1] 内。这里不要求全场速度和后验独立，也未用投影流速替换全场速度。

## 2　把真实密度转移放在斜率之后

沿用[旋转项的有符号核与正交球](../density_tail_visible/PROOF.md)记号。比较律为 \(\gamma\)，真实密度 \(\rho=d\mu/d\gamma\)，\(\|\rho-1\|_2\le\sigma=.4251917227372341\)。以 \(W=|U|^2-\gamma|U|^2\)，\(m=1.054842\ge\gamma|U|^2\) 记主流。Hodge 分解给
\[
 v=U-P-X_*/2+D,\qquad
 |v|\le x+y+u+d,
 \qquad (x,y,u,d)=(\sqrt{m+W},|P|,|X_*|/2,|D|).
\]
这里 D 是正交余项。沿用[原回执 residual](../density_tail_visible/checked.json)两项 \(\mu d^2\le.000073157358,\ \mu u^3\le.000010710415\)。

对固定的 \(k,j>0,\ell>1\) 及任意斜率 \(s\in[0,1]\)，定义
\[
 B_s(W)=\sup_{y,u,d\ge0}\{s(x+y+u+d)^2-ky^4-ju^3-\ell d^2\}.
\]
先对 d 配方，再按任意正数 \(X,Y,Z\) 分裂平方。写
\((p,b,c)=\tfrac{s\ell}{\ell-s}(X+Y+Z)(1/X,1/Y,1/Z)\)，有
\[
 B_s(W)\le p(m+W)+b^2/(4k)+4c^3/(27j^2).
\]
要控制的剩余是
\[
 H(W)=1000\sup_{0\le s\le1}(B_s(W)-g^*(s)).
\]
它非负，且
\(g(V)\le ky^4+ju^3+\ell d^2+H(W)/1000\)。
旧处理预先支付平移正部三次矩。这里保留 W 至最后，直接验证一个次数六的有理多项式 Q 满足
\[
 Q(W)\ge H(W)+H(W)^2/(4\lambda),\qquad W\ge-m .
\]
于是逐点 \(\rho H\le Q+\lambda(\rho-1)^2\)。整项只用一次真实密度转移，有
\[
 \boxed{b=k\mu y^4+j\mu u^3+\ell\mu d^2+
       \{\gamma Q(W)+\lambda\sigma^2\}/1000 .}
\]
右侧各矩用上端。六阶以内的 W 矩按[完整有符号图](../density_tail_visible/network.json)与 Q 的系数符号取端。这里没有把以 \(\mu\) 为边缘的速度分布当成比较高斯分布。

[程序](cover.py)逐条核验这一不等式。对小区间两端 s，取同一个 \(z_*=125t^2\)，用原有理热核给 \(g^*(s)\ge sz_*-g(z_*)\)。因此 \(1000(B_s-g^*(s))\) 在两端各有一条 W 的仿射上界 q。由 \(B_s(W)\) 对 s 凸，区间内部的差亦有不超过两端上界最大值的估计。程序在整个半轴验证 \(Q\ge0\)，在每条 q 的非负区间另验 \(Q-q-q^2/(4\lambda)\ge0\)。这包含零斜率端点处同一个热核的正价格。

对 \(W=z+t,\ t\ge0\)，所得六次多项式先计算整数尺度的降向系数，令 \(t=\xi/(1-\xi)\)，乘以 \((1-\xi)^6\) 后按 Bernstein 系数的符号检查 \([0,1]\)。遇到混号则精确二分。对偶中 \(X,Y,Z,t\) 是提议，浮点选数后改为有理数才用于证明。程序中的参数 e 仅供选择 \(X,Y,Z\)。[异路检查](audit.py)保留未作最后仿射舍入的原分数，用 Sturm 变号数独立检验各正半轴上的正性。它仍复用了原热核与分摊试探。

## 3　全场 P 的四矩

记 \(u_n\) 为 \(\|\Pi_n |P|^2\|_{2,\gamma}\) 的上端，来自[原四点图](../density_hodge_second/checked.json)。令 M 为[向量乘 P 的分阶算子范上阵](../density_hodge_second/PROOF.md)。对 \(a_n=\|\Pi_n |P|^4\|_{2,\gamma}\) 取以下两式的逐阶最小值。
\[
 a_i\le (M^\top M u)_i,\qquad
 a_i\le\sum_{m+n-2d=i}u_m u_n\binom md\binom nd d!\sqrt{\frac{i!}{m!n!}} .
\]
第一式把标量乘以 P 得到向量，再用其伴随收缩同一向量指标。第二式直接将两个 \(|P|^2\) 相乘，按共享 d 腿的 Wick 缩并 Cauchy，再对称化。m,n 各至 8，伴随回乘要允许输出至 16 阶。保留常数秩。

用[稳态四阶试探](../density_fisher_p/PROOF.md) \(G\) 的分阶范及[距离](../density_hist_radius/REPORT.md)，
\[
 \mu |P|^4\le\sum_{i=0}^4\|G_i\|_2 a_i
      +.345526233362120686\sqrt{\sum_{i=1}^{16}a_i^2}
 \le .000386773729205393.
\]
此处 \(\gamma(\rho-G)=0\)，余项不含常数。各部分仍可分别使用同一密度约束。

## 4　复算与范围

根目录运行

~~~powershell
python -B -X utf8 goal03_dynamic/density_steady_tail/cover.py
python -B -X utf8 goal03_dynamic/density_steady_tail/audit.py
~~~

[对照](movie.json)保持 [原 JS 率](../density_hist_poisson/movie.json)不动。除既有条件证书外，未增加统计风险，未采样或读取确认集。多项式上界覆盖全半轴，不引入速度尾的积分截断。真实初态仍要求连续稳态，未处理离散启动的初态误差和时间步误差。此结论不判定三维临界指数，亦不能单独用于 Gate D。
