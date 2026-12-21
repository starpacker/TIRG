# 同刻模态流能否直接传到原帧距

单腿 c 的正同刻流即使有 \(2\,10^{-6}\) 的下界，也不足以靠分别取范证明原帧距下的定号。对同一读出在任意多个正时距上加权，下面限定的一类谱范价格仍至少需要 \(10.6355\,10^{-6}\)。这是对估价方法的限制。真实相关的符号尚可因不同方向的传播相消而保留。此处不替换原 Σ 验收读出。

## 1　端点和方向

取原三维连续稳态，\(h=1/250,\ q_k=2.974+9|k|^2\)，\(P_t=e^{tL}\)。令
\[
 H(t)=\Re\mu(gP_t f-fP_t g),\qquad
 F=(L+\alpha)f,\quad G=(L+\beta)g.
\]
乘积取双线性配对。上标减号表示把 L 换成平稳逆生成元 \(L^-=L-2v\cdot\nabla\)。采用原静态源的定向。

* c 用 \(a=(1,0,0),\ c=(1,2,0),\ d=(-1,-1,0)\)，\(f=X_c,\ g=X_a X_d^2,\ \alpha=q_c,\ \beta=q_a+2q_d\)。四腿和为零，无相反动量。
* ij 用 \(f=|X_j|^2-1/q_j,\ g=|X_i|^2-1/q_i,\ \alpha=2q_j,\ \beta=2q_i\)。\(e=(2,1,0)\) 仅在 B 中。不同模的交叉功率差与单模首末功率均值差不同。独立圆噪声在功率上增加的常数在平稳反向差中相消。c 的重复同向 d 腿也无噪声自配。

两种情形均有 \(\nabla f\cdot\nabla g=0\)，故 \(\mu gLf=-\mu fLg\)。记 \(J_c=\Re\mu gLf,\ J_{ij}=2\Re\mu gLf\)，分别与 [单腿](../density_phase_current/phase_input.py) 和 [功率](../density_power_current/static.py) 一致。令 m 依次为 2、1，则 \(H'(0)=mJ\)。逐项消去共同 OU 项得到
\[
 J=\frac{2}{m(\alpha+\beta)}\Re\mu(\beta gF-\alpha fG).
\]
[verify.py](verify.py) 直接逐词构造此式并核对上述程序。两类 J 的倍数不同。

## 2　精确传递和带符号接口

对第一项先把 \(\partial_t+\alpha\) 作用于 f，再将 \(\partial_t+\beta\) 移到逆端点 g。另一项相反。于是
\[
 H(t)=mJ K(t)+\int_0^t K(t-s)C(s)\,ds,\qquad
 C(s)=\Re\mu(G^- P_s F-F^-P_s G),\quad
 K(t)=\frac{e^{-\alpha t}-e^{-\beta t}}{\beta-\alpha}.
\]
K 在正时距上为正，负时距置零。这是 \((\partial_t+\alpha)(\partial_t+\beta)H=C\) 的初值解。多项式在平稳正向半群可由 Itô 式逐次微分。逆端点只需 \(L^{4/3}\) 强导数，由逆过程 Itô、\(\mu |v|^2<\infty\) 和全阶场矩得到，再与 \(L^4\) 前向项配对。无须假设带场权重的速度二矩。

若要保留相消，令 \(R_s\) 为比较 OU，\(D=B+Q(X-.824e_0)\)，
\(\widehat A_t=\int_0^t K(t-s)R_s A\,ds\)。Duhamel 给出更直接的静态接口
\[
\begin{split}
 H(t)={}&mJK(t)+\Re\mu\{g(L+\beta)\widehat F_t-f(L+\alpha)\widehat G_t\}\\
 &+\Re\int_{u,w\ge0,\ u+w\le t} K(t-u-w)
 \mu\{G^-P_u(D\cdot\nabla R_w F)-F^-P_u(D\cdot\nabla R_w G)\}\,du\,dw .
\end{split}
\]
同刻源至多八阶，两项须保留相对符号。最后一行仍是原真实传播。该式给进一步定价的接口，本文未证明它能关闭余项。

## 3　一次取范的预算

用 [Hodge](../hodge_force/PROOF.md) 中 \(v=U+T\)。记 \(D^+=D,\ D^0=D-2U\)，\(F_+,G_+=F,G\)，\(F_0,G_0\) 把各上式中 D 换为 \(D^0\)。于是 \(G^-=G_0-2T\cdot\nabla g\)。先按两乘积分别取范，主费为
\[
 B_0=\|G_0\|_{2,\mu}\|F_+\|_{2,\mu}+\|F_0\|_{2,\mu}\|G_+\|_{2,\mu}.
\]
[transfer.py](transfer.py) 以[单模四阶矩](../density_history_filter/moments.json)给 \(d_k^\nu\) 上端，分别为 \(D^+,D^0\) 的四范。将 f、g 的非恒定词记 X、Y，删某一槽 k 后余词记 R。用
\(\|F_\nu\|_2\le\sum_{k\in X}d_k^\nu\|X_R\|_4\)，单腿另按 \(\gamma |D_k^\nu|^2+\sigma\operatorname{sd}_\gamma |D_k^\nu|^2\) 估二矩。余词的 p 范同样由 \(\gamma |X_R|^p+\sigma\operatorname{sd}_\gamma |X_R|^p\) 和复高斯阶乘矩得出。这里 \(\sigma=.4251917227372341\)。

余速项枚举 \((W,Z)=(Y,X),(X,Y)\)，每个 \(k\in W,j\in Z\) 贡献
\(d_j^+\|X_{W\setminus k}\|_8\|X_{Z\setminus j}\|_8\) 至 k 所在壳的和 \(w_i\)。若一个余词为空，另一个仅需四范。由平稳路径 Hölder 和壳对称，总余速费至多
\(2\tau(\sum_i w_i^2/n_i)^{1/2}\)，其中 \(n_i=6,12,24\)，[余速](../density_prefix/tail.json) \(\tau^2=.006197239411333028\)。结果见[回执](checked.json)。c 的主费 .142227、余速费 .010986，均大于 \(J_c=2\,10^{-6}\) 所允许的 \(2J_c K(h)/\int_0^hK=.00186650\)。

为避免只凭一条粗上界判断，以下限定为把两项分别取范、各范上端至少为相应 \(\gamma\) 二范的估价族。记相应两乘积之和为 \(B_\gamma\)。这是**该族费用的下限**，并非真实余项的下限。只收 \(B_\gamma\) 且余速免费时，c 仍需 \(J_c\) 超过 22.59 微量。相比之下，拿 \(\gamma(G_0 R_s F_+ - F_0 R_s G_+)\) 作有符号诊断，以 \(K(h-s)\) 加权的均值仅 +.000620437。该诊断不含真实平稳律、余速和非线性传播的差额。程序用有理 Wick 词和指数在二单形上的 21、22 阶 Taylor 包围计算。

## 4　改变时距权仍有的限制

在任何 \(t_\ell\ge h\) 上取实权。记
\[
 u(s)=1_{s\ge0}\sum_\ell w_\ell K(t_\ell-s).
\]
首项为 \(mJu(0)\)，若 \(u(0)=0\) 则失去这一阶信号。令 \(a=h\min(\alpha,\beta), b=h\max(\alpha,\beta)\)。在 \(0\le x\le1\) 上必有
\[
 u(hx)=u(0)e^{ax}+z\,\frac{e^{bx}-e^{ax}}{b-a}
\]
且只剩一个自由斜率 z。先看绝对积分价格。除以 \(u(0)e^{ax}\) 后，若斜率为负，曲线可写成 \(1-\chi(x)/\chi(x_*)\)，其中 \(\chi(x)=(e^{(b-a)x}-1)/(b-a)\) 且 \(x_*>0\)。凸性给绝对值至少为 \(|1-x/x_*|\)，后者积分最小为 \(\sqrt2-1\)。非负斜率时直接成立。因此 \(\|u\|_1\ge(\sqrt2-1)h|u(0)|\)。

即便利用平稳路径的双边时间平移酉群，按每个乘积单独 Cauchy，并把 \(\|u\|_1\) 换成 \(\sup_\omega|\widehat u(\omega)|\)，仍有独立下限。用傅里叶约定 \(\widehat u(\omega)=\int e^{-i\omega s}u(s)ds\)。取首格函数 \(x(s)=(1-3s/(2h))1_{0\le s\le h}\)。Plancherel 给
\[
 \|\widehat u\|_\infty\ge \|u*x\|_2/\|x\|_2
 \ge 2h|u(0)|\left(\int_0^1 A^2-
 \frac{(\int_0^1 AB)^2}{\int_0^1 B^2}\right)^{1/2}.
\]
此处 A、B 分别是 \(e^{at}\)、\((e^{bt}-e^{at})/(b-a)\) 与 \(1-3t/2\) 在单位格从 0 到 t 的因果卷积。最后一步只保留首格输出并对 z 配平方。对幂 \(t^j/j!\)，卷积为 \(t^{j+1}/(j+1)!-3t^{j+2}/(2(j+2)!)\)，整格非负。故以 18 阶部分和给两平方积分下端。由 \(0<a<b<.4\)，未卷积输入的尾均小于 \(\epsilon=2(.4)^{18}/18!\)，全函数幅值至多 2，故交叉积分对部分和另加 \(4\epsilon\) 取上端。[spectral.py](spectral.py) 用幂基和逐项积分两路有理复核。另有 \(\|\widehat u\|_\infty\ge h|u(0)|/10\) 的较弱检查，直接由本表中各首格系数超过 .1 得出。

|方向| \(B_\gamma\) 下端|只用 h 时 J 门槛|全部时距的谱系数下端|全部时距 J 门槛|六阶试算 J|
|---|---:|---:|---:|---:|---:|
|c|.02108374|22.59|.25222|10.63|6.92|
|ad|.03907314|81.68|.24736|38.66|10.96|
|ac|.01769583|38.33|.25455|18.01|3.47|
|dc|.01061778|23.30|.25712|10.92|3.33|
|ae|.01769583|38.33|.25455|18.01|5.34|

J 的三列均为 \(10^{-6}\) 单位，门槛向下取整。最后一列为[六阶 Galerkin 中心](../density_phase_current/dual.json)，没有当作严格区间。完整系数在 [spectral.json](spectral.json)。结论只限制固定 f、g 的同一标量时距滤波及指定的两乘积分离价格。它不限制共同方向的抵消、对真实谱的附加约束或更小的真实二范。没有对真实相机 KL、临界标度和 Gate D 作新判决。

从根目录依次执行，默认只核对原回执。验证脚本还对一个有理矩阵的正反递推逐阶检查两端移导恒等式。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_time/transfer.py
python -B -X utf8 goal03_dynamic/density_phase_time/spectral.py
python -B -X utf8 goal03_dynamic/density_phase_time/verify.py
~~~
