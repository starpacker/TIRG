# 修正主动场与频率预算的独立复核

真实三维有限盒的连续稳态密度满足
\(\sigma=\|\rho-1\|_{2,\gamma}\le .709455662369069\) 和
\(\mathcal E=\gamma|\nabla\rho|^2\le69.599136508924938\)。
这里的量是密度误差与能量，未给五帧读出均值或方向 KL 定号。

## 主动场的两笔修正

记 \(K=-\Delta_s,\ G=|\nabla_s X|^2,\ U=X-z,\ Y=X-\beta,\ \beta=.824\)。
沿用[旧二次场定义](../density_sos/PROOF.md)，新 Gram 给以 U 为输入的实场 \(A(U)\)，
\(A_0=0\)，\(\|A(U)\|^2\le35\int U^2G\)，满足
\[
 \int(KX)A(U)=\int(KX)(G-4U^2)
             =\int(KX)G-8\int U G .
\]
这里 \(KX=KU\)。在原 Gram 块构造中，活跃动量 k 的一对 \((0,k)\) 的系数为
\(-4\)，成序后 \(A_k\) 的这部分恰为 \(-8U_0 X_k\)。其余配对不会在求同指标偏导时出现。
对 \(r=m+\kappa,\ T=\mathrm{tr}\,K(K+r)^{-1}\)，因此
\[
 \operatorname{div}\{K(K+r)^{-1}A(U)\}=-8U_0 T,\qquad
 \delta_r\{K(K+r)^{-1}A(U)\}
 =\int(KX)G-8\int U(G-T).
\]
\(U_0=\int U\) 是场零模。乘以 \(e=.02\) 后从原 \(\delta_m D\) 中减去此项，
故[场证书](../density_compensate/field.py)的独立项加 \(-8eT U\)，G 系数加 \(8e U\)。
若仍取旧的无散度式，负的常数项会缺失。

[fields.py](fields.py) 对每个未归一动量块先消去最后的增广坐标，再逆序作有理 Schur 补。
矩阵正定，522 个主元全正。三次、四次的有理恒等式按各单项式的群轨道验证。
具体对每个动量词排列槽，取三个坐标列各自与其相反数中字典序较小者，再排序三列，取所有排列的最小值。
这正好商去槽重排、翻轴和换轴。投影多项式在立方群下不变，故同轨系数相等，只需核对轨道系数和。
这和逐立方操作展开的[原复核](../density_compensate/gram_verify.py)计算顺序不同。
以全组有序配对计重后，53 个三次轨道和 781 个四次轨道全为零，覆盖 829 个合动量。

## 连续场计价

参数和分段函数沿用[场证书](../density_compensate/candidate.json)。
频移、二次型 Cauchy 与弱导数分部同[旧推导](../density_gauge/PROOF.md)，用上节的有迹向量替换旧向量。
9 个壳逐壳通过矩阵条件。对每个开段，用 \(0,1,2,3,4\) 五点求局部坐标下的多项式值，
以 Newton 前差精确恢复普通幂，再转 Bernstein，外推点只用于代数插值。
同时核对二次型的 Jensen 上界以及精确四次多项式。写 \(W=D_*/\lambda\)，
系数为 \(f_j+T\Phi(v_j)\)，令 \(l=((2-\lambda)I_*-f_j)/T\)。
直接检查 \(1-4Wv_j>0\) 且 \(2Wl\ge1\) 或 \(l-Wl^2\ge v_j\)，即
\(\Phi(v_j)=(1-\sqrt{1-4Wv_j})/(2W)\le l\)。
280 格的 1400 个控制点全通过，外侧两个半轴的幂系数单独检查，见[回执](fields.json)。

因此用同一相对密度尾性与弱分部，任意容许实 f 均有
\[
 Q(f,f)=\gamma[f(b+\eta H-V)f]\ge0,\qquad
 \eta=.632310375,\quad b=43.278024329371240\ge(1-\eta)I_*,
 \quad I_*=117.702598569027441 .
\]
这里 b 是势能常数，与场证书中用于优化辅助二次型的同名参数无关。

## 频率 144 的能量和联合预算

[score.py](score.py) 采用原[带标记的三、四顶点有理图和](../density_resolve/blocks.json)及
[频率 144 的已证谱消元](../density_high/REPORT.md)。核对低频维数、矩阵摘要、整数误差行和及阈值，
没有重做八百多亿次内积。二点图从全动量词的对和直接复算，阶 1 至 4 的词数为 1、123、7009、599011。
三点逐对检查乘积法则。按[试探系数](../density_compensate/test.json)直接构造
\(P=(b+\eta H-V)g+L\psi\) 的标量矩，独立于原矩阵拼接程序。
令 \(a=\gamma P,\ d=Q(g,g),\ p^2=\gamma(P-a)^2\)。
由 \(\mu L\psi=0\)、Q 上 Cauchy 和 \(\mathcal E=\gamma V\rho^2\) 可得
\[
 (a-p\sigma)_+^2/d\le b(1+\sigma^2)-(1-\eta)\mathcal E
 \le b C-\ell\mathcal E,\qquad \ell=1-\eta-b/R>0 ,
 \quad C=1.02,\ R=144.
\]
在右端非负处，
\(a>\sqrt{d(bC-\ell\mathcal E)}+p\sqrt{C-1+\mathcal E/R}\)
则该能量不允许。右端作为两项根的和未必全域单调，但它关于能量凹，且在 0 处大于 a，
所以允许区间只有一段。程序由有理开方上包直接找到右端截点外侧，取
\(s_*=\sqrt{C-1+\mathcal E_*/R}\) 的有理上端，核对 \(p s_*<a\)。

记 \(J=\mathcal E-R\sigma^2+R(C-1)\)。逐个非负 k 对
\[
 \frac{1+k}{1-\eta}\left(b(1+s^2)-\frac{(a-p s)^2}{d}\right)
 -R s^2 +R(C-1)
\]
在 \([0,s_*]\) 配方取最大，即得到 \(J+k\mathcal E\) 的上端。
p 使用上包且平方项内仍为正，所以方向正确。[回执](score.json)的 26 个价格与原证书逐位相符。
没有统计抽样、时间步长、初态或确认集操作。该复核不变更 Phase 03 任何验收条件。

~~~powershell
python -B -X utf8 goal03_dynamic/density_compensate_check/fields.py
python -B -X utf8 goal03_dynamic/density_compensate_check/score.py
~~~
