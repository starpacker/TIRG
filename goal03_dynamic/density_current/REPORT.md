# 把非平衡旋转流保留在真实密度梯度内

**在原三维稳态中，时间反向标记所需的密度梯度和显式流能放进同一平方，此前分开付款的上端 2.000103 降到 1.437100。** 计入剩余速度后，曝光内至少五个普通均匀槽的非同时价从 3.369162 降到 1.917987。以下相机费用均以 \(10^6E O_\Sigma/h^2\) 表示，\(h=.004\)。这是部分历史的稳态约束。

## 1　真实反向标记的平移

采用[原漂移、尾性与实 Fourier 约定](../density_gauge/PROOF.md)。设 \(\mu=r\gamma\)，\(Y=X-.824e_0\)，\(q_i=K_i+m,\ m=2.974\)，\(K_i=9|i|^2\)。写 \(e=.02,\ D=B+qY,\ V=\delta_\gamma D/2\)，其中 \(\delta_\gamma\) 为梯度在 \(\gamma\) 下的伴随。将真实概率流速度分成 \(v=U+T\)。对非零输出
\[
 U_i=e\sum_{a+b=i}u_i(a,b)Y_aY_b,\qquad
 u_i(a,b)=\frac{(K_a-K_i)q_a+(K_b-K_i)q_b}{q_i+q_a+q_b}.
\]
所有标记都是非零动量。由 \(rD^-=\nabla r-rU-rT\)，令
\[
 N(f)=\sum_i\xi_i\|\partial_i f-U_i f\|_{2,\gamma}^2,\quad
 \xi_i=4K_i/q_i^2,\quad \delta_i=w\xi_i,\qquad w=.9.
\]
实坐标求和等于共轭 Fourier 坐标模平方之和，零频权为零。下面的估计只对试函数分部，不对多时刻乘积求导。

## 2　把附加四次项同时放进平方和证书

记 \(G=|\nabla_{\rm space}X|^2,\ \lambda=1.36522958,\ L_*=2.68793304\)。这里 \(L_*\) 为辅助二次型参数。取新的实二次向量 A，使
\[
 \langle KY,A\rangle=\langle KY,G\rangle-\sum_i q_i\delta_i Y_{-i} U_i/e,
 \qquad
 \|A\|^2+\frac{\lambda}{L_*}\sum_i\delta_i|U_i/e|^2\le33\int Y^2G. \tag{1}
\]
A 只用于分部。构造沿用[动量矩阵](../density_sos/PROOF.md)的记号 \(T_*=30,H_k,a_k,z_k\)，以 Y 代入。取 \(A_k=T_* a_k^\top z_k\) 对所有映到相同输出的群元平均。对每个非零球内输出 k，三次系数约束的目标从 \(G_k/T_*\) 改为
\((G_k-q_k\delta_k U_k/(eK_k))/T_*\)。
四次系数目标在原 \(33K_k{\bf1}{\bf1}^\top/(4T_*^2)\) 上减
\(\lambda\delta_k u_k u_k^\top/(L_*T_*^2)\)。球外与零输出不变。对称化和 Schur 补给 (1)。[有理复核](audit.py)直接展开全部 48 个群元，1177 个三次词和 25490 个四次词余量逐个为零。对每个 d 阶增广矩阵 M，用整数消元核验
\(\lfloor10^{18} M\rfloor-dI\succ0\)。逐元取整差的行和不大于 d，故 M 正定。522 个主元均为正。[提议](fit.py)用浮点求初值，验证只读[有理矩阵](gram.json)。

特别保留 \(Y_0Y_i\) 系数。上述 122 个零腿项另查，故取实迹有
\[
 K_i e\,\partial_i A_i=-q_i\delta_i\partial_i U_i,\qquad
 \partial_i U_i=-2em K_iY_0/(2q_i+m)
\]
在各壳求和的意义下成立。可在复化基中取同指标导数算迹。此处零腿项不再自动为零。

## 3　全场形式不等式

展开目标并用高斯分部可得
\[
 2\gamma[Vf^2]+wN(f)=
 \gamma\left[f^2\left(\delta_\gamma(D-\delta U)+\sum_i\delta_i|U_i|^2\right)\right]
          +\sum_i\delta_i\gamma|\partial_i f|^2.
\]
在[逐壳移频](../density_multiply/PROOF.md)中改用
\(t_i=\lfloor10^{32}\sqrt{1-\delta_i/\lambda}\rfloor/10^{32}\)。
逐壳核验 \(\delta_i\le\lambda(1-t_i^2)\le\delta_i/\rho\)，\(\rho=1-10^{-17}\)。故导数总系数至多 \(\lambda\)，附加 \(\int G\) 的系数取 \(w/\rho\)。

取 \(\kappa=3.14920599,\ r_0=m+\kappa\)，以 (1) 的 A 代原主动试向量。试向量的三次项恰消去 \(\delta_\gamma(D-\delta U)\) 中的两个动量加权收缩。原[壳上二次型](../density_gauge/PROOF.md)对主动分量的平方给 \(L_*e^2\|A\|^2/\lambda\)，与新添的 \(\sum_i\delta_i|U_i|^2\) 一起用 (1) 支付，局部上端为 \(33L_*e^2\int Y^2 G/\lambda\)。剩下的迹必须加到标量多项式中，等于
\[
 (x-.824)\sum_i\delta_i\left(1-\frac{t_iq_i}{K_i+r_0}\right)
              \frac{-2emK_i}{2q_i+m}
\]
的空间平均。其余系数、壳乘子、分段弱导数与半轴验证按原移频公式。[form.py](form.py)用有理数在 300 格、1500 个 Bernstein 系数及两条无穷尾核对
\[
 2\gamma[Vf^2]+wN(f)\le\lambda\gamma|\nabla f|^2+B_*\gamma f^2,\qquad
 B_*\le89.073975390287083.
\]

## 4　真实稳态与相机界

以[原 144 频率证书](../density_high/REPORT.md)和[十个试探方向](../density_resolve/PROOF.md)取 \(g=1+u\)。按[移频式 (4)](../density_multiply/PROOF.md)将 \(f=r-\alpha g\) 代入上式，取 \(\Delta=B_*/2-b\)，此处 w 直接使用，无需乘 \(\rho\)。在允许的全部 \(\sigma\) 上取二次式最大值，\(\alpha=.94\) 给
\(wN(r-\alpha g)/2\le4.651760885549763\)。

为控制 \(N(g)\)，令 \(g_k\) 为第 k 阶 Wick 投影。乘以二阶 \(U_i\) 后，收缩 j 条边落到 \(t=k+2-2j\) 阶。对称化不增加二范数，收缩范用两核范数乘积上包，得到
\[
 \|\Pi_t(U_i g)\|_2\le\|U_i\|_2\sum_{k,j:k+2-2j=t}
 \binom{k}{j}\binom{2}{j}j!\sqrt{\frac{t!}{2k!}}\ \|g_k\|_2 .
\]
按 t 正交求和，另以 \((\max_i\xi_i)\gamma|\nabla u|^2\) 控制纯导数。直接求和给 \(\sum\xi_i\gamma|U_i|^2<.131191\) 和 \(\sqrt{N(g)}\le.503983039910805\)。于是
\[
 N(r)\le13.608004639969373,\quad
 \left|\sum_i \gamma[(\partial_i r-rU_i)F_i]\right|
 \le\sqrt{N(r)\sum_{i=a,c,d}\frac{\|F_i\|_2^2}{n_i\xi_i}}
 \le1.437099858569550 .
\]
壳内各 Fourier 模均方相同，\(n_i=6,24,12\)。\(F_i\) 已按原重复位置和全部相同历史合并。[剩余速度球的证明](../density_multiplier_t/PROOF.md)独立处理 \(rT\)，保留球心，两个上端为 .342446 和 .138442。[定价](price.json)使用未舍入的分项。

## 5　同一覆盖下的对照

仅替换[上一账本](../density_peak/REPORT.md)非同时项。含对应末端的四类历史为 [−2.807498,2.762978]。[四行部分下端](account.json)依次为 359 下 .199117、72 下 2.710729、135 下 1.215508、151 下 .815765。后三行仍须额外风险事件。本次只计此前 783 个非常数同刻项、常数和含至少五个均匀槽的曝光内历史。更高次同刻与其余历史尚可改变符号。

没有新增抽样。未消除未计截断、离散初态和时间步误差，原 KL 区间、Phase 03 关闭状态与 Gate D 均未改变。在仓库根执行 python -B -X utf8 goal03_dynamic/density_current/verify.py --full。
