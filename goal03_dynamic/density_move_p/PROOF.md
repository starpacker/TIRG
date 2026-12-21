# 非零动量上的高阶移动权

真实三维传播中，原先仅对二范使用的早读数移动也适用于四范和中间指数。对三条早读数，高支的浮点费用从 11.96542 降至 10.18389 微。合并此前显式回流后为 10.97577 微。此处不涉及采样或确认集，未给初态、时间步、浮点和格内积分误差的区间证书。

## 1　高阶估计

在无新增读数的段内用物理时间 t，令 \(u=P_t F\) 带动量 k，\(A=\prod_b |X_b|^{n_b}\)，\(E_A=\|Au\|_{p,\gamma}\)，\(p\ge2\)。记 \(A_{-b}\) 为移去一个因子。沿用 [移动权](../density_mark_delta/REPORT.md) 和 [带动量传播](../density_propagate/PROOF.md) 的实场坐标及势能界
\(\gamma V|v|^2\le b_0\|v\|^2+\eta\mathcal D(v)\)，\(V=\delta_\gamma D/2\)。
设
\(w=|u|^{p/2-1}u,\ R=|w|,\ a=A^{p/2},\ c=4(p-1)/p^2,\ d=c-2/p\)。
测试方程得
\[
 \frac1p\partial_t E_A^p
 \le -c\,\gamma a^2|\nabla w|^2
 -\frac4p\gamma a R\,\nabla a\cdot\nabla R
 +\frac2p\gamma V|aw|^2
 -\frac2p\gamma a R^2 D\cdot\nabla a .
\]
第一种估计只保留 \(2/p\) 的梯度系数，配方得
\(-(2/p)\mathcal D(aw)+(2/p)\gamma R^2|\nabla a|^2\)。
第二种保留全部 c，配方多出 \(d\gamma a\nabla a\cdot\nabla R^2\)。用 OU 生成元 \(L_0\) 分部，
\[
 a L_0a=|\nabla a|^2-\tfrac p2 a^2\sum_b n_b q_b,\quad
 |\nabla a|^2=\tfrac{p^2}{8}\sum_b n_b^2 A^{p-2}A_{-b}^2 .
\]
因此前两项可取
\[
 -c\mathcal D(aw)+\tfrac4{p^2}\gamma R^2|\nabla a|^2
 +(1-2/p) E_A^p\sum_b n_b q_b .
\]
各因子的梯度在不同复平面上正交，复场用 \((x+iy)/\sqrt2\)。在零点可直接对 \(a^2\) 分部，因 \(p\ge2\) 且 \(a\nabla a=\nabla(a^2)/2\)，没有零点表面项。先在退出即杀死的大球内测试，使用相同的动量下端与零边界极限。无界乘子以非爆炸及有限阶矩、逐段 Hölder 和 Fatou 处理，见上游论证。

用 \(\theta=0,1\) 分别表示上述两种估计。设
\[
 c_\theta=2/p+\theta d,\qquad
 \omega_A=\max\{0,\tfrac{2b_0}p-(c_\theta-2\eta/p)\lambda_k\}
 +\theta(1-2/p)\sum_b n_b q_b .
\]
可在已有两组势能常数中择小。用
\(\gamma A^{p-2}A_{-b}^2 |u|^p\le E_A^{p-2}E_{A_{-b}}^2\)
及 \(|D\cdot\nabla A|\le\sum n_b A_{-b}|D_b|\) 得
\[
 \partial_t E_A^2\le2\omega_A E_A^2+
 [(1-\theta)p/2+\theta]\sum_b n_b^2 E_{A_{-b}}^2+
 2 E_A\sum_b n_b\|D_b A_{-b}u\|_p .
\]
这也可先将 \(E_A^p\) 加正数后再取极限。\(\omega_A\ge\omega_{A_{-b}}\)，故可沿用二范的折扣递推。在每段长度 \(\ell\) 的终点，取
\[
 R_A=\sqrt{E_A(0)^2+\ell[(1-\theta)p/2+\theta]\sum_b n_b^2R_{A_{-b}}^2}
 +\ell\sum_b n_b H_b,\qquad E_A(\ell)\le e^{\omega_A\ell} R_A .
\]
\(H_b\) 是上述源 p 范的上端。若余下或已读入的各槽统一付指数 l，相对漂移付 r，原终态核取指数 \(1/(1/p-1/r-\#\text{槽}/l)\)。每段非加权传播指数至少为 p，故沿途增长合计不超过 \(\exp(2\cdot40.497\,t_{\max}/p)\)。标记所在首格最后一段按最长时长。此步不要求各时刻独立。

## 2　复算

[pweight.py](pweight.py) 从原 tighter 导入带动量及高斯范函数。可用 move(i,s,k,E,weighted,p)，或建立 Move(i,s,k,E,weighted) 后按指数调用。E 为按 Wick 次数和时间节点排列的平方上端，weighted 的键为乘入的早槽编号元组，值为乘入后的同类平方上端，空元组对应 E。所有输入仍有非零总动量，得以使用复相位四阶上包。[reprice3.py](reprice3.py) 读取 [原逐阶占数](../density_lag_three_end/REPORT.md)，逐形状和逐价格列择优后输出 [回执](move.json)。从仓库根运行。

~~~powershell
python -B -X utf8 goal03_dynamic/density_move_p/verify.py
python -B -X utf8 goal03_dynamic/density_move_p/verify.py --full
~~~
