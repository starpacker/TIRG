# 二次隐藏分部约束单帧可见概率流

在三维固定盒的连续稳态下，原 A 相机当前六个实坐标可解释的瞬时奇速度均方至多 **.000189531**，B 至多 **.005106437**。沿用[单帧含噪下端](../density_tri_velocity/PROOF.md)，B 的同一瞬时量至少 .004505693，因此 B 对 A 的下界比超过 23.77。这个比只用于当前单帧对瞬时速度的预测。时间间隔 .004 上的条件中心差、五帧 KL 和临界标度均须另证。

## 1　一次分部之后再次消去隐藏场

采用[首次分部](../density_hidden_stein/REPORT.md)的原 Fourier 坐标 \(y=X-.824e_0\)，\(q_i=9|i|^2+2.974\)。以 \(O\) 表示原相机在纯净场上的投影，\(Y=Oy\)，\(\pi=E_\mu[\,\cdot\mid Y]\)。实范数对每个非零复模及其负号均计入。用[二级分解](../density_hodge_second/PROOF.md)，写
\[
 C=D-U,\quad A=T_r+P,\quad
 v=U-P+A,\quad \nabla\log(d\mu/d\gamma)=C+P-A .
\]
这里 A 在公式中表示余速。下文把反对称形式写成矩阵，\(HC=\iota_C H\)。设
\[
 X_0=KC+HP,\quad Q_*=X_0+KP,\quad Z_*=2A+Q_*.
\]
[原有符号卷积](../density_hodge_product/REPORT.md)给 \(\|A\|_2\le\|Z_*\|_2=\|Q_*\|_2\le\tau=.015918660718898639245\)，\(\|KP\|_2\le.001187754171661377051\)。矩阵下标 \(ki\) 均为行 k、输入 i。

记 \(OU=J+F\)，J 是完全可见的二次三角，原相机 A 中恒为零。对 \(i+j=k\)，令
\[
 h(i,k)=\frac{q_i-q_k}{25(q_i+q_j+q_k)},\quad
 M_{ki}=y_j
 \begin{cases}
 0 & i\text{ 可见},\\
 h(i,k)+q_j h(j,k)/q_i & i\text{ 隐藏且 }j\text{ 可见},\\
 h(i,k) & i,j\text{ 均隐藏}.
 \end{cases}
\]
球外置零。这里采用旧公式中的 \(w=1\)。于是 \(\delta_{\gamma,H} M=F\)，其中下标 H 仅指对隐藏槽做高斯负散度。立刻有 \(\pi F=\pi M(C+P-A)\)。

对可见输出 k 写
\[
 MC-OP=cY+E_{\rm vis}+E_h.
\]
c 为对角的一次 Wick 系数，\(E_{\rm vis}\) 含二至四阶纯可见词，\(E_h\) 含至少一个隐藏输入。对有序 n 阶词 \(T=(i_1,\ldots,i_n)\) 的对称系数 \(e(T)\)，设 \(V\) 为 T 内所有隐藏槽的位置。对每个 \(a\in V\)，置
\[
 N_{k i_a}(T\setminus i_a)
 = K_{k i_a}(T\setminus i_a)/2+
 \frac{n e(T)-\sum_{l\in V}q_{i_l}K_{k i_l}(T\setminus i_l)/2}
 {\sum_{l\in V}q_{i_l}} .
\]
可见输入列 N 置零。对固定输出 k 和余腿，输入 i 唯一。重复腿按位置计，\(\sum_{a\in V}q_{i_a}N_{k i_a}/n=e(T)\)，故 \(\delta_{\gamma,H}N=E_h\)。常数修正在每个词上使带权平方 \(\sum_{a\in V}q_{i_a}|N_{k i_a}-K_{k i_a}/2|^2\) 最小。由此把两个出现 C 的项先合并，保留 K 的全部可见输入列。

定义
\[
 \begin{split}
 D_0&=E_{\rm vis}+(N-OK/2)C+(M-OH/2)P,\\
 W&=\pi(F-OP-cY-OX_0/2)
    =\pi[D_0+NP-(M+N)A],\\
 S&=\pi Ov=J+cY+W+\pi OZ_*/2-\pi OKP/2 .
 \end{split} \tag{1}
\]
两次隐藏分部都先用有界可见测试及大球截断，隐藏微分对测试为零。由多项式矩及余速二矩去掉截断，条件恒等式在一范成立。W 左式有四矩，后续用 W 测试时先截帽，按下节估计和 Hölder 去帽。没有假定 A 的四矩。

## 2　有向核与算术

[lift.py](lift.py) 按原 11592 个完整守恒词代表构造 C、P、K。固定 k，对每个 n 阶无序词 T 只存其有序对称系数。令 \(m_j\) 为 \(M_{k,k-j}\) 的线性系数，球外为零。\(MC\) 一次为
\(m_k e_0+2\sum_j m_j C_{k-j}(k,-j)/q_j\)，这里 \(e_0\) 为 C 的常数。二至四阶依次为
\[
 \frac{e_1\sum_{j\in T}m_j-\sum_j m_j/q_j}{2},\qquad
 \frac13\sum_{j\in T}m_j C_{k-j}(T\setminus j),\qquad
 -\frac1{24}\sum_{j\in T}m_j .
\]
二次的第二项来自三次力收缩。每个词减去完整 P 核，按 (1) 定义 N。表头 linear 保存 c 的精确分数。

[directed.c](directed.c) 在[已有整数卷积](../density_hodge_product/product.c)上更换两列为 \(N-OK/2,M-OH/2\)。对每个固定总动量 k，按最后两槽的和枚举全部非降序词。对两个 Wick 因子取留下的有标号腿 L、R 及 a 个共享槽 I。每笔导数系数为
\[
 \frac{(|L|+a)!(|R|+a)!}{a!\prod_{j\in I}q_j}
 \left[
 C_i(L,I)(N-OK/2)_{ki}(R,-I)+P_i(L,I)(M-OH/2)_{ki}(R,-I)
 \right],\quad i=\sum L+\sum I .
\]
这是 \(d!\) 倍有序对称核，其中 \(d=|L|+|R|\)。加入同单位的 \(d! E_{\rm vis}\) 后才取绝对值。所有输入先核实模不大于 4 再四舍五入到 \(2^{-52}\)。[整数误差上包](../density_hodge_product/REPORT.md)沿用每笔正组合系数乘 12 格，新增可见项按 \(d!\) 格。平方前核验带误差的模小于 \(2^{58}\) 格。平方后逐腿向上除以 \(q_i\)，再向上除以 \(d!\prod_j n_j(T)!\)。正负方向各自完全保留，每个长度 r 的位置子集按子动量分箱，使用时除 \(\binom dr\)。每箱累加在 \(2^{-104}\) 格，累加前检查整数小于 \(2^{124}\)。动量按 \(4096 x+64 y+z\) 编码，各轴绝对值最多 18。

|色散|1 阶|2 阶|3 阶|4 阶|5 阶|6 阶|
|---:|---:|---:|---:|---:|---:|---:|
|9|1|47|1108|24044|447677|7366960|
|18|1|40|1034|22733|428137|7095281|
|45|1|30|853|19325|374920|6338601|

记 \(B_{d,a}(p)\) 为有序白化核平方在 a 槽动量 p 的和。每个复输出的二范平方上端为 \(u=\sum d! B_{d,0}(0)\)。用[四顶点](../density_hist_cov/PROOF.md)对 \(D_0\) 求四矩上端 v。不同顶点各有固定总动量，配对符号相同则共用的槽总动量相反，符号相反则相同。以三个完整匹配的最小 Cauchy 界相加，逐行均以 \(\sqrt{(1+\sigma^2)v}\) 或单调区间内的 \(u+\sigma\sqrt{v-u^2}\) 约束真实二矩，本次所有行都处于后者单调区间，\(\sigma=.4251917227372341\)。按正负输出合计。

对 N 每行的隐藏列作为一个向量外标记，用[固定复动量的向量四顶点和正规排序转移](../density_gradient_cost/PROOF.md)。给定外列 i，剩余场槽总动量就是 \(k-i\)。故同样的分块证明适用。对无序剩余词 T 的有序系数 x，场核平方质量
\[
 \frac{d! x^2}{\prod_j n_j(T)!\prod_{i\in T}q_i}
\]
向上取至 \(10^{-45}\)。由 \(\gamma\|N_k\|^8+\sigma\sqrt{\gamma\|N_k\|^{16}}\) 得真实八矩上端。将逐行四范或八范的平方和开根，得到相应 Frobenius 范的矩上包。

## 3　对未知梯度只收二范

记 \(x=\|W\|_2,\ D_4\ge\|W\|_4,\ n_p\ge\|\|N\|_F\|_p\)。由 (1) 左式，取
\[
 D_4=\left(2\sum_{k\in O_+}(\|F_k\|_4+|c_k|\|Y_k\|_4)^2\right)^{1/2}
       +\|OP\|_4+\|X_0\|_4/2
\]
的上包。正负 k 只选一个作为 \(O_+\)。F 的[原逐行四矩](../density_hidden_stein/A.json)不依赖分部参数 w。OP 见[可见中心](../density_odd_center/center.json)。\(X_0\) 从[四点图](../density_hodge_product/checked.json)的 1 至 12 阶方差组出发，**最前插入** \((\gamma|X_0|^2)^2\) 的上端为第零项。对 13 个能量开根后用[向量转移](../density_hodge_second/four.py)乘两次 \(X_0\)，得到八矩。以 \(\gamma|X_0|^4+\sigma\sqrt{\gamma|X_0|^8}\) 上包真实四矩。早期预检曾少插零项，当前 [price.py](price.py) 和 [audit.py](audit.py) 均核实了 13 项顺序，修正后的四范上端 .103959555。

取 \(L=\|M\|_F^2\)，\(v_b\ge\|(L-b)_+\|_2\)。以 W 测试 (1)。
\[
 \begin{split}
 x^2&\le e x+\tau\left[\sqrt{b x^2+v_b D_4^2}+n_8\sqrt{xD_4}\right],\\
 e&=\|D_0\|_2+n_4\|P\|_4 .
 \end{split} \tag{2}
\]
最后一项来自 \(\|N^* W\|_2\le n_8\|W\|_{8/3}\le n_8\sqrt{xD_4}\)。M 的尾部沿用[首次分部](../density_hidden_stein/REPORT.md)的指数矩，按新 M 重算。具体地，合并两符号，\(L=\sum_j d_j q_j|y_j|^2\)，可见输出的隐藏 i 永远不等于 k，故剩余腿 j 永不为零。令 \(\lambda\max d_j=.98\)，\(h=\lambda b\)，取
\[
 V_p=(p/\lambda)^p e^{-h-p}\prod_j(1-\lambda d_j)^{-1},\qquad
 v_b=\sqrt{V_2+\sigma\sqrt{V_4}} .
\]
指数用 0 至 167 项正 Taylor 和的倒数，所有误差向上。(2) 除以 \(x^2\) 后右侧单调下降，二分得到可拒绝的上端。

|上包|A|B|
|---|---:|---:|
|\(\|D_0\|_2\)|.004032176|.003247644|
|\(n_4\)|.005553663|.004285756|
|\(n_8\)|.016536773|.011973641|
|\(D_4\)|.636308071|.627051115|
|\(h\)|38|47|
|\(x\)|.008828829|.006961698|

最后令 \(z=\|\pi OZ_*\|_2\le \tau/\sqrt3\)，\(u=x+\|KP\|_2/(2\sqrt3)+z/2\)。这里每个壳只可见一对，三个壳维为 6、12、24；原立方群等变给 \(1/3\) 的统一平方因子。c 对称，故稳态下 \(S\perp cY\)。写 \(j=\mu J\cdot v\)，有
\[
 \mu|S|^2\le\min\left\{
 (u/2+\sqrt{j+u^2/4})^2,\quad
 2j-\mu|J|^2-2\mu J\cdot cY-\mu|cY|^2+u^2
 \right\}.
\]
B 的 \(j,\mu|J|^2\) 与三腿相位矩见[真实三角投影](../density_tri_visible/DIRECT.md)。按其 \(t_i=\sum_j(q_j-q_i)q_j/(25\sum_j q_j)\)，交叉系数为 \(-4\sum_i t_i c_i\)。负的梯度平方以比较高斯均值减 \(\sigma\) 倍标准差作下端再取负号。A 无三角且 c 为零。[数值回执](checked.json)中 nonJ_rms 对应 \(u-z/2\)，Z 为 z 的独立上端。与使用 A 的历史公式合并时可直接用 current_only，不可把 z 当成 \(\|\pi OA\|_2\) 扣除。

## 4　复算与范围

从仓库根按以下命令分别作短回放、独立复核和完整整数卷积。前两条不重跑全表。六个压缩文件各含一行的输入矩、总价和全部有向动量分箱。完整卷积需支持 128 位整数的 C 编译器，沿用上游选择规则。

~~~powershell
python -B -X utf8 goal03_dynamic/density_static_lift/price.py
python -B -X utf8 goal03_dynamic/density_static_lift/audit.py
python -B -X utf8 goal03_dynamic/density_static_lift/lift.py
~~~

[独立复核](audit.py)按完全齐次对称多项式的动量递推检查全部计数。对 A 的色散 9、B 的色散 45，在每行分别选含零模、相反动量、纯可见及重复腿的固定词，按共享腿多重集直接计算分数，逐项比对 [12 个有符号整数核](audit.json)，并另验一次和纯可见项。独立检验覆盖的是选定核，完整性依靠上面的遍历、误差证明与计数。

没有新增抽样，沿用稳态密度证书的条件。全部物理模式和最高六阶卷积保留，未展开的余速按真实二矩收费。没有截断时间传播，没有处理原启动与连续稳态之差、时间离散误差，也没有开封确认集。本项不构成 Phase 03 重开或 Gate D 验收。
