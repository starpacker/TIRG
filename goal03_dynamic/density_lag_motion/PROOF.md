# A 相机相邻两帧的有符号分时余项

固定三维盒、主动驱动 .02、连续稳态、原帧距 \(h=.004\)。本节只给[相邻帧传递式](../density_phase_time/PROOF.md)末行的独立有向区间，统一单位 \(10^6/(2K(h))\)。原单腿静态流和一次 OU 修正均由[上游同刻程序](../density_phase_lag/REPORT.md)另算。此次把末行的真实半群拆出一个新接触项。它是末行的一部分，不能再另加旧末行的 \(\pm1.493230\)。

## 1　两种时间变量

记 \(f=X_c,g=X_aX_d^2\)，\(c=(1,2,0),a=(1,0,0),d=(-1,-1,0)\)，\(\alpha=q_c,\beta=q_a+2q_d\)，\(q_k=2.974+9|k|^2\)。令 \(P_t\) 为物理半群，\(R_t\) 为以 \(.824e_0\) 为中心的比较 OU 半群，\(D\) 为两漂移之差，\(\ell_Y(V)=V\cdot\nabla Y\)。按 \(Y=f,g\) 顺序令 \(F,G=\ell_Y(D)\)，\(F_0,G_0=\ell_Y(D-2U)\)，\(F^-,G^-=\ell_Y(D-2v)\)，其中 \(v=B-\nabla\log\mu\) 为平稳流速。要求定界的是
\[
 {\cal M}=\frac{10^6}{2K(h)}\int_{u,w\ge0,\ u+w\le h}
 K(h-u-w)\Re\mu\{G^-P_u A_w-F^-P_u B_w\}\,du\,dw ,
\quad A_w=D\cdot\nabla R_wF,\quad B_w=D\cdot\nabla R_wG .
\]
乘积为复双线性，求范时再取共轭。记
\[
 K(t)=\frac{e^{-\alpha t}-e^{-\beta t}}{\beta-\alpha},\qquad
 H(t)=\int_0^t K(s)\,ds,\qquad J(t)=\int_0^t H(s)\,ds .
\]
积分三角形总质量 \(J(h)\)。对任意 w 格 \([l,r]\)，质量是 \(J(h-l)-J(h-r)\)。正向真实二范 \(A_2,B_2\) 和四范 \(A_4\) 用[已修正的八格](../density_phase_force/checked.json)。\(B_4\) 由 [initbins.py](initbins.py) 重建全段谱分箱，再按同一实部 Fock 八矩界给出。所有转移均用 \(\sigma=\|d\mu/d\gamma-1\|_{2,\gamma}\) 的已证上端 .4251917227372341。

[第二个 Hodge 分解](../density_hodge_product/REPORT.md)给 \(v=U-P+A\)，\(\|A\|_{2,\mu}\le .015918660718898639245\)，此处无下标 P 为显式向量。按 \(D^-=(D-2U)+2P-2A\) 拆逆端点。显式 P 的价格是 \(2(\|\ell_g(P)\|_2 A_2+\|\ell_f(P)\|_2 B_2)\)。[centerp.py](centerp.py) 对 \(\ell_g(P)=P_a X_d^2+2P_d X_aX_d\) 按反向腿数作 Wick 乘法，在同一词内有符号合并，再以[四顶点图](../density_phase_reverse/PROOF.md)取真实二范。三壳原始质量逐一对照[原回执](../density_odd_center/center.json)。对 A 项沿用[第 3 节的联合价](../density_phase_reverse/PROOF.md)
\[
 2\|A\|_2\sqrt{B_2^2/24+bA_2^2+
 A_4^2\sqrt{\gamma(W-b)_+^2+\sigma\sqrt{\gamma(W-b)_+^4}}},
\qquad W=|X_d|^4/6+|X_a X_d|^2/3 .
\]
分母 24、6、3 来自共同有向壳及重复腿。这里使用的是原点二范上端，未把偏心球错误地当作原点球。

## 2　真实位移的代价

剩余两组依次取 \(X,Y=(G_0,A_w),(F_0,B_w)\)，两组符号一正一负。由平稳分部与 \(\mathrm{div}(\mu v)=0\) 得
\[
 \mu[X(P_u-I)Y]=-\int_0^u
 \mu\{\nabla X\cdot\nabla P_sY+(v\cdot\nabla X)P_sY\}\,ds .
\]
先对光滑截断函数分部。稳态扩散能量恒等式给
\(\int_0^t\mu\|\nabla P_sY\|^2 ds\le\mu |Y|^2/2\)。所有多项式均有有限任意阶矩，真实半群由平稳性在各 \(L^p(\mu)\) 收缩。故以能量及下列 Hölder 界作逼近即可去掉截断。积分交换后权为 \(H(T-s)\)，\(T=h-w\)。令 \(D_p=\|\nabla X\|_{p,\mu},Y_p=\|Y\|_{p,\mu}\)，两部分按每单位 w 的价格为
\[
 D_2Y_2\sqrt{\frac12\int_0^T H(t)^2dt},\quad
 J(T)\left[(\|U\|_4+\|P\|_4)D_4Y_2+
 \|A\|_2\min_{p=4,6,\dots,12}D_p Y_2^{1-4/p}Y_4^{4/p}\right].
\]
第一项使用时间 Cauchy。第二项的 A 配偶指数满足 \(1/q=1/2-1/p\)，用二、四范插值；没有假定 A 的四矩。梯度的标签在实 Fourier 酉坐标中求平方和。对非白化无序词 H 的质量 \(b_H=|x_H|^2\prod_j n_j!/\prod_{i\in H} q_i\)，任一位置 i 删去后贡献 \(q_i b_H\)，相同标签按出现位置重复。由[向量四顶点及乘法式](../density_gradient_cost/PROOF.md)求上至 24 阶高斯矩，[grad.py](grad.py) 转为 2 至 12 阶真实范数。\(\|U\|_4\) 用[已算中心图](../density_tail_visible/network.json)恢复 \(\gamma\|U\|^4,\gamma\|U\|^8\)，再作相同转移。

[price.py](price.py) 以
\(K(s)\le s e^{-\alpha s}\le s(1-\alpha s+\alpha^2s^2/2)\)
积分出 \(H(t)\le t^2/2-\alpha t^3/3+\alpha^2t^4/8\)。平方积分用精确多项式，每个 w 格再切 16 个子格，取 T 右端的上包。第二项对 J 的多项式上包直接积分。传播仍为真实半群，未引进时间离散近似。

## 3　同刻投影和有符号全收缩

令 \(\bar A,\bar B\) 表示用 \(H(h-w)dw/J(h)\) 对 \(A_w,B_w\) 积分。由稳态对 48 元带符号坐标置换群不变，剩余同刻项为
\[
 \frac{10^6 J(h)}{2K(h)}\mu W_0,\qquad W_0=\Pi(G_0\bar A-F_0\bar B).
\]
\(\Pi\) 为群平均，含空间反演，所以结果为实。展开 \(W_0\) 的 Wick 齐次部分 \(W_n\)，有
\[
 |\mu W_0-\gamma W_0|\le\sigma\sqrt{\sum_{n=1}^{10}\gamma|W_n|^2}.
\]
[同刻程序](same.py) 只更换[正向 Wick 代码](../density_phase_force/packet.py)中的指数积分。对 OU 频率 \(\lambda\)，卷积核 \(K=e^{-\alpha\cdot}*e^{-\beta\cdot}\)，故平均指数乘 J 为三个非负变量和至多 h 的单纯形上 \(\exp(-\alpha x-\beta y-\lambda w)\) 的积分。相邻 19、20 阶 Taylor 部分和夹住它，每阶为
\[
 \frac{(-1)^n h^{n+3}}{(n+3)!}
 \sum_{i+j+k=n}\alpha^i\beta^j\lambda^k .
\]
除以 J 的正区间后向外取 \(10^{-25}\) 格。前向每条词及逆端点权均为 \(10^{-13}\) 格上下端。对逆词中待配标签 I 和正词中相反标签的两个位置子集，权乘 \(\prod_j n_j(I)!/\prod_{i\in I}q_i\)，枚举子集已计重复腿。配对后的剩余词按升序并入同一群轨道。乘法取四个端点的最小、最大，乘积及累加全用有符号 128 位，检查溢出。对轨道 H，合计系数为 \(c_H\)，不同像计 \(o_H\)。投影后平方质量为
\[
 \frac{|c_H|^2}{o_H}\frac{\prod_j n_j(H)!}{\prod_{i\in H}q_i}.
\]
[低阶实现](extend.c) 将零动量词的末位由其余位确定，预先对 1 至 6 阶全部群像建表，逐轨道核准重数，零阶直接累加。[audit.py](audit.py) 从结果端反查全部 94477 种零阶全缩并，不用原生分箱、正向打包或其时间格。对 \(:Y_{-H}:\) 与正向导数的剩余子词，逆求待产生的新腿多重集，乘有序核的排列数。在 45 个不同频率上用三阶递推产生上述齐次和，再取 25、26 阶 Taylor 夹逼，得到
\[
 .001203680913275656682 \le\gamma W_0\le .001203680913275656683 .
\]
此区间严格落在主程序包络内部。最终计价仍使用较宽的主程序区间。

## 4　高阶平方质量

第一个上包 [first.json](first.json) 的 7 至 10 阶使用 [motion.py](motion.py) 的四点图。对固定正逆多项式 X,Y，
\(\|\Pi(XY)_n\|_2^2=48^{-1}\sum_h\gamma[(XY)_n\,((XY)_n\circ h)]\)，因群含反演右端不必共轭。四顶点依次 \(X,Y,X\circ h,Y\circ h\)。给每点度数 d，白化对称核平方按其 r 个输入动量之和 p 分箱 \(B_{d,r}(p)\)，即每个位置子集带上面质量除以 \(d!\binom dr\)。两点共享 r 条腿的收缩矩阵 HS 平方由 \(\sum_p B_{d,r}(p) B_{e,r}(-p)\) 上包，跨组时将第二动量改成 \(-h^{-1}p\)。固定输出使互补标签也决定该 p。按两对点的三种完美匹配取最小的两 HS 范之积，乘 \(\prod_i d_i!/\prod_{i<j}n_{ij}!\)。只保留两组之间恰有 n 条边的图。用 h 替代逆元不影响求和。两种 XY 在同一阶以三角界合并，跨阶按平方和。所有标签编码 \(p_1+64p_2+4096p_3\)，最大七腿，逐坐标绝对值至多 21。质量使用上舍入整数，开根向上。

进一步的 [sweep.py](sweep.py) 直接计算 7、8 阶的有符号轨道和。两组端点最高阶为 \((5,5),(3,7)\)，总次数至多 10，故产生第 7、8 阶的跨词收缩只有 0 或 1 条。[原生分片](sweep.c) 以剩余标签各壳的整数哈希和模 32 分片。此量对整个轨道不变，片间无交叉。候选规范像由 48 个操作中把至少一腿送至全体可达到最小首位的一组给出，枚举全部候选后得到最小有序词及其重数 \(48/o_H\)。原生输出编码按 7 位逐槽存储，表内比较完整词。两条有符号来源在各片共用同一表。扫描输入的谱分箱和次数与低阶程序逐项比对。

每词合计为 \(10^{-26}\) 格整数区间 \([l,u]\)。范数换成 \(10^{-15}\) 格，先计算
\(w=10^{-11}\max(|l|,|u|)\sqrt{\prod_j n_j(H)!/(o_H\prod_{i\in H}q_i)}\)。
采用 IEEE binary64 最近舍入、正常值、无快速数学选项，非零路径只用一次整数转浮点、一次固定比例、至多八次小整数比和累乘、一次平方根与尾乘，计 40 次舍入的误差也小于 \(5\,10^{-15}\)。非零整数至少 1，最小真实 w 大于 \(10^{-21}\)，程序另查 \(w<4\,10^{17}\)。故 \(1+\lfloor(1+10^{-12})\widehat w\rfloor\) 向上覆盖，含浮点放大本身的舍入。格点平方以 128 位整数求和并核准不溢出，除 \(10^{30}\) 即各片二范平方上端。

## 5　结果与复算

[完整回执](combined.json) 的有向区间为
\[
 \boxed{-0.403667524833673851646\ \le {\cal M}\ \le 0.407225284064521043270}.
\]
同一单位中，接触中心在 .001778878768 与 .001778880463 之间，真分布偏移费 .068835998430 以内。7、8 阶合计处理 62403816 和 741500300 个位置配对，规范化后分别为 2029090 和 26949652 个轨道，二范平方上端 .000305363、.000187820。未扫 9、10 阶的每个词，四点图分别足以给 .007296979、.003584252。真实位移、显式 P、余速球的合计费用为 .336610405172 以内，其中扩散约 .199260，流速约 .039005，显式 P 约 .043188，余速球约 .055159。低阶、运动与图界分项见 [first.json](first.json)。

若只替换原分时费用，按同一正单位加到另算的 J 和 OU 静态作用即可。所有数值是确定性外包，承接上游物理密度、Hodge 与力矩前提。这里的单盒平稳传递不提供初态逼近、数值步长验证或临界指数，未访问确认集。

在仓库根目录运行以下命令，默认核对原回执。原生部分需支持 128 位整数、溢出检查内建函数的 C 编译器，优先用工程已有 Zig，也可通过 CC 指定。保留断言。完整七八阶复算在本机约 9 分钟，单核，独立于静态试探空间。轻量复核可先执行最后三行。
~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_motion/initbins.py
python -B -X utf8 goal03_dynamic/density_lag_motion/same.py
python -B -X utf8 goal03_dynamic/density_lag_motion/centerp.py
python -B -X utf8 goal03_dynamic/density_lag_motion/sweep.py
python -B -X utf8 goal03_dynamic/density_lag_motion/price.py
python -B -X utf8 goal03_dynamic/density_lag_motion/audit.py
python -B -X utf8 goal03_dynamic/density_lag_motion/combined.py
~~~
