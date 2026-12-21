# 单早槽真实传播的端点与频率约束

这两种估价都保留原三维连续主动半群。对第四次力前恰有 6 至 9 阶、仅余一个早标记的历史，原 [A1 方向估价](../density_reflect_high/REPORT.md)的 11.584469 微单位，在联合频率约束下为 **10.612543**。仅看 V 空的子集，从 7.497632 降到 6.587536 的另一种方法使用真实稳态的反向端点导数。两者不能叠加，均未达 5。主要价格仍来自有向力的对称化损失和真实密度误差。以下是解析不等式和浮点筛查，时间插值、积分、奇异值截断和数值舍入未作联合外包。

## 1　反向端点的精确导数

用实坐标推导。以 \(\gamma\) 为[比较高斯](../density_propagate/PROOF.md)，\(r=d\mu/d\gamma\)，\(Y=X-.824e_0\)，\(L=L_0+D\cdot\nabla\)，\(H=-L_0\)，\(q_i=2.974+9|i|^2\)。\(P_t=\exp(tL)\) 的 t 是物理时间。\(L^\dagger\) 与 \(\delta_\gamma\) 分别为 L 与梯度的高斯伴随。写
\[
 a_i=rD_i^-=2\partial_i r-rD_i,\qquad
 \Omega_{ij}=\partial_jD_i-\partial_iD_j .
\]
由 \(L^\dagger r=0\) 和 \([\partial_i,L^\dagger]r=-q_i\partial_i r+q_iD_i r+\delta_\gamma(r\partial_iD)\)，
\[
 (L^\dagger-q_i)\partial_i r=-q_iD_i r-\delta_\gamma(r\partial_i D).
\]
对 \(L(D_i f)\) 取稳态平均又得 \(L^\dagger(rD_i)=-r LD_i-2\delta_\gamma(r\nabla D_i)\)。因此
\[
 \boxed{(L^\dagger-q_i)a_i=r(L-q_i)D_i+2\delta_\gamma(r\Omega_{i\cdot})
     =rQ_i-2\Omega_{i\cdot}\nabla r,}\quad
 Q_i=(L-q_i)D_i+2\delta_\gamma\Omega_{i\cdot}.
\]
这条等式只要求弱导数。先对紧支光滑测试分部。有限维连续盒有任意多项式矩，[密度梯度](../density_reverse_test/PROOF.md)二范有限。对多项式经真实半群传播的测试，空间截断后取极限可用同一全场耗散和变分方程的多项式增长。反向得分没有单独假设高阶矩。

复 Fourier 坐标中 \(\partial_j=\partial/\partial Y_j\)，普通双线性乘积配对 \(a_i\) 与动量 \(-i\) 的测试，故 \(a_i=2\partial_{-i}r-rD_i\)，\(\Omega_{ij}=\partial_jD_i-\partial_{-i}D_{-j}\)，\(\delta_\gamma\Omega_i=\sum_j(q_j Y_j-\partial_{-j})\Omega_{ij}\)，末项的 \(\nabla r\) 对应 \(\partial_{-j}r\)。梯度型非线性力在旋度中完全消去。若 j 或 \(i-j\) 不在球内，核为零。否则
\[
 \Omega_{ij}=.36(|j|^2-|i|^2)Y_{i-j}.
\]
对非零 i，迹 \(\partial_{-j}\Omega_{ij}=0\)。因此二阶有序核应加
\(.04[q_j(q_j-q_i)+q_l(q_l-q_i)]\)，其中 \(j+l=i\)。[kernel.c](kernel.c)先求 \((L_0-q_i)D_i\)，再计算 \(\sum_jD_j\partial_jD_i\) 的 Wick 乘法。若 \(D_j\) 有 n 腿，导数有 d 腿，二者间 t 对收缩，分配给第一项 \(n-t\) 个终槽后，权为 \(n!d!/((n+d-2t)!t!)\)。收缩腿有序，各有 \(q^{-1}\) 权。i 为 a、d、c 时 \(\|Q_i\|_{2,\gamma}\) 分别约 40.02128、34.65533、27.38043。[audit.py](audit.py)在 \(|k|^2\le 1,2\) 的小球用未中心化实空间力重建普通多项式，先直接作用 \(L\) 后逐腿转 Wick。以精确分数对照 C 的 Q 及下节两个向量范平方的各阶能量，最大绝对差 \(1.14\,10^{-13}\)。小球只是代数测试，价格采用完整 123 方向。

写帧滞后 \(u\in[0,3]\)，\(h=.004\)，\(F_u\) 为[方向估价](../density_reflect_high/OCCUPANCY.md)中第四次漂移后的有符号终端场，已包括时间权。定义
\[
 C_v=\int_v^3 e^{q_i h(u-v)}F_u\,du .
\]
把上式的微分方程在时间上解出并交换积分，
\[
 \int_0^3\gamma a_i P_{hu}F_u\,du
 =\gamma a_i C_0+h\int_0^3\gamma (rQ_i-2\Omega_i\cdot\nabla r)P_{hv} C_v\,dv . \tag{1}
\]
正指数来自 \(L^\dagger-q_i\)，不是 OU 阻尼。这里无中间读数，不能直接穿过早槽乘子。程序 [motion.py](motion.py)在每格先对已乘 \(e^{q_i hu}\) 的角矩时间列插值，再解析积分 Legendre 基得尾和。对每一个 v 按[原频率椭球](../density_reflect_high/shape.py)计价，再用真实半群。\(C_0\) 的二范在 a、d 方向分别为 .644906、.801061，对应原三列反向费用共 1.673074。

## 2　把三阶源移到梯度

记 \(Q=Q_{\le3}+Q_{\ge4}\)，取 \(w=\nabla H^{-1}Q_{\le3}\)。动量非零，无常数。对 \(U=P_{hv}C_v\) 有
\[
 \gamma(rQ_i-2\Omega_i\cdot\nabla r)U
 =\gamma Q_i U+\gamma(r-1)Q_{i,\ge4}U
 +\gamma(r-1)w_i\cdot\nabla U
 +\gamma(w_i-2\Omega_i)\cdot\nabla r\,U .
\]
第一项按 Q 二范付，后三项取 Hölder 指数 \(2,l,p\)，\(l=4,6,\ldots,24\)，\(p=2l/(l-2)\)。\(\sigma=\|r-1\|_2\le.4251917227372341\)，\(\gamma|\nabla r|^2\le5.251417394241615+144\sigma^2-2.88\)。[lift.c](lift.c)枚举 w 的全部 0 至 2 阶有序腿，单腿导数取该方向，除导数前总频率。形成 \(Z=\sum_j|w_{ij}|^2\) 及其减去 \(2\Omega\) 的版本。两词均有序，收缩一对取两词长度之积，收缩两对取 2。按[固定动量收缩算法](../density_multiplier_t/PROOF.md)逐个加入 Z 顶点估计 \(E_\gamma Z^{l/2}\)。每次取给定收缩腿数时所有总动量箱的最大 HS 范。Q 与高阶余项沿用该算法的非零动量版本。

实半群作用在 \(U\) 上的价格用[原圆周四范](../density_lag_four/REPORT.md)和[带动量增长率](../density_propagate/PROOF.md)。对 \(\nabla U\) 先用 \(J_t^\top J_t\preceq e^{-2t}I\) 的[真实切向量](../burn_plus/PROOF.md)约束，及向量超收缩。每个 d 阶梯度二范平方不超过 \(83.974d\|(C_v)_d\|_2^2\)，梯度只在 d−1 阶，所以
\[
 \|\nabla P_t F\|_p\le
 e^{(80.994/p-1)t}
 \left[\sum_d83.974d(p-1)^{d-1}\|F_d\|_2^2\right]^{1/2}.
\]
另一个上端来自真实半群的一阶导数公式。对初始切向量 z，使用鞅 \(P_{t-s}F(X_s)\) 与
\[
 M_z=\int_0^t\frac{2e^{2s}}{e^{2t}-1}\frac{J_s z}{\sqrt2}\cdot dW_s
\]
的二次协变，条件平均给 \(\nabla P_t F\cdot z=E[F(X_t)M_z]\)。切向量约束使实 z 的二次变差不超过 \(|z|^2/(e^{2t}-1)\)。用独立布朗运动补齐剩余变差再作条件 Jensen，所得三范不超过标准正态三范乘以此标准差。复 z 对实虚部平方用 \(L^{3/2}\) Minkowski 得同一因子。若 \(a=2p/3>1/(1-.68261479/2)\)，标量 \(|F|^{3/2}\) 的真实传播适用零动量估价。该指数可低于 2，此时对非负实 \(u\) 取 \((u+\epsilon)^{a-1}-\epsilon^{a-1}\) 作测试，扩散项为 \(-4(a-1)/a^2\) 乘 \((u+\epsilon)^{a/2}\) 的梯度能量，减去零边界的常数再用原形式。先在有界杀死球内取 \(\epsilon\downarrow0\)，V 有界，常数项消失，再同原证明取全空间极限。故
\[
 \|\nabla P_t F\|_p\le
 (2^{3/2}/\sqrt\pi)^{1/3}
 \frac{e^{80.994t/p}}{\sqrt{e^{2t}-1}}\|F\|_p .
\]
[lift.py](lift.py)逐点取小。V 空时 (1) 直接 Hölder 估计共 10.808569，散度转移后为 6.587536。后者已含另计的第三次力常数及线性小项 .000347 以内。该方向没有达到 5。
## 3　真半群的共同时间频率

另一条路线不取导数。对固定动量 \(-i\) 的 \(L^2(\gamma)\) 取
\[
 T_u=e^{-hbu}P_{hu},\qquad b=40.497-(1-.68261479)q_i ,
\]
这里只对 a、d 用 \(9\|i\|_1+2.974\|i\|_\infty=q_i\)。\(T_u\) 是强连续收缩半群。它有酉群膨胀，可直接用核 \(K(s,t)=T_{t-s}\) 对 \(t\ge s\)，否则取共轭转置来验证。按时间递增插入新的末时刻，它与旧时刻的列等于上一末列右乘增量算子，剩余对角为 \(I-T_\Delta^*T_\Delta\succeq0\)。核正定后对其有限线性组合取商完备化，时间平移为酉群，\(T_u\) 是该酉群在零时子空间的压缩。

用 30 个实基 \(\psi_j\) 和场 \(f_j\) 表示 \(e^{hbu}F_u=\sum_j\psi_j(u) f_j\)。设 \(e_j(\omega)=\int_0^3e^{i\omega u}\psi_j(u)\,du\)。若实对称正定矩阵 W 对所有实 \(\omega\) 满足 \(W\succeq e(\omega)e(\omega)^*\)，由酉群谱分解及压缩不增范，
\[
 \boxed{\left\|\int_0^3 P_{hu} F_u\,du\right\|_2^2
 \le\sum_{j,l}W_{jl}\langle f_j,f_l\rangle_\gamma .} \tag{2}
\]
每个频率上先对酉谱测度投影，再用这个共同矩阵，最后积回应有内积。一般不能把右侧替换成场的向量 Fourier 变换最大范。每个单独频率都可能选择不同的空间方向。

程序 [dilation.py](dilation.py)把三格内分别十个 Legendre 节点的场作为 \(f_j\)，基是单格 Lagrange 基乘该节点的 \(d_j=e^{hbu_j}\)。选择 W 时以所有角矩的中间动能估一个 Gram，并以频率网格上的平方根权重迭代提议 W。该动能选择仅用于提议。在 [outer.py](outer.py) 与 [verify.py](verify.py) 最后核对，\(f(\omega)=e^*W^{-1}e\) 在 0 至 120 步长 .005 的网格直接由球 Bessel 函数求值。网格间由 \(|u-v|\le3\) 和节点基在每格上的二范平方为原 Gauss 权 \(w_j\) 得
\[
 |f''|\le 9\sum_j d_j^2 w_j/\lambda_{\min}(W).
\]
故线性插值增加不超过该上端乘步长平方除 8。频率 \(z=|\omega|\ge120\) 时对平移 Legendre 多项式逐次分部到最高阶，端点第 r 阶导数绝对值为 \((n+r)!/[(n-r)!r!]\)。利用 Gauss 离散正交，
\[
 f(\omega)\le
 \frac{12\max_j d_j^2w_j}{z^2\lambda_{\min}(W)}
 \sum_{n=0}^9(2n+1)
 \left(\sum_{r=0}^n\frac{(n+r)!}{(n-r)!r!z^r}\right)^2 .
\]
负频率由共轭控制。合并结果见 [multi.json](multi.json)，W 在两个方向各放大约 1.002122、1.001660 倍。这里仍为浮点，算术余量未封。检验覆盖的是分段插值的全部时间频率，未包含时间插值对真实连续核的误差。

对角权采用[固定动量占数](../density_reflect_high/OCCUPANCY.md)。同一旧箱中，设 \(G=R R^\top\) 是已计第四次力方向选择的列 Gram，\(L_\lambda\) 是候选终词动能下的时间列。对每个可行动能形成 \(M_\lambda=R^\top L_\lambda^\top W L_\lambda R\)，以
\(C\leftarrow C+(M_\lambda-C)_+\) 依次包住各矩阵。取正部是谱正部。若 \(G=\sum_\nu z_\nu z_\nu^\top\)，写 \(z_\nu=R b_\nu\)，最小范选择满足 \(\sum_\nu b_\nu b_\nu^\top\preceq I\)。所以 \(\sum_\nu b_\nu^\top M_{\lambda_\nu} b_\nu\le\operatorname{tr} C\)。这允许逐词动能相互不同。标记、未读根与共同 W 相同的箱可在 C 上先按第四次力的同一输出阶用三角，输出阶间按平方和。此处正交用在 (2) 右侧，真实传播后不再假设不同阶正交。

第一个实验 [outer.json](outer.json) 用 V 空提议的 W 直接覆盖 V 非空，代价过高。将三组 V 共同用于提议后，在第四次力前保留 \(m=6,\ldots,9\) 的原全部筛查口径。V 消灭、第三次力未用角矩的常数和线性项按 [原表](../density_reflect_high/expanded.json)另付，V 空小项用原积分范和最坏增长率，第四次力的其余顶点仍按原算子表。主二范列 a、d 分别从 4.924951、5.947637 降到 4.316340、5.195139。对余速球和显式中心保留原表，按同一个改进 A 重新计算。总费用 10.612543，不能替代其他 A、较低 m、静态端点或真实初态和时间步成本。

## 4　复算与范围

从根目录执行。第一项核对已存费用、频率网格和端点分式。第二项编译 C 并做小球有理交叉。后两项重建固定模式矩，没有物理样本。更多命令按[方向角矩](../density_reflect_high/REPORT.md)的临时表路径设置变量，均不覆盖已存回执。角矩目录包含六个以 _angular.npz 结尾的原文件。

~~~powershell
$dir = 'goal03_dynamic/density_mark_outer'
python -B -X utf8 "$dir/verify.py"
python -B -X utf8 "$dir/audit.py"
python -B -X utf8 "$dir/table.py"
python -B -X utf8 "$dir/lift.py"
python -B -X utf8 "$dir/motion.py" $angle
python -B -X utf8 "$dir/dilation.py" $angle
python -B -X utf8 "$dir/outer.py" $angle
python -B -X utf8 "$dir/outer.py" $angle --multi
~~~

本轮没有新增抽样、轨迹或确认数据，也没有改变观测时序。所有动态价格依赖原高斯比较空间和真实平稳方程的解析输入。未得到可靠的完整动态双侧界，不能用于重开、Gate D 或三维标度结论。
