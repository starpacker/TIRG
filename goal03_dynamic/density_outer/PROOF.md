# 高阶稳态密度能量与相机 A 的同刻合账

真实稳态的归一化强制密度低频与高频共同承担正的能量。该约束能压低九、十阶同刻误差，单凭它不能确定原读数的符号。

本文只处理原固定三维主动盒的连续稳态。沿用[谱截面](../density_high/REPORT.md)与[有符号消元](../density_negative/REPORT.md)的记号。$X$ 的比较高斯为 $\gamma=N(.824e_0,q^{-1})$，$q_i=2.974+9|i|^2$，$|i|\le3$，$r=d\mu/d\gamma$。$H=-L_0$ 是正 OU 算子。单个归一化实 Wick 轨道 $\psi_I$ 的频率 $\lambda_I$ 等于各槽 $q_i$ 之和。$Y$ 标记零动量的 **Wick 槽数**。下述读数系数的单位为 $10^{-6}$ 倍的 $E O_\Sigma/h^2$。真实漂移、观测和已有历史均未改动。

## 1　归一化与低频负逆

写
\[
 E=\gamma|\nabla r|^2,\quad \sigma^2=\gamma(r-1)^2,\quad
 D=H-144+146.88\Pi_0,\quad J=\langle r,Dr\rangle=E-144\sigma^2+2.88 .
\]
$B$ 为 7959 列归一的真实 $LU_i$，覆盖每个非常数不变轨道 $\lambda_i<144$。$B^*r=0$。上游有理矩阵 $M$ 已证
$-B^*D^{-1} B\succeq M\succeq m_*I,\ m_*>2^{-13}$。
对常数行和低频行保持原 $D$，仅将高频 $\lambda>144$ 的对角改为 $d_I\ge\lambda_I-144$，得到 $\widetilde D$。仍有
$-B^*\widetilde D^{-1}B\succeq M$，负指标仍为 7959。负子空间由 $\widetilde D^{-1}B$ 张成，故 $\widetilde D$ 在约束核 $\ker B^*$ 上非负。把任意有限源 $A$ 加上 $B(-B^*\widetilde D^{-1}B)^{-1}B^*\widetilde D^{-1}A$，再作用 $\widetilde D^{-1}$ 落入该核。核内的 Cauchy 给出
\[
 |\mu A|^2\le \langle r,\widetilde D r\rangle\,{\cal R}(A),
 \quad {\cal R}(A)=\langle A,\widetilde D^{-1}A\rangle + c_A^\top M^{-1}c_A,\qquad
 c_A=B^*\widetilde D^{-1}A .
\tag{1}
\]
绝不能只删去正的逆修补。直积项在低频取负。

先用 $\widetilde D=D,A=1$。**归一化 $\mu1=1$** 给
\[
 J\ge c_*=.565564686263593,\qquad {\cal R}(1)\le1.768144341908096 .
\tag{2}
\]
[affine.py](affine.py) 读空词相交的 182 个项及旧频带矩阵，输出 [credit.json](credit.json)。代入[改进的场形式](../density_compensate/energy.py)，记其常数为 $b,\eta,a,d,p$。由 $E\ge144\sigma^2-2.88+c_*$ 及
$b(1+\sigma^2)-(1-\eta)E\ge(a-p\sigma)^2/d$ 得
\[
 \sigma\le .689262880928201,\qquad E\le66.097562625927291.
\]
取 $a$ 向下、$p,d$ 向上。$a>p\sigma$ 先由上游 $\sigma\le.709456$ 保证。解二次式得到 $\sigma$ 的上端，然后将其代入随 $\sigma$ 递增的 $E$ **上**界。两曲线相交并向外取整时，[combine.py](combine.py) 还检验较大根右侧的二次式非负，故也可用该点的 $144\sigma^2-2.88+c_*$ 上包交点值。

## 2　高阶密度的独立费用

若坐标集 $\Omega$ 的 $\lambda_I>144$ 且每个 $I\in\Omega$ 在所有 $LU_i$ 上为零，删去这些坐标后，$r$ 仍在约束核内且均值为 1。应用 (2) 得
\[
 J\ \ge\ c_*+\sum_{I\in\Omega}(\lambda_I-144)|r_I|^2 .             \tag{3}
\]
判据只需充分。一条生成元边去掉 $a\ge1$ 条原槽，添入 $b\le3$ 个新槽，$a+b\le4$，两组总动量相同。旧词频率最少为新词保留槽的频率加 $2.974$。若去掉最大的三项 $q_i$ 再加 $2.974$ 仍不少于 144，便不可能来自低频列。这个判据称为 separated。单个词还可用 [outer.py](outer.py) 的 unreachable 枚举被换入的 $1,2,3$ 槽与满足动量守恒的最低旧槽和。没有换入时频率不可能增加。动量基数 32，对最多六条球内腿的总差，逐坐标差可达 18，但各坐标差小于 32，故编码差为零必为真零。若有零系数的边被认为可达，估计只会变弱。

[旧壳导数估计](../density_multiply/PROOF.md) 可保留测试 $r-.95g$ 的全部五阶以上导数，因为旧 $g$ 只有四阶。令 $\nu_I=\sum_{i\in I}4K_i/q_i$。由旧证明 (4) 在右端保留 $-(1-\eta_{\rm old})J$，得
\[
 .31738521J+.45(1-10^{-17})\sum_{|I|\ge5}\nu_I|r_I|^2\le4.690412266511562.
\]
这里没有把旧壳移频与新场常数相混。[原表](bounds.json)、[第一次归一化后表](bins.json) 保留该估计的对照。各列若有不同整体上端，只能针对**同一整个目标**择优，不能先对每个词分别取最低价格再相加。

更好的方法是保留 [small-k 补平方](../density_small_k/direct.py) 的余量。每个 $k=0,.02,\ldots,.16$ 有各自的 $g,\psi$，$Q=b+\eta H-V$ 非负，$P=Qg+L\psi$，$a=\gamma P,\ d=\langle g,Qg\rangle,\ p^2=\gamma(P-a)^2$。
令 $t=(1+k)/(1-\eta)$，$u=144-tb>0$，$z=a/(d+tp^2/u)$，$F=(zt/u)(P-a)$。由 $\gamma Vr^2=E$ 与 $\mu L\psi=0$，
\[
 J+kE+t\langle r-zg,Q(r-zg)\rangle+u\|r-1+F\|_\gamma^2
 =t(b-az)+2.88=Y_k.                                               \tag{4}
\]
因为 $\deg F\le8$，用 (3) 后整个九阶以上共同满足
\[
 \sum_{|I|\ge9}\left[(\lambda_I-144){\bf1}_{I\in\Omega}
             +k\lambda_I+u\right]|r_I|^2\le Y_k-c_* .                \tag{5}
\]
这是联合上端，允许任意高阶，不需要近似尾部。给定一组词，如果非分离词频率不高于 $v$，分离词频率不低于 $w$，则该组能量不高于
$(Y_k-c_*)/\min(k+u/v,1+k+(u-144)/w)$。空组分母省略。
[tail.py](tail.py) 只按壳的多重集枚举，闭合动量必有偶数动能单位和。少于两条非零腿时只保留全零，未要求其余多重集一定可以闭合，故仍保守。

|能量所覆盖的轨道|上端|
|---|---:|
|所有九阶及更高阶|55.068329|
|九、十阶全部|54.946257|
|其中 $\lambda_I<144$|24.543466|
|其中 separated，$Y\ge3$|8.462537|
|其中 separated，$Y\le2$|10.678385|
|全部九阶以上且 $\lambda_I\ge500$|6.128544|

[tail.json](tail.json) 记录逐阶及统一选择的 $k$。$\lambda_I\ge392.948$ 本身保证分离。表中各子集共享约束，不能把子集的最优费用当成不同独立预算。高频补集接近所希望的量级，低频与可达部分仍不足以使整个高阶能量降至 10。

## 3　把有符号同刻源与线性中心共同定价

令 $A_0$ 为 [density_reprice](../density_reprice/REPORT.md) 的 8417833 行非常数残差，$A_1$ 为 [candidate3](../density_rise_check/candidate3.json) 中所选的 640 个九阶加 1800 个十阶的有向轨道。源是原第七步试探加第三版八阶试探。$A_1$ 的每个词均在 $A_0$ 的输出域内，两个源在旧试探中来自不同加数。投影域重合不能抹去交叉。可分别选择 $A_0,A_1$ 或 $A_0+A_1$ 作为 $A$。

在 (1) 取 $d_I=\lambda_I-144+k\lambda_I$ 仅对高频行。由 (4)，
$\langle r,\widetilde D r\rangle+u\|r-1+F\|_\gamma^2\le Y_k$。
给任意实 $b_0$ 和零均值多项式 $W$，
\[
 \left|\mu A-b_0+\langle F,W\rangle\right|
 \le\sqrt{Y_k\left({\cal R}(A-b_0-W)+\|W\|_\gamma^2/u\right)} .         \tag{6}
\]
这是把 $\mu(A-b_0-W)$ 与 $\langle r-1+F,W\rangle$ 放入正交直和再做一次 Cauchy。不能同时在此右端扣掉 $c_*$。若只看 $A_1$，取 $b_0=0,W=sA_1$，由于 $F$ 阶数小于 9，得到 $(1/{\cal R}(A_1)+u/\|A_1\|^2)^{-1}$ 作为括号的优化上端。[weighted.py](weighted.py) 比较五个已有 $k$，$k=0$ 的 2440 行合计费用不高于 2.086202。

[center.py](center.py) 用十个基函数 $H^i h_l$，$h_l$ 是 $2H^{-1}V$ 的 $l$ 次部分，基序与 [split.py](../density_resolve/split.py) 相同。第一、二阶乘 100、5000，第三、四阶乘 5，每个 $H^i$ 另乘 $100^{-i}$。$W$ 从此十维加 $A_1$ 中选定。$b_0$ 单独选。对任意该低阶基 $f$，
\[
 \langle F,f\rangle=(zt/u)(\langle Qg,f\rangle
                 +\langle D_{\rm drift}\cdot\nabla\psi-H\psi,f\rangle).
\]
这里 $D_{\rm drift}=B_{\rm phys}+qY$，与频率对角 D 有别。第一项由十方向试探矩阵 d 取行，第二项由上游三点 Wick 表取有向边。[center.py](center.py) 另枚举 847 个轨道的有序核，按全部 48 个群元取不重复轨道。对有序核 $c_I$，归一轨道系数平方是
$|O_I|\,|I|!^2 c_I^2/(\prod n_i!\prod q_i)$，符号取 $c_I$。逐阶核对零至五次频率幂加权二矩。与 $A_1$ 的普通内积均为零。求解器只提议 $10^{-12}$ 网格上的系数，最后 (6) 用有理数直接代入，两端可取不同候选。

|非常数目标|[k=.10](joint.json)|[k=0](zero.json)|
|---|---:|---:|
|旧 $A_0$|[−1.584064,1.357881]|[−1.955388,1.712212]|
|所选 $A_1$|[−2.235024,2.236018]|[−1.936083,1.936761]|
|$A_0+A_1$|[−2.915596,2.690407]|**[−2.881163,2.638665]**|

旧源的常数另保留 [density_reprice/checked.json](../density_reprice/checked.json) 的 center_lo 和六阶残差 r6。最后一行是一次联合收费。不能把第二行再加进最后一行，不能把候选 3 产生的上端用于别的七、八阶输入。固定 $k=0$、合用下端时，(6) 的三个二次项依次小于 .833494、.715200、.405377，预算为 5.251418 以内，仿射平移约 .322215。若完全不使用 $W,b_0$，同一预算给 3.495690 以内。旧频带只在 2440 行里触及 2289 行，19 行属于负频差。$k=.1$ 下 [combine.py](combine.py) 给 $A_0,A_1$ 直接单边交叉的上端 .055355，旧矩阵逆试探交叉上端 .001574。独立使用两者的平方和会漏掉这两部分。已核算模块之外的九、十阶投影、其它反馈及时间分离历史仍未定价，初态、离散步长、开发数据抽样等差额未在此处理。没有新增抽样或轨迹。不能据此重开 Phase 03 或通过 Gate D。

## 4　数值核验

[signed.py](signed.py) 保持 $X=|D|^{-1/2}B$ 的原 $2^{-40}$ 格。对
$y_I=\sqrt{|D_I|}\,A_I/d_I$（此处 $d_I$ 含低频负号），截向零至 $10^{-22}$。旧 $A_0$ 读入带符号的 $10^{-18}$ 正交振幅，已有输入误差直接沿用。新 $A_1$ 取每个系数区间下端作固定近似，平方范按轨道重数、方差和轨道大小精算。区间宽度乘同一正交化因子，按平方和开根乘 $\sigma$ 控制均值差。$W$ 中的 $A_1$ 始终取该固定近似，作为任意辅助多项式，故区间误差只在目标中支付一次。低阶辅助列也用有理振幅平方和符号，普通内积跨越旧谱格时用 $10^{-22}$ 的平方根上下包。跨项若乘数可变号，两端分别保留。对每个方向
\[
 \|c-\widehat c\|\le 2^{-40}\sqrt{N_B}
       \left(\sum_I |A_I|^2/|d_I|\right)^{1/2}
       +\|\widehat X\|_F\sqrt{N_A}\,10^{-22},
\]
其中 $N_B$ 为原谱格条目数，$N_A$ 是该源行数上端。因为 $|d_I|\ge |D_I|$，此式同时覆盖正负两侧。选定 $10^{-18}$ 格逆试解 x，逐方向另计 $\|\widehat c-Mx\|$。对线性组合的系数向量 v，令 $x_v=\sum v_i x_i$，残差上端 $\epsilon_v$ 取每个误差乘 $|v_i|$ 求和，则
\[
 c_v^\top M^{-1}c_v \le
 \left(\sqrt{x_v^\top Mx_v}+\epsilon_v/\sqrt{m_*}\right)^2 .
\]
矩阵只存下三角。核对上三角全零再重建对称块，以 $2^{23}$ 进位拆分矩阵和向量。每个有符号内积小于 $7959\cdot2^{46}<2^{62}$，转成任意精度整数后合并。复算 $k=0$ 时还完整重建 $k=.1$ 的交叉向量并逐项匹配旧回执。两套矩阵共用原频带哈希和正定下端。所有取根上包用整数算术，浮点线性代数仅用于提议。

## 5　复算

仓库根目录执行以下命令。首条读入已存的有理数回执并复核阶数、能量和固定表格。第二条若有现成的 144 带和旧源诊断目录，按顺序传入即可重跑所有新整数核验。最后一条从头重建这两套临时数据，耗时和空间同 [density_reprice](../density_reprice/verify.py)，仍使用已经验证的 [candidate3](../density_rise_check/candidate.py) 作为原始有向行。新一轮投影修改任何上游输入后，都必须重新检查这些行的适用性。

~~~powershell
python -B -X utf8 goal03_dynamic/density_outer/verify.py
python -B -X utf8 goal03_dynamic/density_outer/verify.py --reuse $band $diagnostic
python -B -X utf8 goal03_dynamic/density_outer/verify.py --full
~~~

[fock_probe.py](fock_probe.py) 和 [trial.py](trial.py) 只记录曾测试的无符号分阶收缩，未参与任何证书。对易与绝对值处理仍产生极大的四次乘子价格，因而此处转向归一化、频带支撑与整个受约束二次型。
