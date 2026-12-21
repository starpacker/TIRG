# 低阶 OU 标记送回同刻后的误差

在原三维连续盒，低阶标记与原六阶静态源的抵消在加入数值保护后仍然保留。合计六阶负范从未保护的 .27977740 改为至多 .28001746。以下仍然只覆盖首次标记中的 OU 部分，无第四次力、时间求积、初始律或离散化的认证。

## 使用方式

取 [checked.json](checked.json) 的 negative 作为同刻六至十阶负范上端。原同刻中心下端再减 center_loss 和 fee，同时保留 [原同刻](../density_exact_end/bounded.json) 的 low_fee。不要另加旧 move5 的 shift 或低阶残差，不要再次补 .000239 和 .000138。送至静态以外的 OU 误差按 [density_ou_guard](../density_ou_guard/PROOF.md) 计入三壳标记表。各数值均为原微单位。

|六阶|七阶|八阶|九阶|十阶|扣除中心|另付低阶|
|---:|---:|---:|---:|---:|---:|---:|
|.28001746|.63468127|.96638091|.20368458|.24227498|.007297173|.000016656|

## 固定试探与整数复算

每个方向 W 的一至四阶采用 [direct.py](../density_insert_contact/direct.py) 的旧实频二进制表，第五阶为 [actual](../density_insert/actual.py) 的无接触九点表。相机代表方向分别为 a,c,d；立方群大小 48，方向轨道大小 6,24,12。对任意这些多项式，由真实稳态密度的分部，
\[
 \mu(D^-_i W_i)=\mu(2q_i:X_iW_i:-D_iW_i).
\]
高斯伴随项只产生一条腿。右端求和取三方向的和，沿用 [原标记定义](../density_mark_project/REPORT.md)，每个方向已含所有等价曝光词及符号。送至同刻时可平均整个立方群。方向 i 的词 H 的稳定子轨道和为 \(a_{i,H}\)，方差 \(\nu_H=\prod_x m_x!q_x^{-m_x}\)，其在全部三方向共用的向量平方范中贡献
\[
 e_{i,H}=|a_{i,H}|^2\nu_H\,|\operatorname{Stab}(i,H)|/48 .
\]
这就是固定 i 的高斯平方范除以方向轨道大小。理由是旋转后的向量槽按被删 i 归类，每个不同的 \((i,H)\) 群像只出现 \(|\operatorname{Stab}(i,H)|\) 次。把原轨道系数全部取绝对值后这个向量范也不变。

[eighth.py](eighth.py) 逐条核对动量、词序、稳定子最小代表，原 actual 的三个 SHA256 以及一至四阶旧比较表。第五阶 356,919 条输入。以 \(2^{190}\) 乘原二进制系数转成精确整数。按词长和排序后的壳号分组，对每组的整数平方乘重数及稳定子因子后累加，最后再乘方差的有理分母。令 \(E_i(K)=\sum_{|H|=5,\ \sum_{x\in H}|x|^2=K}e_{i,H}\)。八阶新增仅可能来自三次力的纯产生。旧五腿合动量唯一决定 i，先保留新三腿的次序，
\[
 N_8^2\le\frac{8!}{5!}
 \sum_{i,K}E_i(K)
 \sum_{j+k+l=i}\frac{1}{36q_jq_kq_l[8\cdot 2.974+9(K+|j|^2+|k|^2+|l|^2)]}.
\]
这是先分别对称化旧五腿和新三腿，最后省略共同对称投影得到的上端。最后投影与频率对角权交换。内和保留有序重复腿；上式没有反射、经验拟合或丢弃。所得新增负范至多 .1635027345465162694217，原 raw5 浮点值小约 \(5.2\cdot10^{-14}\)。同原八阶以三角不等式合并，九、十阶无新增。

[projected.py](projected.py) 按 [旧算法](../density_mark_project/run.py) 重建 live 低阶行和试探，确认原 low 的 before、after、delta 双列逐位复现。trial.gz 存 11,593 条低阶行及原顺序的 11,592 条控制，均为 32 字节的标签和三列 binary64。只使用第一列 live。直接按 \(2^{190}\) 转成整数，在 [整数投影算子](../density_patch/staged_transfer.py) 上复算
\[
 p_{\le5}=\mathrm{live}_{\le5}+\Pi_{\le5} L\psi .
\]
矩阵含 2,509,761 个非零元。中心以精确有理数夹住，余下逐词采用完整群轨道方差除以总 OU 频率的负范，得上端 \(7.734\,10^{-13}\)。各阶 \(\nabla\psi_m\) 的平方范为 \(\sum_H \lambda_H\nu_H|\psi_H|^2/o_H\)。这两项用整数分子逐项在 \(10^{-62}\) 格上向上舍入，平方根取 \(10^{-24}\) 格。控制只作固定多项式，恒等式来自 \(\mu L\psi=0\)。

## live、控制与有符号 Gram

沿用 [drive.c](../density_full_drift/drive.c)、[move.c](../density_mark_project/move.c) 和原 [move5.json](../density_mark_project/move5.json) 的六、七阶交叉回执，本次不再生成 2,527,154 条高阶轨道。下述外包以原回执按这些确定性程序生成、相同 live 控制和 IEEE binary64 最近舍入为前提。自检旧 G00 与独立旧账的差小于 \(10^{-12}\)。保留 Gram 交叉的符号，避免把原源和新增完全拆开。

对每个标记词，程序新增固定末槽 i。一次顶点选去 i、另外 s 条旧槽，并产生 b 条新槽，\(s+b\le3\)。只有含 i 的删除集合对 live 列有贡献，系数为
\[
 -a_{i,H}\frac{(s+b)!}{\prod_xm_x(J)!}\ b_{s+b}(-C,J)\prod_{v\in C}q_v^{-1}
\]
且新腿 J 合动量为 \(i+\sum C\)。C 是 H 中去掉的 s 个位置。零、一次 Wick 力包括常数和迹修正，二次力用两入腿动量和的模长反推点积，三次为 \(-1/6\)。按原纯产生或收缩次数枚举，无额外阶乘。控制高端只用 \(\nabla\psi\) 与力相乘。其符号与负的 W 顶点相反。

对一个固定输出轨道、长 n，反向固定一个群像和 b 个新位置。令 \(m=n-b+s\) 为输入 W 词长，须在 1 到 5 之间。固定一个方向后，若 s 正则前 \(s-1\) 个被删波矢可自由选取，最后一个由动量决定。还原多重集后至多 \(\binom5s\) 个位置子集。故非零项加法深度至多
\[
 48\left(3{\bf1}_{n\ge2}+\sum_{b,s}3\binom nb 123^{\max(s-1,0)}\binom5s\right).
\]
首项来自伴随纯产生。高阶控制另加 \(48\sum_{b=2,3:\, n-b+1\le5}5\binom nb\)，没有收缩。零项加法不改变浮点值。八个输出阶 0 到 7 的最大计数为 22,320,576。使用放宽的 \(u=2^{-52}\)，累计深度不超过三千万另加 500 步时 \(\gamma_d=du/(1-du)<7\cdot10^{-9}\)。常数及线性核的绝对准备误差各低于 \(10^{-12}\)，因为 123 项公式的绝对项和小于 10，路径不足 200 步。精确值模分别大于 .001、.00005，二次系数距零也超过 .01。因此含系数、乘除和累加以 \(4\cdot10^{-8}\) 乘各路径模之和外包。

[account.py](account.py) 令 \(V_m^2=\sum_{i,|H|=m}e_{i,H}\)，普通乘法用 [全力 HS 范](../density_pre_exact/transfer.json) 及
\(\binom ms\binom ds s!\sqrt{(m+d-2s)!/(m!d!)}\)
控制 d 次力与 m 阶原词的每一收缩。逐元素取模保持两侧平方范；最后对称化前的 Cauchy 界仍适用。伴随另加 \(2\sqrt{47.974(m+1)}V_m\) 到 m+1 阶。低阶的误差上端为
\[
 \epsilon_0+\sqrt{\mathcal E}\left(\|p_{1..5}\|_{-1}+
    \sqrt{\sum_{m=1}^5\epsilon_m^2/(2.974m)}\right),
\]
其中 \(\epsilon_m\) 由上述相对倍数乘逐阶包络，\(\mathcal E\) 采用 [R=144 上端](../density_high/summary.json)，无需依赖更紧的后续约束。六、七阶的新增负范误差以相同公式加上控制的高阶路径并除以 \(\sqrt{2.974m}\)。

Gram 每个乘积带 \(w_H/\lambda_H\)。轨道数小于 253 万，乘除及权准备远少于 500 步，故对 \(G_{00}+G_{01}+G_{10}+G_{11}\) 的平方误差，用 \(2\cdot10^{-9}(\sqrt{G_{00}}+\sqrt{G_{11}})^2\) 足以覆盖各列自身及交叉的舍入，交叉绝对贡献用 Cauchy，正对角的逆向放大至多 \(1/(1-10^{-9})\)。此处 G00 已含旧表逐行的 full+updated，相关舍入同样包含在单项深度内。再恢复 [旧源路径外包](../density_full_drift/enclose.py) 的 .000239 和 .000138。其依据是原实现逐阶以原表范上端加路径误差组成 high，逐项确认这些保护均大于 high 减去原表平方和的平方根。旧低阶费须由主账继续保留。

## 复算

默认只读，不写旧文件。第三条依赖原整数算子。第四条额外逐词使用原始插值缓存。若在新目录重建 trial.gz，使用 projected.py 加工作目录参数及 --refresh，文件已存在时拒绝覆盖。

~~~powershell
python -B -X utf8 goal03_dynamic/density_ou_static/eighth.py
python -B -X utf8 goal03_dynamic/density_ou_static/account.py
python -B -X utf8 goal03_dynamic/density_ou_static/projected.py
python -B -X utf8 goal03_dynamic/density_ou_static/eighth.py --work $work
~~~

本页没有引入抽样、确认集或新物理轨迹。上述传递不能替代其他误差项，亦不判定重开或 Gate D。
