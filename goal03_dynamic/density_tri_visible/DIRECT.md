# 真实速度在完全可见三角上的投影

在原 B 相机的三维连续主动稳态下，以[三角场定义](PROOF.md)的 J 作测试，[物理区间](direct.json)为
\[
 .004763437662327521253485 \le
 \mu[J\cdot Ov]\le .004938862848635212224814 .
\]
这里 \(v=B-\nabla\log\mu\) 是完整稳态概率流速度。本项含余速，和二次场投影有区别。

## 1　移去真实得分

在完整实状态空间上把 J 的未观测行补零。令 \(x=X-.824e_0\)，\(Q=\mathrm{diag}(q_i)\)，\(D=B+Qx\)。对每一可见复模，J 的输出仅依赖另两模，故 \(\operatorname{div}J=0\)。又
\[
 J\cdot Qx=0 .
\]
确实，设有向三角 \(H=((1,0,0),(1,1,0),(-2,-1,0))\)，\(i,j,k\) 遍历其三腿，\(a_i=4b_{-i,j,k}\)。由 [核公式](PROOF.md) 两两消去得 \(\sum_i a_iq_i=0\)，这里的 4 来自两种输入顺序与一对共轭三角。于是 \(J\cdot Qx=(\sum_i a_iq_i)\Re\prod_{i\in H}x_i\)。
对 J 乘半径 R 截断后分部，边界项由 \(R^{-1}\mu(|J|1_{|x|\ge R})\) 的常数倍控制。真实稳态多项式矩有限，原速度二矩有限，所以 \(J\cdot\nabla\log\mu=J\cdot(B-v)\) 可积。取极限得
\[
 \mu[J\cdot Ov]=\mu[J\cdot OB]=\mu[J\cdot OD]. \tag{1}
\]
这是积分等式，未将真实速度逐场代为 D。

## 2　两种源的独立重建

[current.py](current.py) 先遍历每个可见输出上的 J，再乘相反输出的 D。D 只有一、二、三阶的中心 Wick 力，二次有序系数是
\((q_i+q_j-q_k-44.174)/100\)，三次为 \(-1/6\)，一次为[真实线性差](../cubic_control/lift.py)。两 Wick 核相乘只作跨核配对，允许重复标签，最后作立方群平均。得到常数 1 行、二阶 3 行、三阶 36 行、四阶 68 行、五阶 1412 行。

[marked.py](marked.py) 从原三角单词出发，按每条腿用[带标签生成元](../density_phase_audit/expand.py)只作用这一个微分槽。令 \(c_i=-.412-.18\,j\cdot k\)，则
\[
 a_i=4\left(c_i-\frac{\sum_\ell q_\ell c_\ell}{\sum_\ell q_\ell}\right).
\]
三角无相反腿，使用上述 \(a_i\) 合并三个标记微分，线性 OU 部分逐场消去，剩下的就是 (1) 的实部源经群平均。两种实现对[所有 1520 行](marked.json)以精确分数比较。常数与高斯下的 \(\gamma |J|^2\) 完全相同。

## 3　五阶稳态校正

沿用[稳态修正式 (2)](PROOF.md)及该处的密度范半径。此处对 11592 个一至五阶守恒轨道使用[固定试探](direct_trial.json.gz)，系数为所存整数除以 \(10^{28}\)。它由[压缩生成元](../density_patch/staged_transfer.py)的 GMRES 提议给出。所有源系数均以真实分数重建，浮点提议不直接用于断言。

[direct.py](direct.py) 对常数至五阶用[整数矩阵](../density_patch/operator.gz)完整回乘。其分母和上一节的整数生成元相同。试探的所有偏差直接并入残差。漂移最高三次，所以剩下的只有 \(4\to6,\ 5\to6,\ 5\to7\) 三类，全部为无收缩升阶。使用[整数升阶程序](../density_patch_exact/lift.c)在每个规范输出词上先合并三类，再以 \(150000\times10^{28}\) 为分母，按
\[
 \sum_H \frac{m_H |a_H|^2}{o_H\prod_{i\in H} q_i}
\]
逐项算入。每项在 \(10^{-54}\) 格向上舍入，128 位整数乘和均检查溢出，最终平方以任意精度整数计算。按[完整轨道计数](../density_phase_audit/counts.json)核对六、七阶 165966 和 2361188 个轨道及各自定向数。再对各阶各零腿数的非零最大振幅词共 13 行按[逆向拆分](../density_patch_exact/verify_lift.py)核对。源和生成元乘法没有更高阶遗漏。

常数约 .00485115025548，前五阶每阶二范均小于 \(3\,10^{-16}\)，六、七阶分别小于 .000152350 和 .000139087。联合密度价格小于 .000087713。若 \(S=E(Ov\mid Y)\)，则 \(\mu[J\cdot S]\) 就是页首给出的量，所以
\[
 \mu|S|^2\ge\frac{(\mu[J\cdot Ov])^2}{\mu |J|^2}.
\]
若另有 \(\mu|S-J-cY|^2\) 上端且 c 为对称矩阵，由稳态 \(\mu S\cdot cY=0\)，可直接使用
\[
 \mu|S|^2=2\mu[J\cdot Ov]-\mu|J|^2
          +\mu|S-J-cY|^2-2\mu J\cdot cY-\mu |cY|^2 .
\]
这个式子只在相同 c 和相同实正交规范下使用。

当 c 在每对共轭指标上取相同实系数 \(c_i\) 且对角时，
\(J\cdot cY=(\sum_{i\in H}a_i c_i)\Re\prod_{i\in H} x_i\)。
[angle.py](angle.py) 对该三次词只用一次
\(f=W_H/\sum_{i\in H}q_i\) 校正，代入同一个密度不等式，
得到[角矩区间](angle.json)
\([-0.000101134973092449427586,-0.000013569963023906188847]\)。

## 4　复算

在仓库根目录运行，依赖与原整数升阶程序相同，保留断言。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_tri_visible/marked.py
python -B -X utf8 goal03_dynamic/density_tri_visible/angle.py
python -B -X utf8 goal03_dynamic/density_tri_visible/direct.py
~~~

以上是连续稳态的固定盒物理界，未新增抽样或读取轨迹、确认集。未处理非稳态启动、数值积分时间步和临界参数，不能从单时投影直接识别 KL 标度。
