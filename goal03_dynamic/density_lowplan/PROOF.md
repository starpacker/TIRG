# 在原控制列上加入六次反馈的低阶返回

[返回表](../density_self/returned.json)包含原六至八次源降到二至五次的投影，另含六次反馈试探落回同样次数的贡献。它们与[同刻及末端公共源](../density_overlap/PROOF.md)在同一稳态边缘上，应先合并系数再付高斯代价。以下统一使用 $10^{-6}$ 为均值和范数单位。六次反馈的高阶余项、其他高阶源及动态历史没有自动计入本表。

## 规模和列选择

[coverage_src.py](coverage_src.py) 从旧 9010 个控制原像和 11591 个返回源作字节串交集。对每个词 H 取
$$
 \omega_H=\frac{\prod m_i(H)!}{|[H]|\lambda_H\prod_{i\in H}q_i}.
$$
返回源中 2、3、4、5 次分别有 10、48、667、4776 个轨道已有相应控制原像。其余 6090 个合计输入负一阶范数约 .07074，约 .07038 来自五次。按区间绝对上端乘 $\sqrt{\omega_H}$ 的降序列出缺失项，补前 100、300、500、1000 个原像后，未覆盖输入范数约为 .0384、.0239、.0170、.00952。若新增全部，需要再枚举约 2440 万个未合并三次顶点候选。[预算](coverage.json)中的未覆盖输入量只衡量选列前的支撑，实际控制仍会产生其他次数的费用。这里采用零新增列。

## 稀疏试探

[propose_join.py](propose_join.py) 读 [source.py](../density_overlap/source.py) 定义的 256 个分桶。原始 32 字节记录由 14 字节规范动量、2 字节列号、16 字节带符号定点数组成。补充返回源列后，得到 8,417,834 行、9012 列、39,615,763 个存储项，含常数行、原始源和返回源两列。全部旧列的升降阶输出保留。对非常数行乘 $\sqrt{\omega_H}$，常数行另存为线性函数。比较高斯轨道的稳定子先利用各有符号轴置换后的字节立方和筛选，所有候选仍按完整排序字节判等。矩阵使用双精度 CSR，通过 $X^\top(Xz)$ 作乘法，无须存储 $9012^2$ 的稠密 Gram。

令 C 为前 9010 个加权列，y 为两源行向量之和，常数项为 $b+g^\top x$，并记 $G=C^\top C$。试探目标是提高
$$
 b+g^\top x-\eta\|Cx+y\|_2,\qquad
 \eta=.58\sqrt{154.964217435916632}.
$$
系数 .58 只用于选方向，不可用于物理费用。取
$$
 x_0=-G^{-1}C^\top y,\quad v=G^{-1}g,\qquad
 x=x_0+\frac{\|Cx_0+y\|_2}{\sqrt{\eta^2-g^\top v}}v .
$$
这由 $Cx_0+y$ 垂直于列空间后的一维优化给出。前提是 G 可逆且根号内为正。求解器以旧试探为起点，列对角归一化后共轭梯度近似求解两次。浮点前提、收敛和最优性均不用于证明，只有[冻结的有符号系数](trial.json)以 $U=10^{25}$ 的整数进入复算。

## 整数验证

[reprice.py](reprice.py) 沿用[原整数验证](../density_overlap/exact.py)。对每个 H，旧源下端记作 $s_H$，单位 $P^{-1}=10^{-31}$，宽度不超过 d 格。返回的端点 $[a_H,b_H]$ 使用 $10^{-28}$ 格。于是合并下端为 $s_H+1000a_H$，宽度至多 $d'=d+1000\max_H(b_H-a_H)$。若 H 先前没有源记录则以 $s_H=0$ 新增一条。分桶时每个 H 的源只产生一个合并后的下端，求和位置与旧控制列相同。对旧控制列下端 $v_{Hi}$ 与有符号格点 $u_i=Ux_i$，令
$$
 z_H=\left\lfloor U(s_H+1000a_H)/P\right\rfloor
   +\sum_i\left\lfloor u_i(v_{Hi}+1_{u_i<0})/P\right\rfloor .
$$
真实合并系数乘 U 落在
$$
 [z_H,z_H+\epsilon],\qquad
 \epsilon=9011+\left\lceil\frac{\sum_i|u_i|+Ud'}{P}\right\rceil .
$$
所有非恒定词都按 $(|z_H|+\epsilon)/U$ 收费。可选输出 128 个带符号分桶供谱投影，格式与原程序相同。输出中带符号振幅使用有向上端的大小，重用时仍需处理上述舍入宽度及谱格点误差，不能将其作为精确实数系数。

## 结果

整数[回执](checked.json)核实返回源中 11,586 行已有源记录，另有 5 行只有旧控制记录。合并后的源共有 647,631 行，宽度不超过 14846314165743 格，$\epsilon=14855327$。元数据中的 size、inputs、nonzero 沿用旧分桶的字节数、原始同刻输入数及其非零数。逐行付费涵盖全部 8,417,833 个非常数输出，结果为
$$
 \begin{aligned}
 -6.7295057837206059523859&\le \gamma X\le-6.7295057837206059509003,\\
 \|X-\gamma X\|_{-1}&\le .3257568320538519856419,\\
 \|X-\gamma X\|_2&\le4.5062116449911751543894 .
 \end{aligned}
$$
这里 X 表示合并再加控制后的多项式。以原[密度梯度上端](../density_high/summary.json)直接比较，费用至多 $4.0551716925280996412335$。未用试探中的折扣系数 $0.58$。七次输出贡献的负一阶平方费约 .05183，是最大单层。[独立检查](low_checked.json)核实 1,364,478 个低阶项及全部 11,592 个非常数低阶谱格点。

## 独立复查和复算

[low_check.py](low_check.py) 从所有旧桶的第六字节是否为填充符独立筛选总次数至多五的原记录。将负系数项改写为 $u_iv_{Hi}+\min(u_i,0)$，先在整格相加，并与逐项下取整的结果比较。未下取整的有理和相对逐项下取整的差在零至该行项数之间。源在此处按完整词直接合并。对每个输出词，再用 48 个不同轴变换的完整排序像集合计算轨道大小，复核常数区间及所有低阶的谱格点整数。它独立验证落回项可能直接改变的源行，较高次数的控制列反馈由主整数程序覆盖。

在仓库根执行下列命令。若已有[原 9010 列生成器](../density_overlap/source.py)的分桶目录，可直接指定该目录并跳过生成。命令中的新输出目录必须独立且未包含 d0 至 d127 或 top.json。浮点提议为可复现的选方向过程，验证直接使用本目录冻结的 trial.json。

~~~powershell
$ov = (New-Item -ItemType Directory -Path (Join-Path $env:TEMP ([guid]::NewGuid().ToString()))).FullName
$residual = (New-Item -ItemType Directory -Path (Join-Path $env:TEMP ([guid]::NewGuid().ToString()))).FullName
python -B -X utf8 goal03_dynamic/density_overlap/source.py $ov
python -B -X utf8 goal03_dynamic/density_lowplan/coverage_src.py
python -B -X utf8 goal03_dynamic/density_lowplan/propose_join.py $ov | Set-Content -Encoding ascii (Join-Path $residual 'proposal.json')
python -B -X utf8 goal03_dynamic/density_lowplan/reprice.py --scratch $ov --diagnostic $residual
python -B -X utf8 goal03_dynamic/density_lowplan/low_check.py $ov $residual
~~~

只需整数总费用时，直接执行 python -B -X utf8 goal03_dynamic/density_lowplan/reprice.py，将在临时目录重建列并自动清理。带 --scratch 的模式使用原已验证列的宽度和规模记录，要求分桶来自相同生成器和相同的输入。

无新抽样、确认集访问、轨迹或时间步替代。这里的费用是物理稳态同刻项的部分费用，尚未合并高阶余项、其他历史、启动与时间步误差。
