# 第三轮八阶试探回到四、五、六阶的实际增量

在[第三轮八阶试探](../density_oct/action3.json)下，同刻真实生成元回到四至六阶的贡献仍需计入。其负一阶范上端分阶为 .258877、.144740 和 .626216 微单位，明显大于[八阶内残差](../density_oct_force_check/r8_3.json)。这是跨阶传递的尺度，不能作为对物理均值的直接上下界。

输入为经[逐行拼接核验](../density_oct_force_check/steps3.json)的 candidate8_3。它含全部 31,142,228 个轨道，向量 $x$ 在 $10^{18}$ 微单位格，未除八阶频率。本表给 $\Pi_{4:6}\mathcal Bx$，用正号接入已有低阶源。无八到七的贡献，也不含八阶内项或试探前的基线。只需计一次。

* [四、五阶表](../density_eight_low/returned.json.gz) 按[闭合删除算法](../density_eight_low/PROOF.md)计算，存 11,527 行，每行是规范词十六进制串及 $10^{28}$ 格整数下端和上端。[实算](../density_eight_low/checked.json)有 28,879,846 次传递，两阶合计负一阶范小于 .296592。再消元一次的比较高斯中心在 $[-.1743150747742244854013725415,-.1743150747742244854013725275]$。直接并入表后不得再加该常数。
* [六阶表](rows.gz) 按[无碰撞编号算法](PROOF.md)计算，输出尚未除六阶频率。[实算](checked.json)有 882,018,096 次传递，165,966 个输出轨道覆盖所有 7,649,598 个原始方向。最大半径为 $10^{18}$ 格的一格，二范小于 7.123880。每条记录按小端 6s2x16sQQ 读，第三、四字段分别为半径和笔数。两份表的分支计数均与事先按不动词计算的数量精确一致。

## 逆向有理复核

[backcheck.py](backcheck.py) 对每阶取负一阶范平方贡献最大的轨道与纯零模轨道。固定原始输出 J 反推带标号闭合删槽，六阶另枚举 J 中每个不同值 t，删去一条 t 后附上总动量为 t 的三元组。每种旧槽多重集 A 对原始前像 H 的位置数为 $\prod_i\binom{m_i(H)}{m_i(A)}$，不再对新腿 t 乘额外重数。固定的原始目标使用换算系数 $o(J)/o(H)$。按 A 中每个位置逐个调用[原位点积力核](../cubic_control/lift.py)，使用整数化有理频率，向外取整到 $10^{46}$ 格。此计算不使用前向的三元组压缩公式、壳系数高半积或原始闭词的直接编号。

[反推结果](backcheck.json) 涉及 10,549 个不同八阶输入，六条独立区间均被前向结果包含。这是定向代数检查，未逐行用第二套算法计算全表。全部计算对确定性试探向量进行，不新增样本、轨迹或时间离散误差。

已有上游临时文件时，在仓库根只读复算如下。

~~~powershell
$hash = (Get-Content -Raw -LiteralPath goal03_dynamic/density_oct/action3.json | ConvertFrom-Json).sha256
$file = Join-Path $work 'candidate8_3'
python -B -X utf8 goal03_dynamic/density_eight_low/project8.py $file $hash
python -B -X utf8 goal03_dynamic/density_eight_six/transfer.py $file $hash
python -B -X utf8 goal03_dynamic/density_eight_six/backcheck.py $work
~~~
