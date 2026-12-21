# 单标记六阶反馈的共同输出

第四次漂移前的六阶反馈与低阶主要同号。先对真实有向词求和后，这部分单独的传播估价由 2.58954 降到 .48004 微单位。原三维相机的完整历史仍未闭合，以下只给单一标记 A 的浮点可行性筛查。

[完整推导](METHOD.md)说明所有阶数如何计入。m 是第四次漂移作用以前的输入阶，不含标记 i。与 $m\le5$ 的有符号输出直接合并。对 m≥7 仍用[先前的方向占数](../density_reflect_high/REPORT.md)按输出阶先取三角，随后用同一节点和真实半群的 [charge](../density_lag_sum/account.py) 与 [direct](../density_lag_four/tighter.py) 逐列取小。相同方向跨时用相同根的费用矩阵。前三列再作原有共同处理。

|[回执](checked.json) 的 budgets 字段|输入|联合流|余速|显式中心|总额|
|---|---|---:|---:|---:|---:|
|old|1 至 5|.66088|.06595|.04502|.77185|
|six|6|.37264|.06984|.03756|.48004|
|joint|1 至 6|.96123|.12952|.07577|1.16652|
|seven_nine|7 至 9|5.74087|2.63274|.81658|9.19019|
|all|1 至 9|6.44593|2.73739|.86857|10.05188|

独立分项用于比较，不能再次叠加。真正影响结论的仍是高阶最差方向以及其余未读读数分支。七阶的有向表按完整允许支撑估算超过 9 GB，本轮没有以同一方式展开，详见 [规模分析](METHOD.md)。

## 独立核验

* [audit_high.py](audit_high.py) 逐方向、逐有序新生腿展开含零模、反向动量及重复方向的固定输入，并直接合并相同终词。二范平方与混合内积对 [Gram](audit.json) 的最大相对差小于 $8.1\,10^{-14}$。
* [audit_middle.py](audit_middle.py) 在两种方向、两列不同振幅上用直接逐位置收缩的 [mark.c](../density_lag_sum/mark.c) 核对低阶升六阶、六进六和二者合并的输出能量，结果见 [middle_check.json](middle_check.json)。
* 完整下行输出先作为独立源重算前五阶并逐项与旧表核对，才加入六阶。所有新增与旧源交叉逐节点检查 Cauchy。按实际方向恢复的六阶输出 a 932638 个，d 1786719 个，等于独立 [Burnside 计数](size.json) 的整个支撑。十节点积分及 SVD 尾、数值舍入尚未外包为物理区间。无新抽样或轨迹，未计真实准备和时间步差。

## 复算

在仓库根运行。完整模式要求先按 [单标记第五阶](../density_lag_onefive/REPORT.md) 的条件提供前两次漂移的原始时间列及第四阶终词。可传 `--five` 并指定已有 a5.npz、d5.npz 的文件夹来跳过第五阶输入的生成。新表在独立临时目录完成。完整运行按顺序执行，需预留约 2 GB 临时磁盘。原工作区已分步执行计算，复核使用原临时表及独立短词核验。

~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_onepair/verify.py
python -B -X utf8 goal03_dynamic/density_lag_onepair/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_lag_onepair/verify.py --full
~~~
