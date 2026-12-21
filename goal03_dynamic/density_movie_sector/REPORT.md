# 对称性和观测历史对相机方向信息的共同限制

**单一三维连续稳态开发盒中，若用同方向独立重启的五帧电影将等先验平均判错率降至 20%，A 至少需 630 段，B 至少需 595 段。** 这是两个必要条件。它们既不决定哪台相机更好，也不能把连续长轨迹切成独立样本。

## 同一上界内整合三项改进

沿用[五帧上界](../density_movie/REPORT.md)的原相机、曝光 \(T=.016\)、固定驱动 .02 及全部数值与正则性条件。将当前可见状态记为 \(Y\)，过去和当前可见记录记为 \(\mathcal Y\)。引入另外一个对称方向只用于二次型的上包，实际的滤波、后验和检测都只有原相机。

* [两个不交对称方向](../density_visible_sector/PROOF.md)共享一次相对密度的二范。保留 B 的可见三角及其交叉项。显式二次流的同刻投影上端降为 A .010451、B .015346。
* [预测差的核](../density_history_center/PROOF.md)包含所有当前可见函数。对正反漂移分别扣掉高斯可见均值，再加 \(17Y/40,23Y/40\)，两处历史差完全不变。同刻流沿用前一项。
* [固定总动量的矩阵收缩](../density_history_schmidt/PROOF.md)以 \(\sqrt{\mathrm{tr}(MM^\top)^2}\) 代替 \(\mathrm{tr}(MM^\top)\)，根号内指 \(\mathrm{tr}[(MM^\top)^2]\)。保留 4–6 阶核的多个独立方向，控制历史四次矩所需的八次矩。138 个小动量块独立复核。

[合账程序](refit.py)首先复现旧结果，再同时代入新的显式投影和四次矩价格。后两份历史回执自带的 KL 列仍用旧同刻价格。这里取它们的原始范数，重新共享余速预算并在 128 个格上取上确界，得到 \(4{\rm JS}_{\rm vis}/T\le R_*\)。用[原始后验曲率族](../density_prefix_cut/PROOF.md)对每一行计算 \(T(R_* /(1-a)+e_a)\)，保留最小上包。下表每列独立向上显示。

|量|A|B|
|---|---:|---:|
|同刻流单列|.021809|.028672|
|历史增量单列|.045025|.044275|
|共享后的 \(R_*\)|.057011|.061813|
|曲率分配 \(a\)|.020|.019|
|主项，nat|.000930789|.001008148|
|尾部，nat|.000391040|.000392050|
|总 KL 上端，nat|.001321828|.001400197|

由反序翻转随机化和二元数据处理，独立重启数需满足 \(nI\ge .6\log4\)。按[未取显示位的回执](result.json)上端向上取整得开头结论。没有证明可达性。

## 条件区间及决策

沿用[原下端](../density_stationary/REPORT.md)，得到
\[
 I_A\in[5.3103318790\,10^{-15},.001321828],\qquad
 I_B\in[2.5346051371\,10^{-6},.001400197]\quad{\rm nat}.
\]
按完整精度，\(R=\log I_A-2\log I_B\in[-19.726838,19.142206]\)，宽度上端由 39.713948 降至 38.869043。A 的对数跨度独占 26.240383。上端改善不足以辨别预注册斜率。该结果没有把近四维一圈差异代入三维。

本轮新增抽样为零。继承包含比较账的条件失败上端 .01603135127514，以及上游大表的浮点假设。隐变量用解析不等式上包，历史和后验强尾均已计入，没有估计归一化常数或用经验内外积分代替总体。连续启动、离散 MH 启动和稳态的比较差仍跨零，见回执 initial、direct 及上游时间步账。连续启动 R 宽度无穷，原 MH 启动仍为 22.185288 以内。没有控制临界尺度间的初始化与步长外推。判定 INCONCLUSIVE，确认保持封存。

~~~powershell
python -B -X utf8 goal03_dynamic/density_visible_sector/check.py
python -B -X utf8 goal03_dynamic/density_visible_sector/verify.py
python -B -X utf8 goal03_dynamic/density_history_center/verify.py
python -B -X utf8 goal03_dynamic/density_history_schmidt/verify.py
python -B -X utf8 goal03_dynamic/density_history_schmidt/refine.py
python -B -X utf8 goal03_dynamic/density_movie_sector/refit.py
~~~
