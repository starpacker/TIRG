# Goal 03 Final 复核入口

[最终判定](../GOAL03_FINAL_REPORT.md)为指定核失败，三维物理未定。到此停止，不自动重开。输入基线是研究分支 research/phase03-dec13 的 2d2c7006b190581177e8b69565acce7f021ea188。

## 如何重放

在包含本目录的提交根目录运行。实际环境为 Windows、Python 3.10.11、NumPy 2.2.6、SciPy 1.15.3、mpmath 1.3.0，作图另需 Matplotlib。不要用优化模式关闭断言。单线程，在 PowerShell 中执行

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
python -B -X utf8 goal03_final/verify.py --hashes
python -B -X utf8 goal03_final/verify.py
python -B -X utf8 goal03_final/verify.py --full
~~~

* 第一条核对 SHA256SUMS 列出的输入、源码、结果及文档。清单本身由 Git 校验。文本按仓库原始字节，保留原 CSV 行尾。
* 默认命令核定 23 项包内散列，检查门和整程符号、有限有理对照、三维总体不等式、独立几何计算及 CSV 的精确奇化。已另在独立目录从指定 Git 对象提取所需的六项历史输入，复制本轮计算包，运行默认命令并全部匹配。不依赖本机未提交的历史算法。
* 完整命令须提供本仓库的提交历史，含 7f0f645 和 2d2c700。另重放随附脚本到临时目录、核对导出权重、独立积分 375 组 OU 形状，执行 audit.py --hashes --verify、fifth_suite.py 以及 transfer/replay.py --full。完整命令在原工作区执行通过，期间基线追踪文件无改动。旧日志按本次环境核对文本，跨 BLAS 和平台的显示差异需区分于断言失败。未运行重建所有 128 块的可选 fifth_suite.py --cold。原静态保护和读数条件没有因本轮复核而消失。
* 可选运行 python -B -X utf8 goal03_final/figure.py 以重绘 bounds.png。绘图环境影响像素和 PNG 元数据，重绘前先验散列。图中数值来自 certificate.json 和 transfer/results.json。

## 证据索引

| 文件 | 内容 |
|---|---|
| [物理转移](transfer/AUDIT.md) · [逐项误差](error_budget.json) | 三律、步长和初态差、抽样与多重性、截幅、数值条件。null 表示尚未核准 |
| [核与几何下限](PROOF.md) · [数字](certificate.json) | 两臂试探、相关矩 0–16、四矩、缺口、传播与生效条件 |
| [独立脚本](independent/check.py) · [数字](independent/results.json) | 球内质量法与粗熵法，单独核对成本结论 |
| [多时矩](MOMENTS.md) · [数字](moments.json) | 真实律的同时外包、B 场反号限制 |
| [形状与泄漏](shape/PROOF.md) · [独立 OU](shape/independent.json) · [真实律约束](shape/physical.json) | 条件 Gram、时间平移、范数球与高斯匹配区别 |
| [原脚本](../TIRG_shape_check.py) · [输出](ou.txt) · [CSV](ou_weights.csv) | 仅用于对照和选向，未把历史数据用于确认 |
| [原包控制](control.json) · [基础审计](audit.txt) · [端点复算](fifth.txt) | 原始门、八部开发记录配置、16 项程序回执 |

## 工作区及停止点

2026-12-20 本地时间 20:21 接受本轮任务，20:30 复现随附权重与基线散列，20:35 前通过端点复算，20:48 前通过完整驱动复核。各阶段没有为消耗预算继续优化。无新轨迹、无付费资源、无确认集访问。用户任务原件 TIRG_Goal_03_Final.md 保留在本机，SHA256 为 fa1a04d195193f5a661b228c73a71ddfca2204f6bd2f5eb1e2de75bf042b87dd。原作者提供的 TIRG_shape_check.py 随研究分支保留原字节。

开始时的 209 个未追踪文件及历史 FFT 标准输出另存于仓库上一级的 TIRG-2d2c700-untracked-20261220.zip，含本地 MANIFEST.txt，逐项核验。整包 SHA256 为 c9231a55f005c928117067d0dbfe6294a2d97849b2a94b11965f1f746679a3d3。本地历史矩阵、临时目标与试验文件没有纳入远端提交。[FFT 失败行](legacy_fft.txt)只作负结果留档。本轮未从该实现取数。
