# G 终审 01 — 全新稀疏目录独立复现与完整证据账本

2026-12-31 19:00 左右（上海），在全新目录由 GitHub 精确不可变来源复制实际范围内全部必要文件（没有复用原执行目录、没有新增物理轨迹）。两类源码分别来自主线冻结前一 commit `00fc3923e2b03556e42c882790c00d6dfefaee78` 和协作独立分支 commit `7e25e493287d20f15c5227a8a7d91768010af3e1`。不合并协作分支，不打开确认集。全部输入相对路径和 SHA-256 见 SOURCE_MANIFEST.sha256（119 文件）；协作 manifest 20/20 上游已存 receipt 逐字节核对是自动流程第一项。

## 1. 独立协作全量算术回放

从协作 commit 取 `final_20261231/ANALYTIC_ASSIST/replay.py`、其80个测试入口及辅助模块、INPUT_SHA256 的20个 upstream JSON。标准 Python 运行
```
python -B final_20261231/ANALYTIC_ASSIST/replay.py .
```
**80/80 入口全部通过，包含5项决定统计量单测；20/20 上游 receipt SHA-256 完整匹配。** full_replay.txt 是真实命令输出。其中最重要的实际 R3 原 continuous stationary five-frame 按原 archive 风险/边界：
- 新的终端价格逐项重算 A≤50.166842<50.730700≤B μnat，旧 posterior price 四个切点都不能排序，未隐瞒旧 FAIL；
- A 28230 部最优 error 下界 >.200030，B 28200 部可执行判别上界≤.199920；故严格窗口次序；
- 单条稳态 trajectory 20 工程时间间隔 TV<3e−6，仍有 N_B≤28200<28231≤N_A；
- 各真实条件 drift、score、频谱及固定负质量阈值算术核验通过，但不等于证明深固定负质量已排除或真实临界族存在。

R139另独立重跑协作最新显式5个脚本（固定小负质量窗谱/LS/有限盒格点误差），5/5 PASS；未重复添加进80项计数。

## 2. 主线实际定理的数值证书回放

在上述全新目录从主线取 R127、R122、E/F 代码与原已存小 NPZ（anchor.npz，仅原已归档证据），以同一上游 JSON 和 NumPy/SciPy 确定性执行。main_replay.txt：
- R127：A 白化短窗系数上界 8.6663320682、B 下界 9.6278735379，五帧×20给 173.3266413646 与192.5574707584，比例>1.11095。
- R122：原 R3–8 的精确有限球总 EPR rational certificate 重放，CERTIFICATE.json **字节一致**。
- E：静态非高斯两格点 16/16 条、有限真时滞两生成元 40/40 代码复跑的 JSON 均和仓库 receipt **字节一致**。
- F：M2 even-curvature 10/10 JSON **字节一致**；M3 实际 local adaptive cone λ=.1 四边 affinity 的 Python 独立路与原 JS receipt 数值一致。
主线日志也不代表实际 Phase04/05 新物理确认；E/F 示例采用静态 quadrature 和有限矩阵指数（确定性代数），没有物理采集。R122 的真实 population EPR 小盒严格下界是解析证书；R132 的大盒常数另在 proof 中给出。R127 是 h→0 的局部观察信息，不等同 .004、更不等同 ξ exponent。

## 3. 审计限制与复现

这次独立执行覆盖全部选定 scripts 和20上游 JSON 证书，而**不是**原历史数千 raw trajectory blocks、全部数值区间以及原参考流风险事件的重新生成，也没有重建历史 Phase01 ZIP（原 Page 仅历史测试摘要，私有文件访问未恢复）。不能为追求 Gate G 而声称复现未执行的物理确认。R3 KL 结论仍条件于原全部认证前提。

复现步骤：按 SOURCE_MANIFEST.sha256 路径分别从上述两个 immutable refs 读取，ACOMP 路径 final_20261231/ANALYTIC_ASSIST 来自协作 ref，其余来自主线；`sha256sum -c SOURCE_MANIFEST.sha256`。先跑协作入口，再直接在仓库根目录跑 R127 verify.py、R122 certificate.py，比较 R122 的 JSON；E/F 脚本的入口均见各阶段 README。使用设备软件版本导致浮点微小差别时按相对1e−9、绝对1e−12 数值核验，不谎称所有环境字节相等。此次设备上前三个 E/F 原 JSON 实际字节一致。full_replay.txt 361 行，80个 Running；main_replay.txt 12 行。

**G 的可重复执行部分本轮显著加强，原主科学 Gate D 仍 INCONCLUSIVE，完整临界确认无法由算术回放补足。**