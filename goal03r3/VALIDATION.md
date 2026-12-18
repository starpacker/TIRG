# 现行验证入口

[84 个分项及联合定价](diagnostics/joint_full.txt)全部通过。与旧回执逐有理数比较，重算后重新生成全部数值。独立进程在更换诊断模块文件名之前已载入相同代码，后续以新模块名再次核对终值。另有[逐层越界的验证](stacked_clock/PROOF.md)，各自的区间原始数据在同目录，按顺序运行 intervals.py、circle.py、independent.py、operators.py、positive.py、local_gate.py。分窗脚本独立核查使用保存的 circle.txt 中整数半径。三维相互作用仅重算时钟和转移预算，未声称精确积分原电影边缘。

当前入口 [联合复算](JOINT.md)以 replay_joint.py 为准。保留之前逐轮上游的验证范围与各自的价格文件。

[四端重建](QUANTITATIVE.md)与 [71 分项和联合复算](diagnostics/quantitative.txt)，以 replay_quantitative.py 为准。

[分时窗的验证与条件](WINDOW.md)在原修正链上继续，[增量与复算](CORRELATED.md)以 replay_correlated.py 为准。下面保留上一版的核查范围。

截至 12:54，两条从修正 Gibbs 源出发的复算已通过。原离散核、物理相机与确认集边界不变。由[正确联合链](REBUILD.md)给出原始回执与前提。下方 04:32 之前的账只供来源审计。

|复算层级|实际证据|
|---|---|
|有限态与高斯|[正反五帧](fold/exact.txt)、[旋转高斯](fold/collision.txt)、[符号门](visible/ashen/checks.py)、[条件熵粗化](weakdual/hidden/PROOF.md)及[余项](relief/fiber.py)|
|三维相互作用|[128、512 块 Gibbs 重建](gibbs_fix/PROOF.md)，[远场 469、122、468 行](gate_fix/chain.txt)，[96 块重新加权](gate_lift/audit.txt)，[前后向余项](source_fix/receipt.txt)与[18 项漂移](lower_fix/check_cold.txt)|
|联合独立进程定价|[27 项检查](diagnostics/full204.txt)及[28 项检查](diagnostics/fullatom.txt)，各自重跑四价并比较向外舍入的 JSON，后者另计拒绝隐坐标。日志在追加连续列之前保存。各层算术条件见 REBUILD 链接|
|独立目录冷复算|[连续 22](cold/REPORT.md)的历史输入隔离，含矩形、远射线与独立舍入。五帧驱动剖面 [1024 块全量重建](visible/profile/full_cold.txt)、[拒绝条件熵](weakdual/hidden/cold.txt)逐列匹配。冷复算复用随机种子。只对实际核过的范围报告一致性|
|连续启动与稳态|[重算输出](start_fix/checks.txt)。依次运行 research156 下的 cert、grad、bound，research157/cert，start_fix 中的 posterior、transfer。稳态取 156 的通用价格，不借用旧 198 统计。主动稳态 B 独立下端另用 22 的事件|

    python -B -X utf8 goal03r3/replay_corrected.py
    python -B -X utf8 goal03r3/replay_corrected.py --checks
    python -B -X utf8 goal03r3/gate_fix/centers.py
    python -B -X utf8 goal03r3/visible/profile/cold.py
    python -B -X utf8 goal03r3/weakdual/hidden/atom_credit.py cold

前两条可只读已存静态表。第二条调用独立解释器重算各层，不会重新积分所有原始静态行。后面三条分别核对历史加权中心、重建 GPU 静态表和重建隐方向积分。全程启用断言，原生核需兼容编译器与对应设备。全量弱伴随重建另用 weakdual/cold_static.py，状态以迭代记录为准。历史 replay_discrete.py 受显式诊断开关保护。

## 重要更正　2026-12-18 04:32

研究 053 被动测度不符。以下所有依赖 053 的区间和风险数字均已撤回，只有在独立重建后才可重新定价。包括 27.43243769 和更早的宽度。详见 [原因与范围](gibbs_fix/ISSUE.md)。确认集保持封存。

# 03R.3 复算与证据边界

在仓库根目录用 Python、NumPy、SciPy、mpmath。需要编译时用 C 编译器，Windows 本次为临时目录内的 Zig cc，其他系统见 bridge/force.py 的 CC 设置。复算中不要禁用 assert。

```powershell
python -X utf8 -B goal03r3/replay_discrete.py
python -X utf8 -B goal03r3/replay_discrete.py --checks
```

第一条核对离散新端点、固定分块顺序和摘要、门折点、A 的两套高场计算。第二条另核对有限态、Gaussian、反例、相机系数、联合投影、逐时表、正态尾和四元后验，见[执行记录](replay_discrete.txt)。[中途旧证书](CERTIFICATE.a260a2e.json) 原样保留，replay.py 仍是旧 PCG 复算。若需重建离散大表，运行 `python -X utf8 -B goal03r3/replay_discrete.py --rebuild 4 --checks`。新建独立临时树，不读历史数值作输入，比较各块的原始充分统计与摘要。不同编译器、库或硬件可能不逐位相同。此次主积分为第一次生成，另单独冷算过门折点所在整块，尚未用该入口重跑全部离散主块。

## 三级验证

* [六态校验](fold/exact.txt) 有理枚举全部电影，保留中帧时 A 的残差约 .000661306，投影到读出后约 .0000624202。[三态校验](bridge_review/outer.py) 复核时间排列与 12 个逆向组。
* [可解高斯](fold/collision.txt) 核查配对翼和背景分母余项。[切线校验](curvature/tests.txt) 给出可计算的尾积分误差。[反例](curvature/lost.py) 表明仅有一个分数的完整分布及相关全局上界仍可漏掉 .015625 的 Q。该反例针对所用摘要，未证明真实模型不可识别。
* [三维离散 MH](bridge/proof.md) 由单场复制积分和高斯膨胀上包得原相机价格。[独立实现](bridge_review/review.md) 在复查点上核对 29 列，最大偏差 7.22e−16。最小门裕量 8.005406e−9 的节点作[整数卷积](bridge/nearest.txt)。A 的[独立审查](bilinear/oscillate.txt) 重新细分 3361 格并核算支持面。

## 复算不等于去除前提

固定种子只保证可复算。事件按理想独立静态输入解释，不要求不同检验独立。[四步风险账](bridge/proof.md) 另加 [逆作用量](vector/inverse.md) 的 exp(−10) 与 [新群参照](visible/proof.md) 的 exp(−8.25)，合计 <.043684。保守保留原 orbit 检验。新表逐点对数两端 1e−10 数值条件，另付 1e−13 并以 2⁻⁴⁸ 定点向下取整。上游 283、18、340、钟和各自数值前提保留。主列上截值每行误差条件 2e−10，转回原单位统一预留 2e−9，球上包相对 1e−7 与绝对 1e−9，vector 的数值条件另列。没有作整条 C 与随机输入链的区间认证。

连续主动稳态的独立冷启动另见 [cold/REPORT.md](cold/REPORT.md)。180224 行的静态表重建与历史隔离，含高波数约束、矩形细分、远射线和独立舍入保护。沿用既有随机事件，不并入离散风险。无确认数据和新物理轨迹。

[观测补偿](visible/posterior.md) 对旧事件的触发项逐步重新定价，脚本 visible/posterior.py 已并入默认复算。启动 A 的新静态试验另行冻结。[一维和有限态](lens_review/AUDIT.md)、[多项式移位](pupil/tilt.txt)、[上包复核](adjoint/pupil_check.md) 和 [GPU 对照](pupil/accelerate/README.md) 检查定义、导数和实现，不把试算均值并入总体证书。

## 同一 B 观测量的二矩复核

复算 bridge/reduce.py --both 的预停均值与 D₄、G₄ 六个范数输入，再执行 increment/flow.py。独立检查了 l=4 的场差、三种共享噪声的正交槽、26 阶截幅尾和实主动项的累积量。单噪计数 14，两噪分别 14 与 8，三噪 24 个互异集合。flow.txt 中未命中去噪项 .00003112503 以内，单噪 .000002007166 以内，极端路径 .000000091808 以内。重用原独立静态检验的同一事件。没有把之前的未截均值与截幅后的二矩混合。

## 加权检验与可选复测

12 月 18 日执行 python -B -X utf8 goal03r3/weighted/terminal.py --cold。独立生成的 262144 行与 mean.npz 的 32 个块和及散列完全一致。复核试探取值、共轭轨道的 12 个无向配对和各层价格。仅试探项有值，等正式前向传播后才可应用。pupil/tailprice.py test 对 2²²、2²³ 的八个秩按二项分布反演，半径以存储的二进制数为准。复测上包取前 128 个重排与原第 128 个值之大，未抽查者按原值。依然计全体虚拟实验的并合风险。

## 时间乘子与静态电荷

[power_pupil](adjoint/power_pupil.md) 独立核查 21 项散列、276 列后向试探、有限状态非归一试探和 16 个秩，以及若干复测点。全谱的整数验证见 weakdual/spectrum/check.py。power_test.py 检查负谱、可解高斯和换核积分。increment/holomorphic.py 测试联合幂次及双模非对角项。上述测试不将数值近似作为证明。

## 三模方差与 A 的最终配对接口

复算 observer_charge.py，未舍入端点 2.340623729·10⁻⁷。独立复核了内帧系数差、逆创新的独立方向和噪声幂次扩展。删除预停指示后才用 48 步投影扣费。pupil/endpoint.py --selftest 检查两套冻结散列、全谱整数不等式及示例组合方向，未引用正式样本。

### 四边整体二矩与单侧夹幅

[逐龄积分](increment/low/calendar_prices.py) 的 16 项上端向上圆整到 10⁻¹⁶ 后由 [price.py](increment/low/price.py) 读取。运行 `python -B -X utf8 goal03r3/increment/low/price.py --cold` 可从原时钟、漂移和支出重算。另有 [独立检查](increment/low/joint_check.py) 检查三腿组合与正态看涨的阈值。验证后按相同夹幅同时转移两矩，未给静态尾加新的独立重复次数。

### 首档带符号后向价和共享密度输入

* [主积分](pupil/centers.md)已完成 128 块。运行 `python -B -X utf8 goal03r3/pupil/interim.py` 重算两套整数谱不等式、首档 256 块、60 个中心的 64 方向复测表及有符号生存积分。价格依次为 7.872920、1.190945 平方微单位和 −9.166896 微单位。即使 4194304 个主积分点都没触发封顶，也保留尾费。若 .812(rₑ+5.126e−6)²+.569(rₒ+6.847e−6)²<3.82228e−7，则足以判定启动功率差的方向。r 为未换核的前向 RMS。这个不等式只检验符号。
* [有限态有理数和高斯创新](weakdual/spectrum/examples.py)核查了另一个观测量的全步反向展开。[按场作用量分层](weakdual/spectrum/THERMAL.md)与[共用误差](visible/profile/PROOF.md)使用同一组帽前 RMS。独立[群投影系数](visible/ashen/audit_profile.py)核对了设备多项式的全部项。各个假设输入仅作灵敏度计算。
* `python -B -X utf8 goal03r3/increment/low/refined.py --cold` 复算本次 B 新价。核对表见[三次项迹](increment/low/translation_check.txt)及[极化](increment/low/polar_check.txt)。跟踪置信事件只在相应端点纳入时计入总价。

### 条件电影配对

运行 relief/test.py 独立检查六态接受拒绝、Gaussian 的平滑行权价和全部未剪枝直线。再运行 relief/fiber.py 对四纤维的精确有理数拒绝核检查两个符号的 Cauchy 余项，并用一维可见、一维隐藏的正态检验对照真实解析价格。隐藏得分 1.5、可见得分 .1 时，即使 H(.8)≈2.12·10⁻⁶，所得上端仍可达 .7681，说明投影之后的下包仍可能损失甚多。真实场见 [上尾](relief/survival.txt)及[复算程序](relief/cold.py)。后者在空临时目录重建之前不读任何旧汇总，编译相同源，另写有向阈值与整数直方图，最后比较行哈希和块和。比较成功也不替代数值保护前提。

## 四个有限价格的联合事件

本节针对 2026-12-18 04:26 的 [完整输出](marginal.txt)。每一行条件失败概率都向上取整。使用同一事件的多个函数可以逐项比较，不能将它们视作独立证据。联合只作并集上包。

|事件|增加的失败率上端|进入价格的环节|
|---|---:|---|
|旧离散事件并集|.043684|被动表、辅助时钟、原三腿及投影等|
|weighted|.000124|B 的共同起点主项|
|pupil|.000671|A 后向主项及两轮尾部和复测|
|weakdual|.000767|共同的 T4 主、尾、补方向、标量事件|
|ashen 与 prefix|.000638|四列静态上端和 16 个拍摄步触发|
|profile|.000199|B 联合群轨道的两次预定合并|
|orbit_flow|.000465|取向和正交创新|
|relief|.000112|试探正尾 366 个阈值|
|common|.000453|物理坐标的双号制备费用|
|合计|.047113|仅限离散启动|

* 解析断言、预先固定的检验和统计点的数值保护分别核对。保存块散列、序统计量和全部用于报价的整数统计量，静态输入可由种子恢复。未将选择过的样本尾均值或标准误视作总体证明。浮点先提议候选，再以整数或区间验证关键标量不等式。内层 C、C++、GPU 各核的逐行保护仍为假定。
* A 的 [合并](pupil/audit/combined.txt)及 [160 个中心复测](pupil/audit/replay.txt)各自冷核对，60 个中心两档共享。全部 160×816 个复测最大值逐位复现。弱伴随核对已完成 256 块、两次各 8008 个上端、64 块主积分和 24839 个正态括号，见 [T4 协议](weakdual/VERIFICATION.md)。另从独立工作树启动同种子全量重建，入口 weakdual/cold_static.py。未用早前端点反向校准主积分。
* 另一条 [三腿加权主项](weighted/terminal.py) 的 32 块冷复算逐行匹配。两项隐藏取向的 64 和 128 块独立复算全部相同。第 48 步 [制备正尾](relief/cold.py) 256 块独立整数直方图与行摘要全同。双号制备的 [第 0、137、255 块](visible/common/audit.txt) 一致。联合群价格的 [CPU、设备及 FFT](visible/profile/cold.txt) 差异检验在 9 个冻结块中取第一批，价格最大差 1.18×10⁻¹⁴。完整单设备重建另行执行。冷复算仅用于一致性，不能将重算与旧值取小。
* 脚本 `replay_discrete.py --checks` 读取已存表重新组装，另核对有限态、高斯、原模型及预存摘要。其 `--rebuild N` 只重建早期几组辅助积分，新增大表使用各自的独立入口。重建 22 时隔离旧证书，冷启动端点低于旧记录，两者分开标注。
* 组件在独立解释器间传递有理端点。最终把已知均值向下、二矩向上取整，重算 μ²/M 和合法系数 μ/M，数值证书中数字按十进制读取。R 从报告的四个正端点计算，两端的保护格分别计算。请勿从打印不足位的 κ、J 和斜率重构更紧端点。

## 窗内条件矩与逐步权

在仓库根以独立解释器按 `python -B -X utf8 goal03r3/路径.py` 依次复核 orthogonal/check、orthogonal/hs_check、orthogonal/contractions、gate_lift/martingale/flow、gate_lift/martingale/calibrations 和 cluster。前五项包括三至五态有理数、可解 Gaussian 及相互作用矩检查。最后一项从 reduced 的上游价格重新定四个端点，[输出](cluster.txt)供分离两个改动对结果的影响。旧等权回执与机器证书的比较由 replay_corrected 承担。

## 等权冷重建和两段方法

[从空目录全量生成](weakdual/COLD.md)的五份 T4 归档与原结果逐键一致。[分时证书校准](timeblock/PROOF.md)通过有理三态、高斯和整数谱验证。全谱子区间偶 28、奇 41。按同一控制输入运行 `python -B -X utf8 goal03r3/combined.py --control` 从 reduced 读取已核价格并使用[条件取向首检验](weakdual/channel/PROOF.md)，不用分段新事件或共同共轭。复算时使用 SHA 冻结原件，个别源码保留原有末尾空行。
