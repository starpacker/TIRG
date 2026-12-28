# TIRG 研究分支合账口径（2026-12-28）
本页根据用户要求两个研究助手协作，明确区分物理协议。下表原盒结果由独立协作者报告（TIRG_Phase03_typical.md，2026-12-28 10:12 UTC），我核对了报告的物理指纹、窗口、区间和上游条件；未声称独立重建其全部历史高阶核或统计事件。当前仓库校准研究不得跨行混用模拟/界。

| law / physical parameters | 观察 | evidence status |
|---|---|---|
| 原零场连续 active stationary R3 (123 modes), r=u=1,H=0,g=.02,K_k=9|k|²,D=1 | 五帧 h=.004,T=.016,A/B固定噪声 | 协作者条件总体界：A [0.00289803,45.446646], B [51.464739,141.382280] μnat；差 ≥6.018093 μnat。B 五帧 5-RMS 区域贡献≥46.643618 μnat，较 A 全域上端多1.196972 μnat。B 中帧 3-RMS mass≥.996022，局域≥7.57249 μnat；A C3 仍只有无实用精度的解析非零。第三模 conditional increment>21.13%（共同两模完整历史后；不同 ablation 比例不能相加）。条件单盒结果；未证明 moderate window 排序或临界指数。|
| 独立共轭场校准 R3 continuous stationary r=1.4523611275675177,H=−2.2997887474011196,u=1,g=.02，同 K,D,h | old unordered static roots, mathematical reference fixed-lag trials | 本分支 actual far-tail physical score A/B both nonzero, true short-gap coefficient；mean noisy |coord|≤3 B 六根名义正（153–252 nat/time²），A 未可靠定号；真实 .004 典型场 signed propagation 仍未付；数学 CV 预检后，512 次开发 pilot 已于 2026-12-28 获授权且全部执行一次：真实 fine conditional 方差降 5911/8994 倍，工程门名义 PASS，物理符号和稳态/离散误差仍未付。 |
| 原零场 passive Gibbs prepare → continuous finite startup 或原 MH .001 finite startup | 原第48–64步五帧 | 独立 initial condition / discrete law；不可用上面 steady ranking 代替。原连续启动宽区间，MH R contrast width≤21.290941，仍 INCONCLUSIVE。 |

来源：协作者 full report [TIRG_Phase03_typical.md](https://chatgpt.com/library?file_id=libfile_fde3_f-aabf0f5f8e1c8191aa791aa81576a67d_47b7e4df25f48191bc71c39899f313f8&account_id=personal)，上游原盒 [ca938c0](https://github.com/starpacker/TIRG/commit/ca938c0baba9064417839cfa5b2343be4fcce053) 的独立协议说明、真实 density_fisher_p 与 hist_poisson 等。协作者亦引用 94ecc4c3c5a873cb8700468b95049ad91d687；当前 GitHub fetch 该精确 ref 404，故不声称该远程 commit 已独立核验，只保留已直接读取的报告及其他 verified GitHub refs。报告明确上游若干误差事件不是完整覆盖率，历史散列差异仍保留。本校准分支 [2f1f061](https://github.com/starpacker/TIRG/commit/2f1f0611939700b933545a9c5b206b3aab09a199), [39b92c1](https://github.com/starpacker/TIRG/commit/39b92c1414246ae017fc6b99fb510f62c76f81b6), [d61b9c0](https://github.com/starpacker/TIRG/commit/d61b9c04d0dbd5f8885474523683e64fd88e5913)。

## Exact continuous R3 contraction transfer, with different rate
本分支 exact rational degree3 weighted Bernstein ||w∇x||²≤1026||wx||²，使用 real Fourier spherical degree3、actual K=9|k|², D=1. 原协作者报告漂移明确 −(I+K)X−P X³/6+gP|∇X|², g=.02, u=r=1, H=0，与这一 inequality 的 physical normalization 一致。该证明与 H 无关，r 只贡献 linear restoring。Thus **原 continuous actual R3 同样严格**
 〈w,Db(x)w〉≤−1||w||²−.1792 ||∇w||²
 (or retained quartic splitting ε=.9). True synchronous rate≥1 (NOT校准盒1.45236), stationary Poincare gap≥1, LSI factor2/r=2. Actual original drift binary values g=.02,u=1 仍有严格 .1792 裕度。该 corollary 是原模型的 continuous mathematical result，不给原 MH transition contraction；短启动 .048 时 e^−.048≈.953，与长 burn inequality 完全不同。

## 原同盒对数矩形精度的优先级（只是 triage，不是 Gate D）
据协作者 conditional original stationary intervals, R_I=log(I_A)−2log(I_B) 使用 nat, 跨0。若 B upper unchanged，仅 A lower 需超 (.000141382280)²=约1.9989×10^−8 nat 即 >.019989 μnat（约现 lower 的6.9倍），即可排除固定 rectangle 的 R_I≤0；反之 A lower 固定，B upper<sqrt(.00289803×10^−6) nat≈53.83335 μnat。两路都不是临界 exponent proof 或新 gate threshold。当前应优先用**既有原盒矩证书**提高 typical A 的有效下端/有号投影（而非重复刷 B lower 或将独立校准盒的名义矩搬来）；真实 fixed-drive p/J RG matching 与原启动误差仍须独立处理。


## 2026-12-28 11:38 UTC 增量合账（不改变 Gate D）
- [原 R3 .004 动态通道和独立校准试验](https://github.com/starpacker/TIRG/commit/8bcc2a1663fc2ce55af2440a0a2533d56eca4dad)：原零场实际隐藏三角通道贡献至少占完整有号 c 模配对的 10.21725%，随后在同密度 g4 误差球联合定价后至少占 20.10333%（见 fn_history_original_typical/JOINT_BALL_ZH.md），合入有号 S0 运输后至少占 20.423549%（见 fn_history_original_typical/JOINT_S0_AND_24_ZH.md）。并非 KL 份额，未达主导所需 50%，不证明跨尺度指数。原 I_A<I_B 的单盒条件区间未改变。
- 独立校准盒旧 64 anchors 的 512 数值电影积分由用户单次批准。独立双根 fine full 控制组均值分别为 +20.472±44.872、−13.418±46.960 μ T-scale；不分辨、不是独立真稳态抽样。预算已经完全消耗；不自动扩大。原始轨迹完整备份且逐字节核验，已保存完整哈希和报告。
- 绝对强误差 Brownian bridge 证书的不可避免误差费用远大于目标 T≈2e−5；这只是证书的精度障碍，不是真实积分误差下界。有号 paired weak/MLMC 现有数据方差低，但仍未付真稳态、连续极限误差与完整五帧 KL。
- 现阶段优先: 原零场数学联合误差证书/真实隐藏通道残差；独立校准仅用已授权数据做有号弱误差推导。原零场、校准盒以及 MH 启动三协议始终独立。严格 Gate D NOT PASS，不打开确认集、不开启 Phase 04，PhysLoom 仍暂停。
