# ROUND 59 — 真实原零外场的有限时共轭响应，经原创新控制后与时间偶弛豫相容

2026-12-31 07:22–07:26 Shanghai。Gate D OPEN。原 R4/R5 已授权静态 coarse 数据；零新物理积分、零新 field experiment、无原相机方向电影、无确认集。仅解析已有 transition likelihood derivative，独立于前期另外校准的共轭场分支，原物理模型和分布不改动。R56–58 解析对照延伸到真实响应，检验原 χ 的增大是不是本来并未得到共轭响应支持。

## 1. 原 coarse 单步的精确响应 score

原存储实际 q,b_q，粗步
q_{j+1}=q_j+β b_j+ε_j，ε_j=√v ξ_j,
β=(1−a)/μ, μ=m_Hartree/R², a=e^{-m_Hartree H}, v=(1−a²)/(R m_Hartree).
对数学上的 infinitesimal 恒定均匀物理 drift h，其精确单步 likelihood score s_j=β ε_j/v。固定当前初态，长度 n 的未来窗口 response R_n=E[q_{t+n} Σs]。初始 q_t 可扣除，因为预测性起始变量与未来 score 条件期望乘积为零。

用原已有 seed 解析卷积的物理 y（R56 完全相同），y_{j+1}=a y_j+ε_j；同一真实已发生创新，逐样本反算核验 <1e−12。其解析 uniform-drift response r_n=(1−a^n)/μ，E[(y_{t+n}−y_t)Σs]=r_n。定义固定单位控制：
**R_end^CV = r_n + E[(q_{t+n}−q_t−y_{t+n}+y_t) Σs].**
它与 raw endpoint score 的理论期望严格相同。y 为已发生创新的线性卷积而不替换实际 q，不调用非线性模拟。

此外 q telescoping 与 future score 正交给 exact expectation
R_n = nβ + β E[Σ_{j=1}^{n−1} b_{t+j} S_j], S_j=Σ_{i=0}^{j−1}s_{t+i}.
用 reference b_Y=−μ y，
R_drift^CV=r_n+β E[Σ_{j=1}^{n−1}(b_{t+j}+μ y_{t+j})S_j]。
可以再扣固定窗口的初值 b_t+μ y_t，因为 E[(b_t+μ y_t)S_j]=0，得到第二个同目标控制。它们不同有限样本实现，不应彼此当独立试验。

FDT comparison 是独立的**时间偶实际 covariance**估计：
FDT_CV(T)=V[½(C_CV(0; first)+C_CV(0; last))−C_CV(T)]，
使用 R57 同一 paired endpoints、cross-chain 及 exact auxiliary moment 控制。它是 actual fluctuation response proxy，不自动等于真实共轭场 response；非平衡真实 FDT violation 不能据本有限数据排除。离散 exponential split 的 score 并非已严格外推的连续物理 response。

## 2. 真实 finite-window response 及独立时间偶比较

固定相同物理时间 1,2,4,8,16,24,32，经 rounding 实际为1.008、2.016、3.984、8.016、15.984、24.000、32.016。以下两匹配质量 coarse：

|R,τ|T|raw endpoint|controlled endpoint|controlled drift|actual FDT proxy|
|---|---:|---:|---:|---:|---:|
|4,−.234|3.984|2.2775|2.1833|2.1828|2.1781|
|5,−.234|3.984|2.4523|2.1814|2.1743|2.1837|
|4,−.15625|3.984|2.5720|2.4846|2.4853|2.4713|
|5,−.15625|3.984|2.8170|2.4618|2.4581|2.4751|
|4,−.234|8.016|2.8333|2.7997|2.8036|2.8086|
|5,−.234|8.016|3.5512|2.8516|2.8246|2.8937|
|4,−.15625|8.016|3.4187|3.4333|3.4457|3.4314|
|5,−.15625|8.016|4.3426|3.4351|3.4157|3.5050|

T=3.984 的匹配质量 R5/R4 controlled endpoint 深 .9991、浅 .9908，明显不再有 raw 的 1.0767、1.0957 增长。T=8.016，深1.0185、浅1.0005。Endpoint CV 与同窗 FDT proxy 的差在 T≈4 <.014；T≈8 最大 .070。原 T≈1 的四个响应分别 .8456/.8444、.8809/.8784；T≈2 深1.4505/1.4428、浅1.5623/1.5505。三个估计量都指向原有限盒的 actual response 未出现强集体增长。

T≈16 后统计仍不足，不虚报稳态 susceptibility：深 R4/R5 endpoint CV2.9861/3.0986，FDT3.0289/3.3145；浅3.9164/4.0339，FDT3.9686/4.2919。R5 单链 endpoint CV SD .8194、1.0869；逐链删除深 [2.7051,3.3068]、浅[3.5115,4.3093]，并非总体 CI。T≈24,32 的各控制估计进一步分开，长时响应尚不能可靠判定。没有由短窗一致声称主动模型恢复 FDT 或静态真实 response 已定。

控制可显著降低长窗原漂移 score 噪声：T≈16 R4 深 raw-drift SD5.8264→.4199，浅5.6889→.5200；R5深2.4738→.3603，浅2.2438→.6790。R5 T≈4 endpoint CV 的 SD 有时反而升高，保留负结果。不同窗口大量重叠，不能按几千窗口算独立样本；只有4条链。所有中间 R4 masses、各链数据、三种端点/漂移 CV、固定时间 FDT proxy 均已保存派生结果。

## 3. Gate D 意义

真实原 q 对均匀漂移的有限时 response（不是单纯热方差）在所测两尺寸/两质量内与 R56 近乎稳定的 χ、R57 近乎稳定的物理 q 时钟、R58 稳定正恢复账本相容；不像已进入强临界区。短时 actual response 结果与前期独立校准 field 无混用，也不是无权 stationary FDT theorem。**Gate1 INCONCLUSIVE，倾向现有窗口未进入真实临界。** 更大系统、更深/不同 τ 或更严格的无限体积极限仍未证明。若真原模型不具所需零外场临界族，后两关不能靠改观测条件强行过。

Gate2 原 R3 同盒条件 IA<IB 保留；跨真正临界族的严格界未证。Gate3 独立 z、θ_A/B、物理 J²/Jp 竞争及奇异 EPR 未证。确认集封存，Phase04 不开。零新物理积分。

复算 `python response_control.py /path/to/archived-static-dirs > RESULT.json`。派生 JSON 包括原 NPZ SHA、固定窗口、逐链估计及 leave-one。原始 NPZ/创新序列不上传。
