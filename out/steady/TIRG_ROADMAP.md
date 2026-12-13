# Renormalization Theory of Thermodynamic Information

> **项目代号：TIRG** | **目标期刊：Nature Physics** | **版本：Final research roadmap v1.0** | **2026-12-11**
>
> 本文件是研究任务与预期定理的冻结路线，不是已经完成的研究成果。允许因证伪而缩小主张，不允许降低验收门槛来包装结果。

## 0. Executive decision / 项目定位

继续推进，但不扩充为五六条并列主线。保持四个核心科学发现，将用户提出的深化建议分配如下：

| 优先级 | 工作 | 定位 |
|---|---|---|
| P0 | 在相互作用临界模型中求出可观测不可逆信息指数，并独立测量动力学指数 | 主论文不可缺少的中心成果 |
| P0 | 对称性保护的严格不可见性、以及可预测的测量解禁 | 主论文第二项支柱 |
| P1 | 部分观测下隐藏耗散的条件最优下界、临界失效规律 | 加强主结论；限制研究范围，不另建大型理论 |
| P2 | 开放量子系统中的非交换测量及时间箭头 | 仅通过独立量子价值 Gate 后纳入；否则后续文章 |

**唯一中心科学问题：** 为什么宏观动力学的普适性不能决定时间箭头的可观测性？哪些不可逆信息由物理对称性保护而无法从历史恢复，哪些受到新的临界标度控制，又能否通过有物理针对性的测量将其恢复？

**目标物理发现：** 同一动力学固定点可以允许不同的可观测不可逆信息标度；不可逆性的检测成本可以远超临界弛豫时间，甚至在指定测量代数内无限大，而通过解除测量选择规则可以改变其恢复规律。

不是新 entropy estimator、不是普通的 information bottleneck、不是把 KL 单调性改名为 RG，也不是单纯重现已有 stealth entropy production。项目主要依靠解析理论、符号计算、可控数值和可重复模拟；不依赖新增湿实验。论文题目以实际成果决定，暂定原题。

---

## 1. 已有文献与必须越过的边界

以下为截至本路线制定时已核对题名/摘要及 DOI 的核心文献，不代表完整查新或全文逐式复核。Phase 00 需要进行全文推导对照与前向引用追踪。

| 文献 | 已知结果与风险 | TIRG 必须超越之处 |
|---|---|---|
| [Caballero & Cates, PRL 124, 240604 (2020)](https://doi.org/10.1103/PhysRevLett.124.240604) | Active Model A/B 中 activity 为 RG 无关扰动，但关联时空体积中的奇异 EPR 可以有限或发散；Model A 已有 epsilon 展开 | 真正边缘路径 KL 的临界指数、可达检测代价、观测选择规则，而非再次证明 stealth EPR |
| [Nardini et al., PRX 7, 021007 (2017)](https://doi.org/10.1103/PhysRevX.7.021007) | 场论 EPR、实空间和 Fourier 谱分解、广义 Harada–Sasa 关系 | 区分 EPR 谱贡献与积分掉隐藏路径后的边缘 KL；二者通常不等价 |
| [Raju, Machta & Sethna, PRE 98, 052112 (2018)](https://doi.org/10.1103/PhysRevE.98.052112) | 信息几何下无关参数的可辨识性随 RG 指数衰减 | 时间反演奇算符在观测代数中的混合、选择定则及临界检测资源；不能只把 2ω 的已知 Fisher 收缩重新命名 |
| [Lynn et al., PRL 129, 118101 (2022)](https://doi.org/10.1103/PhysRevLett.129.118101) | 多体不可逆性层级分解 | 全历史路径级别的严格不可见性、临界普适性与测量解禁 |
| [Tightest bound on hidden entropy production, JSTAT (2021)](https://doi.org/10.1088/1742-5468/ac150e) | 隐藏 Markov 网络的最紧兼容耗散下界 | 明确微观约束与临界缩放；不能把 DPI 当新下界 |
| [Schwarz, Kolomeisky & Godec, PRL (2026)](https://doi.org/10.1103/gwf7-6kvr) | 记忆存在时的一致时间反演与耗散推断 | 正确处理非 Markov 边缘路径；不可用有限阶 Markov 化产生伪信号 |
| [Young et al., PRX 10, 011039 (2020)](https://doi.org/10.1103/PhysRevX.10.011039) | 耦合 Ising 非平衡固定点、响应和涨落临界性质；源于开放量子系统但有效理论可为经典 | 非平衡固定点对照；不能把有效经典场论的量子实现当作量子新发现 |
| [Akritidis et al., arXiv:2606.06981 (2026)](https://arxiv.org/abs/2606.06981) | 非互易 vision-cone Ising 模型及 Ising 普适性的稳健性（预印本） | 独立微观格点模型候选；需核实动态普适性和原文的耗散/粗粒化分析 |
| [Manzano, Horowitz & Parrondo, PRE 92, 032129 (2015)](https://doi.org/10.1103/PhysRevE.92.032129) | 量子映射的涨落定理 | 固定物理逆过程和测量资源，寻找非交换测量带来的真正新临界效应 |
| [Universal Precision Limits in General Open Quantum Systems, PRL (2026)](https://doi.org/10.1103/kldv-l3wl) | 区分量子开放系统中的热力学不可逆性与正反过程不对称 | 不得把任意量子正反路径区分等同为热耗散 |

新增竞争文献追踪：temporal coarse-graining / entropy production at finite resolution / hidden irreversibility / path-space Fisher information / dynamic RG / dangerously irrelevant operators / quantum trajectory discrimination。输出 claim-by-claim 矩阵，每个候选结论标为 KNOWN、DIRECT COROLLARY、OPEN、COUNTEREXAMPLE 或 UNVERIFIED。

## 2. 冻结定义和理论对象

### 2.1 物理路径与观测路径

设有限 UV 截断下的稳态路径概率为 P，正确物理时间反演为 P†。必须明确时间反演奇偶性、外部驱动在逆过程中的处理、热浴模型及局域细致平衡。以下熵以 k_B 为单位：

$$\Sigma_T=D_{\mathrm{KL}}(P_{[0,T]}\|P^\dagger_{[0,T]}).$$

仅在满足热力学识别条件时才称为物理熵产生；对于 phenomenological active field，应称为该指定 mesoscopic 模型的 EPR，不冒充真实化学燃料耗散。

观测核 C 同时限定空间滤波、时间采样、传感器噪声及可用变量：

$$I_C(T)=D_{\mathrm{KL}}(C_*P\|C_*P^\dagger)\le\Sigma_T.$$

C 必须与定义好的观测反演兼容。边缘路径一般非 Markov，不能用投影漂移或低频噪声直接代替真实边缘概率。对嵌套 C 可用 DPI 和条件 KL 链式法则，作为基准而非原创结果。

### 2.2 临界观测协议（后续数值不得随结果调整）

在无序相沿预先指定的路径接近临界点，以实测关联长度 ξ 和临界弛豫时间 τ_ξ 定标。空间系统 L/ξ 固定或经过有限尺寸外推；只保留自然临界尺度 kξ=O(1) 的模式；每 τ_ξ 以固定的无量纲间隔采样，记录 T=cτ_ξ；探测噪声相对信号的定标方式提前固定。主协议必须有明确的观测自由度数量，避免随 ξ 增大而额外增加测量通道。

定义每个关联时空单元的边缘路径信息 I_IR(ξ)。同时定义独立的长时路径 KL 率 κ_IR(ξ)；有限块 KL 与长期率不能直接画等号，边界项与跨块相关必须量化。

$$\tau_\xi\asymp\xi^z,\qquad I_{\rm IR}(\xi)\asymp\xi^{-\theta},\qquad \kappa_{\rm IR}(\xi)\asymp\xi^{-z-\theta}.$$

最后一式是需要独立证明或验证的目标，不是定义。完整 EPR 密度 σ_phys 与自然关联体积中的量：

$$S_{\rm corr}=\xi^d\tau_\xi\sigma_{\rm phys},\qquad S_{\rm corr}^{\rm sing}=\xi^d\tau_\xi\sigma_{\rm phys}^{\rm sing}.$$

σ_phys^sing 为扣除解析背景、按冻结方案定义的奇异部分。奇异部分未必为正；不得对它直接应用 KL 单调性、或把 I_IR/S_corr^sing 称为严格概率恢复比例。实际可见比例定义为 I_IR/Σ（相同空间、时间和正反协议）。

### 2.3 可观测不可逆算符及尺度流

在平衡固定点附近，令 A_i 为第 i 个扰动的正反 log-likelihood 差的一阶 score。对固定有限时间、共同参考测度 P0 和正则微扰：

$$A_i^C=\mathbb E_0[A_i\mid C],\quad G^C_{ij}=\mathbb E_0[A_i^C A_j^C],\quad I_C=\tfrac12 g^\top G^C g+o(\|g\|^2).$$

G^C 为 PSD；其零空间是局部一阶不可见方向，不自动等于全阶不可见。完整投影可在非线性情况下用条件 likelihood 精确表示。正则性、有限体积与热力学极限的交换条件逐项说明。

**真正 RG 要求：** 将 Wilsonian mode elimination、时间/场重标度、时间反演破缺的算符混合、观测核的重标度放在同一个计算中。不可用条件期望的 tower property 代替固定点与本征算符的证明。

---

## 3. 四条 Core Conclusions（拟证明，不可提前宣称）

### C1. Critical thermodynamic invisibility — 临界性隐藏时间箭头

在至少一个非平庸相互作用模型中，存在同一参数路径，使关联时空体积内的临界奇异 EPR 不消失或增强，而长波观测路径的不可逆信息趋于零：

$$S_{\rm corr}^{\rm sing}\sim A\xi^{\psi},\quad A>0,\ \psi\ge0;\qquad I_{\rm IR}\sim B\xi^{-\theta},\quad B>0,\ \theta>0.$$

首选严格实现 ψ>0；ψ=0 作为较弱结果单独报告。要求固定有限微观驱动下存在渐近区间，或者明确只在双重弱驱动极限中成立；不得由二次微扰的非一致极限推断有限驱动结论。

**强度要求：** 不可用不耦合隐藏马达、独立耗散背景或任意扩大采样空间证明；不可逆驱动必须与临界自由度相关，且剔除普通 UV 背景。已有 stealth EPR 只作为输入/对照；原创性是两类路径信息的统一、定量且可证伪的关系。

### C2. Thermodynamic information slowing down — 时间箭头的额外临界慢化

对固定等先验正反二分类、目标错误概率 δ<1/2 及固定每次观测的空间资源，定义最优检测成本 T_detect(ξ,δ)。目标：

$$T_{\rm detect}(\xi,\delta)\asymp_\delta\xi^{z+\theta},\qquad T_{\rm detect}/\tau_\xi\asymp_\delta\xi^\theta.$$

下界：对独立重启的 N 个相同关联块，由 KL 可加性与 Pinsker 得 N≥2(1−2δ)^2/I_IR；这部分为标准信息论。上界：需证明对应的 Hellinger/Chernoff 信息与 KL 同阶、构造达到成本的似然检验，并对连续时间观测独立处理混合性、依赖和初始化成本。有限块的 KL 本身不保证上界，也不保证连续轨迹的 κ_IR 标度。

**新指数的独立性要求：** θ 并非意味着数学上与所有 RG 指数无关。必须展示 θ 不能仅由 z、ν、η 等常规临界指数唯一确定；更强的证据是在同一动力学固定点和同一观测资源下改变允许的不可逆算符/对称性通道，导致不同的稳定 θ。若 θ 只是已有 Fisher 收缩 2ω 的直接重述，中心发现未过 Gate。

### C3. Symmetry-protected invisibility and selection rules — 对称性保护与不可逆信息选择定则

对一个内部变换 R（与物理时间反演区别开），若完整稳态路径满足 P†=R_*P，观测核 C 满足 C∘R=C（随机核相应不变），则

$$C_*P=C_*P^\dagger,\qquad I_C(T)=0\quad\forall T.$$

这条简短群论命题本身不是重大创新。目标是找到与临界自由度相互作用的自然微观实现，并从其对称性表示和动态 RG 推导允许/禁止的最小观测通道以及信息指数变化。

- “任何局域测量”严格限定为属于 R-不变可观测代数的全部局域或多时刻测量；其任意历史组合均无效。不得声称包含完整微观自由度的所有局域测量都不可见。
- 对弱扰动，若第一个非零观测正反差来自 g^m，且重标度后的密度展开一致正则，则 I_C∝g^{2m}；对于单一无关算符 g_eff∝ξ^{-ω}，候选 θ=2mω。混合算符、观测核 scaling、反常维数、危险无关变量可能改变该关系，必须明确计算而非预设。
- 全阶严格不可见（m=∞）与有限阶禁止必须分开；原始两场高斯例子的单标量可逆性不得冒充 interacting theorem。

### C4. Measurement-controlled recovery — 信息解禁与可预测恢复

选择保持系统动力学不变的两个被动测量通道 C0、Cλ。C0 具有禁止规则；Cλ 在固定噪声预算下耦合到相应非平凡对称性表示。预期得到以下之一：

1. 严格不可见 → 有限可检测，给出非零信息系数及新的 ξ 标度；
2. 有限阶不可见 → 较低扰动阶可见，计算 crossover 及临界指数切换。

若 A g_eff^{2m} 与 Bλ²g_eff² 都非零且交叉项受控，候选 crossover 为 λ_c∼g_eff^{m−1}；需检查交叉项和观测噪声的 RG 维数。不得直接把两个分量做可逆坐标变换称为物理解禁。对 λ→0 的无噪声确定性观测，可能出现不连续，需用明确的固定噪声协议处理。

**最终故事是 C1–C4，而不是四个独立小项目：** 隐藏现象 → 定量观测代价 → 原因（选择规则） → 如何解除。

---

## 4. 冻结模型面板与具体方法

### M0: Exact benchmark — 双分量 Gaussian critical OU（必须做，非主结果）

每个 Fourier 模态取实二维变量：

$$du_k=(-a_k I+\Omega_k J)u_k\,dt+\sqrt{2D}\,dW_k,\quad a_k=r+k^2,\ \Omega_k=gk^4,\quad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.$$

所有分量取时间反演偶变量，g 为固定非保守驱动；不将其当作需反转的磁场。稳态协方差 D/a_k I；完整路径 EPR 2Ω_k²/a_k。对间隔 Δ 的精确离散 Gaussian transition，其稳态每步正反 KL 为

$$I_{\rm step}=\frac{4e^{-2a_k\Delta}\sin^2(\Omega_k\Delta)}{1-e^{-2a_k\Delta}}.$$

对 k∼ξ^{-1}、Δ∼τ_ξ，得到 I_step∼ξ^{-4}，z=2，目标检测尺度 ξ^6；只观察一个分量的稳态标量 Gaussian 过程完全时间对称。应独立从 likelihood、协方差和模拟三条路线复核，包括采样混叠、Δ→0、g→0、观测噪声。

注意：该模型不能证明临界奇异耗散增强；仅作为公式、估计器和 no-go 的单元测试。

### M1: Main physical model — interacting Active Model A（第一优先级）

从 Caballero–Cates 原文的有限截断、非守恒 active scalar φ⁴ 动力学出发，逐项复现其平衡 Hamiltonian、active coupling 和 EPR。代表性形式为

$$\partial_t\phi=-\Gamma\frac{\delta H}{\delta\phi}+g(\nabla\phi)^2+\eta,\quad H=\int d^dx\left[\tfrac12(\nabla\phi)^2+\tfrac r2\phi^2+\tfrac u{4!}\phi^4\right].$$

这是初始候选写法而非承诺它在 RG 下闭合；Phase 00/02 必须补齐允许的算符（如其他二梯度非线性）、场偏置及临界调参。固定噪声、离散化、反演偶性、UV 截断与主动驱动物理含义。

**理论路径：** MSRJD → 平衡时间反演 Ward identities → 破缺算符 basis → 复合算符混合 → 对长波路径积分掉高波数及响应场 → 计算正反边缘作用量 → score correlator/conditional score → 可观测 KL 的 leading exponent。以 d=4−ε 的 Wilson–Fisher fixed point 为第一解析路线。至少达到 one-loop 且解决 leading nonzero term；若 one-loop 发生抵消，须计算下一允许阶或转入高精度数值。

**数值路径：** 周期格点 finite-difference 或 pseudospectral Langevin，d=2/3 可控规模。先复现已知 EPR 与 ν、η、z，再计算 I_IR。以至少两个 UV 实现或微观耦合变体验证普适性；不要以不同的 RG 轨迹或不同采样资源假造指数差异。

### M2: Interacting symmetry laboratory — O(2) 非保守旋转驱动（第二必做）

有限格点上取两个时间反演偶场 Φ=(φ1,φ2)，O(2)-对称 φ⁴ Hamiltonian H，定义

$$d\Phi=[-\Gamma\nabla_\Phi H+gK\nabla_\Phi H]dt+\sqrt{2\Gamma T_b}\,dW,\qquad K=J\otimes B,\quad B=B^\top.$$

K 是常数反对称矩阵；B 可为单位阵或离散 Laplacian 的幂。两分量通过 quartic interaction 耦合，不是独立隐藏马达。取热浴温度 T_b、Γ>0。以固定驱动 g、全部坐标时间反演偶作为模型定义。Gibbs 形式稳态可由散度恒等式验证；非平衡稳态电流为 gK∇Hρ。完整 EPR 预期精确为

$$\sigma=\frac{g^2}{\Gamma T_b}\left\langle\|K\nabla H\|^2\right\rangle_{\rho},$$

当驱动非零且 K∇H 不恒为零时为正。反射 R:(φ1,φ2)→(φ1,−φ2) 保持 H 并使 K→−K；因此有机会严格证明 P_g†=P_{−g}=R_*P_g。观测完整 φ1 场任意空间位置和时刻，甚至整个其历史，仍无箭头信息；增加 φ2 奇通道可解禁。

**风险：** B=(-Δ)^p 的高梯度驱动可能在 RG 中生成更低梯度项；若无对称/守恒保护，不能声称稳定无关指数。先做完整允许算符表、RG 生成项与稳定性审计。若 M2 只支持严格不可见性而不支持独立临界指数，则将其定位为 C3/C4 的相互作用物理实验室，不硬凑 C1。

**测量协议：** C0=低通 φ1；Cλ=(低通 φ1, λ低通 φ2+独立已校准噪声)。另做同等通道数、同等噪声但保持 R 对称的控制测量。计算 λ>0 的非零系数、检测成本与规模依赖。另检查固定 λ、零噪声与低分辨率各极限。

### M3: Independent microscopic replication（只允许一个预先冻结的候选）

优先考虑非互易 vision-cone Ising 格点模型（Akritidis et al. 2026），其次是有守恒律的 Active Model B。选择须在 M1 正式结果之前冻结；确认 transition rates、局域细致平衡或明示路径 EPR、动态普适性、以及可观测非平衡耦合。使用相同无量纲观测协议。M3 不必与 M1 共享 θ（若观测算符或固定点不同），但必须预测差异并检验，而非事后曲线分类。

M1 为物理核心，M2 为严格选择规则，M3 为独立复现。除 Phase 00 证明不可行的明确阻塞，不得反复更换模型。

---

## 5. Phase-by-phase execution plan

### Phase 00 — Novelty audit and mathematical preregistration

**唯一目标：** 锁定可证伪且未被已有理论解决的核心命题，冻结观测协议和模型。

1. 完成第 1 节的逐式查新：尤其辨别已有 EPR spectral decomposition 是否等于 marginal path KL，及已有 RG Fisher 指数是否已隐含 C2/C3。
2. 复现 M1 已有论文关于奇异耗散的公式、适用维数、背景分离；核实可用于离散模拟的方程。
3. 对 M2 写出有限格点生成元、反射对称性、稳态、物理逆过程；初查所有允许的低阶驱动。
4. 冻结参数范围、尺寸、时间窗、观测核、统计误差、控制组、M3 候选及停止标准；写 PREREG.md。

**Gate A:** 形成至少一个具体、非平凡、未被已有结论直接推出的预测；M1 的 C1 有可执行路径，M2 的 symmetry theorem 不依赖错误的时间反演。查新若发现中心命题已知，停止并向 PI 提交证据，而非换名重做。

交付：`LITERATURE_MATRIX.md`, `MODEL_SPEC.md`, `PREREG.md`, `PHASE00_REPORT.md`。

### Phase 01 — Exact benchmark and inference certification

**唯一目标：** 获得可作为所有后续结果判据的精确数值/数学基准。

- M0：逐式推导连续及离散 KL、有限窗 KL、最优/近最优 LLR、观测噪声下 Gaussian spectral/Kalman likelihood；检验 ξ^6 候选检测时间及单分量全阶不可见性。
- M2：在任意有限格点与 u>0 下证明 Gibbs 稳态、EPR、反射恒等式和全历史不可见性；证明新增测量恢复的充分条件，并给出线性响应表达式。
- 建立精确有限态 Markov/HMM toy model，用 forward algorithm 检验边缘路径计算、记忆误差和 bound 的正确性。
- 建立独立样本与连续路径检测代价的不同定理；对后者不允许直接使用独立块假设。

**Gate B:** 可解模型的公式在独立实现中一致（确定性结果相对误差 ≤10⁻⁶ 或声明绝对容差；随机结果落在预设置信范围），无驱动 KL 与不可见通道满足严格零值定理；有驱动通道的恢复系数为正。禁止把这一阶段写成 Nature Physics 主结论。

交付：`proofs/benchmark.md`, `proofs/symmetry.md`, `src/exact/`, `tests/`, `PHASE01_REPORT.md`。

### Phase 02 — Projected path-space RG and exponent prediction

**唯一目标：** 解析地预测相互作用系统的 θ 或给出明确的高精度数值测定方案。

1. 为 M1 构建 MSRJD functional，重现 equilibrium fixed point 与已知 active operator flow。
2. 选出所有与 time-reversal odd score 混合的算符，计算复合算符 renormalization 和投影选择规则。辨明静态场重标度、时间尺度、观测核及算符冗余。
3. 定义边缘化后 score 的正反差。区分直接不可逆 operator insertion 与通过积分隐藏自由度诱生的非局域 memory vertices。
4. 计算第一个非零阶的 G^C、临界指数与非普适振幅；如果理论只得到 θ=2ω，要追问它是否仅是已知信息几何定律的特例。
5. 对 M2 进行表示论与 RG 稳定性审计，预测全阶禁止或有限阶选择；明确对称性是否能保护不同可见阶数。

**Gate C:** 至少在一个 u≠0 的模型中给出可检验的 θ 预测（控制展开阶数和误差）或说明为何只能用高精度数值。至少一个区别于普通动力学指数或已有直接推论的预测必须进入冻结检验。若仅得到平凡高斯或 2ω 重述且无新机制，不得进入大规模模拟。

交付：`theory/rg_action.md`, `theory/operator_mixing.md`, `theory/projected_score.md`, `PREDICTIONS_FROZEN.json`, `PHASE02_REPORT.md`。

### Phase 03 — Quantitative interacting critical discovery（最高优先级）

**唯一目标：** 在 M1 中实质性确认 C1/C2，并独立测得 θ、z 与耗散奇异指数 ψ。

- 先进行小规模 pilot，只用于确定 burn-in、稳定步长、积分相关时间、估计精度与可行成本；pilot 数据不得混入确认集。
- 用 ξ 二阶矩法等独立测量关联长度；用预注册的自相关/谱 gap 测量 z；独立校准固定点位置和普通静态指数。禁止从 I_IR 拟合反推出 z 后再声称独立。
- 全路径 EPR 用精确离散路径比或经时间步外推的物理表达式计算；采用至少两种背景分离/有限尺寸控制方案区分奇异部分与解析背景。
- 边缘 KL：优先 conditional-score 的解析/数值积分与可认证的 likelihood 方法；对隐藏模式使用独立验证的积分、过滤或序贯 Monte Carlo（报告偏差、退化、收敛）。分类器/变分估计只提供经验证的下界或候选统计量，不能以无法区分 0.5 准确率证明 I_IR→0。若无法获得足够精确的上界，不可宣称指数已确定。
- 检测成本：对预先规定的 δ=0.2 等误差目标，使用真实 LLR 或经证明同阶的测试；评估 block dependence 和有效独立样本数，报告连续观测与独立重启两种结果。
- 至少采用两个微观实现/耦合变体与固定观测核；尝试在同一动力学类中比较不同不可逆算符的可见指数。如果只比较两个不同模型的指数数值，不能证明信息普适类独立。

**确认性数值设计（pilot 后冻结；以下为最低默认标准）：**

| 项目 | 最低标准 |
|---|---|
| 临界尺度 | ≥5 个 ξ 点，可信渐近区间力争 ≥1 decade；更小范围只能作为探索性 |
| 有限尺寸 | 至少 3 个 L/ξ 比或等价严格控制；用固定无量纲观测模式数 |
| 误差 | 独立重复/分块 bootstrap；报告 95% CI 与时间离散化、UV 和估计器偏差 |
| 指数 | θ 的置信区间排除 0；预注册两个候选指数差异检验的区间排除 0；若预测存在可比较误差，解析与数值应在合并误差内一致 |
| 渐近性 | 比较 power law、log correction、crossover、constant；去掉小 ξ 后结果稳定；拟合不通过不等于新标度 |
| 证伪 | 驱动为零、时间反演对称、UV 背景、可见驱动、隐藏独立驱动、观测噪声与历史长度对照 |

**Gate D — headline result:** 在相互作用系统中确认 θ>0；证明检测代价的下界与可达性（或明确只建立下界）；确认 S_corr^sing 的方向和非零性，并排除平凡 UV 效应。必须报告 z 和 θ 的独立测量；若 C1 的严格 ψ>0 未成立，标记为 C1 weaker，不强称 dissipation amplification。若无法超越已知 RG 信息收缩，不启动多体系扩展。

交付：`results/critical/`, 数据与种子、拟合代码、系统误差预算、`PHASE03_REPORT.md`、可独立生成的主图草稿。

### Phase 04 — Symmetry selection and recovery crossover

**唯一目标：** 在有真实相互作用的模型中证明并验证 C3/C4。

- M2 证明全部有限路径长度的 P†=R_*P 与 R-invariant observation algebra，避免将仅二阶 correlation 对称误判为全路径对称。
- 从物理对称群分解选出最小可见测量表示；设计等传感器数、等信噪比、相同空间资源的 forbidden/allowed 对照。
- 在冻结 λ 值、ξ、采样分辨率下计算 I_Cλ 与检测成本。优先解析 weak-g/weak-λ 系数；在 interacting regime 验证预测。对称破缺测量不是改变 Hamiltonian 或外部驱动。
- 检查保持对称性的小扰动（鲁棒性）、破坏对称性的小扰动（leakage/crossover）和非高斯涨落。必要时用 symmetry-breaking ε 与 sensor λ 的独立参数图区分 intrinsic leakage 与观测解禁。
- 若可能，构造一个固定点下两个非零但不同的 θ；若只能展示 θ=∞ 与 θ 有限，明确它是严格观测不可见性与可见性的差异，不声称已得到两个有限普适指数。

**Gate E:** 相互作用模型中存在严格的全历史 no-go 证明、至少一个可实现的解禁通道及其定量预测；数值与理论符合。只证明了一个群论恒等式或高斯单变量可逆性，均不足以验收。

交付：`proofs/selection_rule.md`, `theory/recovery_crossover.md`, `results/symmetry/`, `PHASE04_REPORT.md`。

### Phase 05 — Independent physics replication and constrained dissipation bounds

**唯一目标：** 确认主发现超出首个模型，并量化“可见性下降意味着什么、不意味着什么”。

**5.1 独立物理复现（必做）：** 在 M3 中检验已冻结预测；至少报告对 θ 或 C3/C4 的一个非平凡机制预测、明确失效边界与同一观测资源下的 baseline 差异。禁止拟合之后再定义普适类。

**5.2 隐藏耗散的定量界限（范围受限的增强项）：**

设给定观测路径律 Q，定义一族与物理约束 ℳ 一致的微观模型：

$$\sigma_{\min}(Q;\mathcal M)=\inf_{P\in\mathcal M:C_*P=Q}\sigma(P).$$

- 首先证明标准 DPI 下界 σ_min≥κ_obs，并明确是总 EPR 的下界，不是隐藏部分本身的正下界。
- 对普适无先验情形给出反例：观测轨迹可由平衡模型实现时，下界可以为零；可以加入不可见的耗散循环使真实耗散很大而 Q 不变。在不限制驱动/状态空间时，不应期待有限的普适上界。不能由“看起来平衡”直接推出“至少耗散很多”。
- 在 M2 或一个可解有限态网络中，冻结耦合拓扑、热浴、允许驱动范围、动力学矩阵/响应约束，再求兼容 EPR 下界。以解析优化或 primal-dual certificates 证明 tightness/最优性；如只得候选界，报告不紧的原因。
- 尝试比较 κ_IR 与 σ_min 以及真实 σ 的临界缩放，检验量化先验对下界崩溃的影响。隐藏耗散的条件下界可写为 σ_min−κ_obs，在统一时空归一化下解释。
- 无法得到超越 DPI/现有 tightest-bound 方法的新界时，保留严格 no-go 及局限，结束这一支线，不阻塞 C1–C4。

**Gate F:** 至少一个独立相互作用/格点物理实现支持中心预测，或有预注册的失败边界及原因（后者不算独立复现）。隐藏耗散增强项单独标为 PASS / NO NEW BOUND / NOT IDENTIFIABLE。

交付：`results/replication/`, `proofs/dissipation_bounds.md`, `PHASE05_REPORT.md`。

### Phase 06 — Optional quantum extension: a gated project, not a required section

**启动条件：** Gates C、D、E 的核心结论通过，Phase 05 已完成确认性测试；且查新后存在明确非经典预测。未达到即标为 DEFERRED，不影响主线。

**候选体系：** 局域 Lindblad 开放自旋/玻色子模型，有已知临界点和可定义的热力学逆过程；先考虑可精确对角化的小系统与输出记录，随后用可控多体方法。Young et al. 的耦合 Ising 非平衡固定点仅作为对照，不默认其量子来源必然导致量子信息新物理。

- 区分完整系统–环境过程、输出场状态或 process tensor、测量记录；明确 antiunitary reversal、reverse instrument、热浴和驱动。若采用量子相对熵，先证明其与熵产生的联系，或只称为过程可辨识度。
- 固定被动记录/允许的 measurement instruments、资源（采样、通道数、测量强度、backaction 与能量预算），比较局域测量、不同解缠方式及允许的 collective/POVM 测量。
- 选择一个真正量子问题：例如局域交换测量代数全部不可见，而在相同输出资源下非交换测量能恢复时间反演奇信息；或量子临界尺度下受相干性保护的检测指数与匹配经典基准不同。须控制经典隐藏状态模型、额外测量资源及探测扰动。
- 用 trace distance/Helstrom 与适用的 quantum Chernoff bounds 计算可达检测成本。不可仅将 KL 替换为 quantum relative entropy 即宣称量子理论。

**Gate Q:** 有一个经证明/高精度检验的非经典差异，无法归结为有效经典临界动力学、不同观测资源或测量 backaction。如果只有形式推广或小系统数值趋势，移至独立后续项目；不增加主论文负担。

交付：`quantum/FEASIBILITY.md`，仅 Gate Q 通过后写正式理论与结果。

### Phase 07 — Manuscript, adversarial audit and release

**唯一目标：** 以明确证据支撑论文的中心物理发现。

- 每条主张对应 theorem/assumptions、证明页码、预注册检验、原始数据、独立验证、失效域与最近竞争文献。明确标注 exact / perturbative / numerical / conjecture。
- 由独立 agent 从零检查时间反演、KL 上下界、EPR 归一化、临界背景、RG operator closure、样本独立性、估计器 bias、选择规则的全阶性质及量子主张（如有）。
- 从干净环境重建全部主图、测试和数值回执；冻结 commit/tag、随机种子、参数表、数据哈希、计算成本。撰写 Letter、Supplement、独立推导和可复现实验包。
- 将负结果和反例保留；不能为达到期刊目标调整或删除验收标准。

**Gate G:** 所有 headline claims 均有对应证据与可复现记录；不存在将标准恒等式包装成原创、将奇异背景发散冒充新现象、或将零分类能力冒充严格不可辨识等错误。

---

## 6. Baselines and competing explanations

| Baseline | 要排除的替代解释 |
|---|---|
| 完整路径 KL / 已知 stochastic EPR | 观察到的变化是否仅由总耗散变化产生 |
| Caballero–Cates 的 stealth EPR scaling | 是否只是复现既有奇异耗散指数 |
| Nardini Fourier EPR / Harada–Sasa | 是否把耗散谱误当成观测边缘 KL |
| Raju–Machta–Sethna Fisher RG | 是否只是已有无关参数信息收缩的直接改写 |
| 常规 ν、η、z、ω 与 RG correction-to-scaling | θ 是否由标准动力学预测完全解释 |
| Markov approximation / waiting-time / higher-order time series | 非 Markov 记忆是否被正确保留 |
| 最优 LLR、经认证 conditional-score 方法；分类器仅作下界 | 估计器容量、样本不足是否造成假隐形 |
| 对称保持与对称解禁同资源传感器 | 恢复是否仅由增加信息通道或信噪比引起 |
| 隐藏独立驱动、平衡兼容模型 | 是否只有平凡隐藏耗散或先验依赖 |

不把击败机器学习 baseline 作为论文验收指标。核心是物理理论先验预测及最优统计极限，而不是分类器 leaderboard。

## 7. Main article plan

**Working title:** Renormalization theory of thermodynamic information

若最强结果是临界检测成本和对称性解禁，候选题目：*Critical slowing down of the observable arrow of time*。若 C1 未达到严格耗散增强，不采用 *increasing dissipation* 的标题或摘要措辞。

| Figure | 内容 | 必须支撑的物理结论 |
|---|---|---|
| Fig. 1 | 相互作用临界模型，奇异 EPR、完整与边缘路径的区别 | C1：真实临界奇异耗散与可见性的分离 |
| Fig. 2 | 投影算符 RG、预测 θ；独立实测 z 和 θ，误差与有限尺寸塌缩 | C2：非平凡临界检测代价 |
| Fig. 3 | 具有相同动力学临界行为的不同信息通道；对称代数与禁止规则 | C3：全历史不可见及信息选择定则 |
| Fig. 4 | 相同测量资源的对称解禁、预言与实测 crossover | C4：改变观测耦合可恢复时间箭头 |
| Fig. 5（可选） | M3 独立复现或条件耗散下界；量子结果仅 Gate Q 通过才替换/加入 | 跨模型适用域与独立物理价值 |

Main text：物理问题 → 已有 stealth EPR 与边缘路径之区别 → 相互作用临界定量结果 → 选择规则 → 可控恢复。Supplement：路径测度基础、M0 精确基准、MSRJD/RG 详证、估计与检测界、模型与数值收敛、条件耗散界限、失效例。

### Conditional target abstract（成功时才可使用）

Emergent equilibrium dynamics need not imply that the underlying arrow of time remains experimentally accessible. We develop a path-space renormalization theory that distinguishes thermodynamic dissipation from the information retained by critical fluctuations. In interacting critical systems, we establish the scaling of observable irreversibility and identify conditions under which the time required to discriminate forward and reversed dynamics grows faster than the relaxation time. We connect these limits to symmetry selection rules that can render irreversible currents invisible to entire classes of measurements. The same rules predict how suitable observation channels restore the arrow of time without changing the underlying dynamics. Our results delineate the physical conditions under which macroscopic reversibility conceals microscopic nonequilibrium.

此摘要只有在相应核心结果通过后才可使用；严格 ψ>0、量子差异和新耗散下界均按实际结果决定是否加入。

## 8. Final go/no-go criteria

| 结果状态 | 决策 |
|---|---|
| C1–C4 均成立，且相互作用指数有独立理论/数值证据、对称解禁有预测、独立模型验证成功 | 冲击 Nature Physics；并非接收保证 |
| C1 未确认严格增强，但 C2–C4 具有不可由已有理论直接推出的强新结果 | 重新评估 Nature Physics 或 PRL/PRX 定位，不使用强反常叙事 |
| 只得到 M0、高斯、DPI、群论恒等式、已有 2ω 定律 | 不满足本项目目标；停止、归档或按实际增量投稿 |
| 相互作用指数不可认证、模型缺少物理热力学定义、关键新颖性已被前人覆盖 | No-go，报告具体阻塞；不得通过不断换模型或降低标准延长项目 |
| 新条件耗散界限不成立、量子推广无非经典结论 | 保留负结果；不影响已经通过的经典主线 |

## 9. Agent execution contract

项目以 mathematical propositions 和 physical falsification 为中心。给 Codex 的每个 Goal 只包含一个当前瓶颈；完成一个 Gate 后才进入下一项。优先解析/符号推导，再小规模数值检查，再确认性高精度数值。不得同时展开所有模型、投入无边界 GPU 搜索或反复修改目标。

建议目录：

```text
TIRG/
  ROADMAP.md
  PREREG.md
  STATUS.md
  LITERATURE_MATRIX.md
  MODEL_SPEC.md
  goals/
  proofs/
  theory/
  src/
  tests/
  results/
  figures/
  quantum/
  manuscript/
  reports/
```

每个 Goal 必须给出：唯一科学任务、现有证明/基准、具体推导路径、预先冻结的 PASS/FAIL/INCONCLUSIVE 判据、计算预算及停止条件、复现命令和结果清单。默认先用 CPU 符号计算与短 pilot；正式长运行前须冻结需求和预算。预算不足则写 INCONCLUSIVE，不编造结果。正式检验和 pilot 必须分开，负结果保留。

### Immediate first goal (Goal 00.1)

**Only one target:** 完成 Caballero–Cates 2020 与 Raju–Machta–Sethna 2018 的逐式原创性审计，精确定义真实边缘路径 KL 与已有 EPR/Fisher RG 的差别，并给出一个可计算的相互作用模型中未被已有理论直接推出的候选预测。不得提前开展长模拟、量子分支或额外模型搜索。

验收：提交不少于一个数学化候选预测（含假设、观测核、已有结果是否直接蕴含该预测、反例和验证路径），以及具体原文公式的可复查引用。如果不存在这样的缺口，直接判定核心路线 NO-GO。

---

**项目原则：** 不追求额外定理数量。只有在真正的物理临界现象、可独立计算的信息标度、严格选择定则以及定量测量预测形成闭环时，才称为热力学信息重整化理论的成功。量子与耗散界限是潜在放大器，不是为了“更宏大”而人为增加的工程任务。
