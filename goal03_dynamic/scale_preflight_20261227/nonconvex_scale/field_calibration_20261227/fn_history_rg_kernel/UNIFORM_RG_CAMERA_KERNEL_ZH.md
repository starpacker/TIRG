# 固定相机的物理算符混合、竞争RG方向与无DQM全电影KL判据

**范围**：独立校准路径的数学开发；没有采集新物理状态、打开确认集、改相机、改原冻结时间，亦没有把被动、Gaussian 或一圈结果替代真实三维固定驱动。以下精确条件定理并非其假设已验证。Gate D 尚不通过。

## 1. 真正的混合参数是物理观测中的相对 Wilson coefficient

假定归一化 Ising fixed point 的标量 spin primary σ 与 energy primary E，维度 Δσ<ΔE，规范化二点函数，E 减去 identity。固定物理相机实际测量的微观标量 X 在尺度 b 对非零空间波数的 RG 展开为

  X_b = Aσ b^(−Δσ) σ + A_E b^(−ΔE) E + remainder.

对于固定信噪比，除去 spin 主幅，得到 (O_b=σ+p_b E+o(p_b))，
(p_b=(A_E/Aσ)b^{-(ΔE−Δσ)})；要求 Aσ、A_E 均真实非零，且归一化在固定空间波矢、窗口、时序、噪声的联合路径中统一。平移不变的常数 identity 在非零 Fourier 模消失。指数差来自两个固定点维度而非某条裸 drift 常数。若系数随 b 有无界 crossover，或更低维 parity-even observable 存在，或真正 A_E=0，通式无效；多个同阶 operators 需向量化，log resonance 不保证纯幂。

Caballero–Cates, *Stealth entropy production in active field theories near Ising critical points*, PRL 124 240604 (2020), Eq.11 and §I of supplement: https://arxiv.org/html/2002.02281v3 。其一圈在 d=4−ε 给 λ 与 λ+κ1 的独立流；代入 χ=(2−d)/2+O(ε²)、z=2+O(ε²)，得 ωλ=1−ε/6+O(ε²), ωJ=1−ε/4+O(ε²)。静态 Δσ=1−ε/2+O(ε²), ΔE=d−1/ν=2−2ε/3+O(ε²)，故 ωλ=ΔE−Δσ+O(ε²) **仅一圈一致**，不是 λ=p 的全阶定理。文章讨论的是减去非普适背景的总奇异 EPR，而非有限观测预算电影 KL；二者不同。

若 j 的 TR-odd scaling eigenfield 归一化非零且 j_b~b^−ωJ，并且 B 整电影 direction-sensitive 差首阶 j_b 而 A 首阶 j_b p_b，则 KL 指数差 2(ΔE−Δσ)，不需知道 ωJ 的确切三维值。在 ε 展开中 θB=2−ε/2+O(ε²)，θA=4−5ε/6+O(ε²)。候选差 2−ε/3+O(ε²)。三维常用 ΔE≈1.412625、Δσ≈.518149 推导条件差约1.78895；不是三维非微扰证明。

**坐标陷阱**：若 `X→X+δ F(X)` 仅是全局可逆变量换元，则 generator（含 Itô mobility/noise）、stationary endpoints、transition kernels、detector readout 均共同换元，整电影概率严格不变。纯坐标 Ward tangent 与任意逆变换二阶 cross tangent 均为零；单独替换为 σ+pE 而固定动力学不是同一变换。只有物理观测 X 的能量投影相对于同一真实 normalized dynamic field 有不可消去的 Wilson coefficient，才可称物理 p。若动态 action 也有冗余同维混合，观测系数与 action correction 的总响应在 quotient 中才不变。不能用 Cole–Hopf 的裸逆读出代替真实 invariant mixed score，也不能从一个静态 covariance 直接认定该 field。

## 2. 精确路径 parity 分解及比 j p 更危险的竞争项

对原 A 平面波矢，内部 R=spin flip × x-translation π，固定 A 的 σ Fourier readout，翻转其 E readout；B 的可见闭合 triad 不具同样全模式固定。R 与电影 reversal T 交换。对固定实际 normalized latent path probability P，设 signed projections

  S_± = ((I−T)(I±R)/4) P.

这是真实非微扰 measure identity。若 O_A 为纯 σ，pushforward 后 S_- 严格看不见；A 的实际 R-breaking readout 有 p 时，通过 O_A(p) 把 S_- 的首阶 j_p 传播到可见 antisymmetric density。纯 J 控制族若有 exact T P_j=R P_j=P_{−j}（例如已证明 stationary μ0 的纯 solenoidal controlled family），则 S_+≡0，不只 Taylor 线性为零。若实际物理 family 有 stationary density 变化、mobility/noise 变化、RG memory 或非线性 source，则必须核实这个 exact conjugacy，不能把 physical g 的符号翻转误当 reversal。

一圈中 2ωJ=2−ε/2，ωJ+ωp=2−5ε/12，故纯 J² 候选衰减反而更慢（差 ε/12>0）。A 中此项必须有精确 TR/parity 禁止或均匀更快的抑制；哪怕 coefficient 小但非零，也可最终夺主。若只知道 R parity，j² 为 R-even，不能排除。只有 RG 对 R、T 的严格联合等变性及 j 属于双 odd scaling direction，方可用 T-even 的 j² 排除；物理 bare g 混合两方向，不自动成立。

竞争项清单：
- TR-odd/R-even 独立 dynamic scaling fields (e.g. field-even action vertex from cubic gradient drift or noise-current composite)，其 leading irrelevant exponent 必须 >ωJ+ωp 或实际相机投影为0。普通 engineering dimension 不够。
- TR-even/R-odd 其他 asymmetric fields，如 odd local potential/renormalized magnetic residual、field-dependent mobility 与对应 noise、active ∇² nonlinearities 的 equilibrium partner。它们与 j 的混合若 ω≤ωp 竞争主导，相关磁场 h 若未真的临界调零甚至破坏固定点。不能用 uniform mean=0 证明全静态 Z2。
- 更高奇数/偶数 primary、descendant 与 detector nonlinear mixing 中 `E′` 等 parity-even 项；空间 derivatives of σ 不直接破 A 的 R selection，但时间 nonlocal observable 和 hidden memory 必须作为路径 operators 检查。
- nonlinear RG forcing/resonance induces even dynamic field from physical drive products，可能产生 logs 或更慢 eigenfield。Pure-coordinate perturbation 应 quotient 掉，不可算作独立物理方向。
- 动态 macro time τ_b、matched window、noise distribution 与 physical stationary initialization 也是该 operator expansion 的条件。工程 h=.004 对 physical Δt∝b²，而 τ∝b^z；z≠2 时不是固定宏观时序。旧 finite-R projected current 证书只给 h→0，不能外推 uniform b 与原冻结 h。

实用必要匹配：对同一真实 path family，从 signed S_- 与 S_+ 取得经过相机的 frozen observable vector；比较 independent parity-even/TR-odd directions，而不是从总 EPR 拟合 p。目的是证明 (S_+) 与 readout 传递后 A 的首项 = j p 的真实 nonzero operator，且所有竞争项在下面 kernel norm 中 o(jp)。

## 3. 无 DQM 的两侧 full five-frame KL 定理

P 与 Q=T_*P 在原 Gaussian detector 下有严格正密度，m=(p+q)/2，a=(p−q)/(p+q)∈(−1,1)。因 T involution，D(P||Q)=D(Q||P)，精确
[
 I=\int m a \log[(1+a)/(1−a)]=2\int m a\operatorname{atanh}a.
]
从 `atanh a/a≥1` 得 (I≥2\int ma²)。若 bounded reversal-odd test f（|f|≤1）使 (|E_P f−E_Qf|≥cα_b)，Pinsker 给 (I≥c²α_b²/2)。反向 X² finite 或 (\int ma²/(1−|a|)≤Cα_b²) 给上界。此处不需要任何 DQM 或 weak parameter limit，适用于真实每个 b 的 P_b。

**可操作的 Gaussian noise exact kernel 上界**：以原冻结 detector 协方差白化整电影（同帧协方差重复，T 仍正交），latent camera frame vector law ν，Q 的 latent law Tν。维度 D 固定。令 σ=ν−Tν，k_x(y)=(2π)^(-D/2) exp(−||y−x||²/2)。若 Tν 在 ||x||≤B 球内有质量≥c>0（可由统一二阶矩给出），则
[
 q(y)=\int k_x(y)d(Tν)(x)\ge c (2π)^{-D/2}e^{-\|y\|²/2-B\|y\|-B²/2}.
]
任取 δ∈(0,1)，Young 得 (q≥c_0 γ_{1+δ})，其中 γ_precision(1+δ) 标准中心 Gaussian，(c_0=c(1+δ)^{-D/2}\exp[-B²(1+δ^{-1})/2])。
于是精确 weighted square bound
[
 I≤χ²(P,Q)≤c_0^{-1}\int [\int k_x(y)dσ(x)]²/γ_{1+δ}(y)dy
 =c_0^{-1}\iint K_δ(x,x')dσ(x)dσ(x'),
]
其中通过 Gaussian 完平方
[
 K_δ=(1−δ²)^{-D/2}\exp\{δ(\|x\|²+\|x'\|²)/[2(1−δ)]+x·x'/(1−δ)\}.
]
注意 kernel 的正负 signed cancellation 必须保留，不能对 signed product 点态取不等式；先对 density difference square 积分再用共同 reference denominator。若 \(\int e^{(1+δ)\|x\|²/[2(1−δ)]}d|σ|<∞\)，Tonelli/absolute-integrability 确保交换；更弱时可直接定义 Hilbert convolution norm。正定 kernel 展开为所有多重指标 α 的平方和：
[
 \|σ\|_{K_δ}²=(1−δ²)^{-D/2}\sum_{α} \frac{|\int e^{δ\|x\|²/[2(1−δ)]}x^α dσ|²}{α!(1−δ)^{|α|}}.
]
这是严格上界的实际 target，不只四阶 moments 或局部 current。统一 weighted-TV O(α_b) 足以，因为正定 Cauchy bound K(x,x)；可用更弱、保留符号的核范数。δ>0 可任意小，所需 exponential weight 逼近 e^(||x||²/2)；冻结 SNR 可能使这个绝对权重过强，不能默认真实跨尺度有界。δ 固定时常数与维度、B,c 有关，只要不随 b 漂移就不影响 exponent。这也解释为何每有限 R quartic tails 不够：常数可随 R 指数级恶化。

若有真实 frozen normalized P_A,b、P_B,b 的 bounded reversal-odd witnesses 分别≥c_A|j_b p_b|、c_B|j_b|，同时其 signed latent K_δ norms 分别≤C_A|j_bp_b|、C_B|j_b|，且球质量统一，则 (I_A=Θ(j_b²p_b²), I_B=Θ(j_b²))，故两者均非零不同 exponent。条件定理有效而实际3D mixed matching 与 uniform tail 尚未付款。

## 4. 现有证据上的实际匹配诊断与下步

原物理 Gaussian stationary energy tangent 已给去均匀 shift 的正 covariance，且三维固定低 k 时 UV sum 收敛；Gaussian full physical weak g² A movie 192 cells 的七类非零、九类真零与方向性 finite gap 也严格。但实际 interacting A weak g² old two rules 的符号不一致，不能用 Gaussian 正号替代。最新真实 A/B projected conditional currents R3–6 均非零，是有限 R 短 h 的严格证据，双方同 h² KL lower order；尾态可极罕见，无法给统一 b 系数。实际 B calibrated passive weak finite lag 有严格 lower，仍非 true fixed active population。

本目录 `normalized_matching.py` 重分析原许可的六份**无序** static receipts（每个 SHA 验证，不提取时间箭头），沿用已有 full shell orbit、跨根 centering、Poisson control，去掉瞬时零模，计算物理 E=(1/2)(φ²)_k，(ρ_k=Cov(X_k,E_{-k})/√(Var(X_k)Var(E_k)))。归一化避免 raw p proxy 因 X/E 单位不同而误比。Poisson control 以 true continuous drift 对有限步 snapshots 估计，仍是 nominal。

Fine roots 的 Poisson normalized covariance (K=9,18,45)：
- R3: (.007604,.009378,.008506); (.015062,.016700,.012959)
- R4: (.005406,.007007,.008192); (.022366,.019695,.015997)
- R5: (.026696,.025100,.019623); (.011368,.011505,.014064)
所有点估计正；R3/4 一根误差相当大，R5 两根差异明显。相同 shell 双根均值非下降，故不支持从这三组代理直接认定 b^−.894 的 Wilson ratio。Energy observable 零模删除不是完整 Ising primary 匹配，Poisson on finite-step 不是 continuous true population，未作 CI/gate 声称。保存所有原数、jackknife、raw SHA，不挑根。最合理是把它看作 physical parity mixing 的待验证 proxy 而非指数证据。

真正的下一步（无额外物理采购前提）：
1. 在实际 calibrated passive operator 用已严格 Hodge/Poisson certificate 估计原物理 χ1 的去 shift energy/spin overlap，保留多 shell vector，而非只选一个正 proxy；明确 projection onto canonical E 与其它 directions 的 normalizations。实际 true fixed drive Wilson amplitudes 尚需另有 uniform RG 定理。仅有限 R 静态 covariance 无法识别动态 T_Je 是否非零。
2. 把 original physical actual five-frame 2-jet 的 stationary χ1、solenoidal current、dynamic propagation、readout/normalization、initial law 全放入 quotient，检查纯 J² 与其它 competing fields 的 T,R parity；采用旧 frozen bounded test source-only 设计，不能拿实际 outcome 调制。已找到 actual passive B first-order；A mixed dynamic sign 仍是具体最先失败的相互作用校验。
3. 对每个归一化 true path law，直接用上述 signed Gaussian smoothing kernel 的有限阶/尾部 decomposition；既有 frozen A/B bounded witnesses 只付 lower。上界必须统一控制全 signed kernel (或另一个严格 entropy bound)，不能从有限 moments 代替。用 true RG dynamic operator convergence 与 τ_b 匹配才能给 uniform b；暂无足够归档为这个证明付款。

**判决**：得到可精确检查的无DQM全KL criterion 与竞争方向清单，保留 actual p proxy 的尺度负结果。尚未完成真实三维非微扰 p、j RG 投影及 uniform full-film asymptotics，Gate D NOT PASS。
