# 真实有限驱动的奇偶稳态混合：完整原 A 五帧的非微扰 J×asymmetry 恒等式
**适用真实原 3D finite Fourier Galerkin、实际连续固定驱动 g、H 与原五帧 detector；** 数学构造，不改变实际 protocol，不采样或开启确认。它不是 weak g 的 Taylor 公式，也不假设实际稳态为 Gibbs/Gaussian。目标是把之前真实 χ2-free weak 混合延长为 exact finite-drive 结构；实际定量 p RG 投影仍待证。

## 1. 真 ±drives 的混合密度和 exact current decomposition
令 R 为场反号×πx 平移，原 A 读出满足 O_A(RX)=O_A(X)。固定偶 passive U，b_±=b0±b1，b0=−∇U，b1=原 gβ_unit+实际 H e0（共同符号翻转），因此 b_−=R_* b_+。这里 −drive 仅为实际 +drive 的坐标共轭，不是另购物理实验。两真 invariant ρ_±=ρ_+∘R^{±1}，定义
 ρ_s=(ρ_++ρ_−)/2,   d=(ρ_+−ρ_−)/(ρ_++ρ_−)∈(−1,1).
ρ_s R-even，d R-odd；实际物理全场静态 asymmetry，而非人工 readout p。真 flux J_±=ρ_± b_±−∇ρ_±。定义
 V_s=(J_++J_−)/(2ρ_s), V_a=(J_+−J_−)/(2ρ_s).
二者都严格 δ_{ρ_s} 无散，分别 R-even/odd。逐项展开得 exact
 V_s=b0−∇logρ_s+d b1,
 V_a=(1−d²)b1+d V_s−∇d.
因此真 even current
 **V_s=P_sol^{ρ_s}(d b1)**，
且 ∇d=P_grad^{ρ_s}[(1−d²)b1+dV_s]。
这是真实有限驱动、非微扰的 product identity：所有 even stationary current 均来自 physical asymmetry d 与 odd physical driving b1 的乘积。对任何原 A observable skew W (R-even)：
 Eρ_+[v_+·W]=Eρ_s[V_s·W]=Eρ_s[d b1·P_sol^{ρ_s}W].
它不需要未知二阶 stationary score、也没有把 bare Cole-Hopf λ 当成物理 p。只要 d b1 的实际相机投影受到统一控制，即有真物理 instantaneous J×asymmetry 结构。相机如 B 不满足此 R 偶约束，odd current 可以直接可见。

## 2. 真 stationary、严格 camera-reversible 的奇流 reference
定义 b_ref,±=∇logρ_s±V_a，K_±=Δ+b_ref,±·∇。ρ_s 为真 stationary，K_−=K_+† 且 R_* K_+=K_−。由于 detector A R-even、原噪声独立同分布，K_+ 的**完整原五帧前后 law 严格相同**，任意 h、任意幅度 V_a。这不同于实际 +drive 可能不可逆。

该 reference 并非擅自替换物理生成元：存在性有 true finite-dimensional construction。ρ_s smooth positive，b_ref,+ = [ρ_+ b_+ +ρ_− b_−†]/(2ρ_s)，其中原真实 reverse drift b_−†=2∇logρ_−−b_−。旧 actual Fisher/drift moments 给 Eρs||b_ref||² finite；同理 w_s,V_a L² finite（convex conditional average）。reference stationary Fokker–Planck equation 与系数 integrability 成立；使用 [Trevisan, superposition principle, 2016](https://arxiv.org/abs/1507.01357) 的有限维 lift，配合 smooth locally Lipschitz drift 的局部 uniqueness，即有 stationary initial-law nonexplosive reference martingale solution。这里无须宣称从每一个非典型 x 都有 uniform mixing。标度上一切 regularity 常数仍另付。

真实 b_± 与该 reference 的差 exakt:
 δ_+ = b_+−b_ref,+ = (∇d+V_s−d V_a)/(1+d),
 δ_− = b_−−b_ref,− = (−∇d+V_s−d V_a)/(1−d).
d 可在极端 hidden configurations 接近 ±1，绝不能视作统一小量。上述是实际 all-g, 不含未证的 Taylor truncation。

## 3. 完整 noisy movie 的有号 mixed 结构（不要求全 path density expansion）
取任意 bounded characteristic product ∏M_i(Y_i)，i=0,…,4，M_i(x) 指对原独立 detector noise 积分后的 R-even multiplication。对每 gap 的 exact adjoint telescope，把左右 semigroup 移向函数（真实 ρ_±，同一个正向 kernel），定义 F_{r,s}^{±},G_{r,s}^{±} 为前后观测因子乘积链，W_{r,s}^±=F_{r,s}^±∇G_{r,s}^±。前后 direction contrast：
 Δ_A^{±}=2 Σ_r∫ Eρ_±[v_±·W_{r,s}^{±}] ds.
R conjugacy 给 Δ_A^+=Δ_A^−。因此令 W_s=(W^++W^−)/2（偶），W_a=(W^+−W^−)/2（奇）：
 **Δ_A = 2 Σ_r∫ 〈V_s,W_s〉_{ρ_s}+〈V_a,W_a〉_{ρ_s} ds.**
对上节 stationary pure odd reference K_± 构造同 detector/gap 的 W^0_s,W^0_a；其 V_s^0=0 且 complete Δ_A^0=0，因此 Σ∫〈V_a,W_a^0〉=0 精确（单 gap 各项未必各自0）。最后
 **Δ_A = 2 Σ_r∫ [〈d b1,P_sol^{ρ_s} W_s〉+〈V_a,W_a−W_a^0〉] ds.**
第二项每条 forward semigroup 差均可用实际 vs K_± 的 exact Duhamel，插入 δ_±·∇；链因子 M_i 原样，故所有剩余项包含上述 true asymmetry d 或 ∇d 或 V_s（V_s 自身即 d b1 的真 Hodge）。这是一条**真实全电影 finite-drive mixed identity**，其两端都可直接定位 actual signed projection；与 weak χ2-free 恒等式兼容。代入小 g 时 d=gχ1+… 才恢复 previous mixed term，而本页未假设 weak。

当 d≡0，∇d=0,V_s=0,δ_±=0，A 完整 movie exact reversible，哪怕 V_a 非零。这将物理 stationary parity asymmetry 与 pure odd current 分开。实际 d 的整体 norm 可能因 hidden UV 很大，且 observed p 是 RG energy-like scaling field 的相机相关 overlap，不能直接把 d 的全局幅度等同 p。

## 4. 可用但尚不够的相对熵与投影价格
stationary initial relative entropy D(ρ_±||ρ_s)≤log2；对合法 localized Girsanov，path relative entropy to pure odd reference 上界 D(ρ_±||ρ_s)+T/4 Eρ_±||δ_±||²。这种 bound 主要受 global d 与不可见模式影响；KL 无三角不等式，不能由与可逆 reference 的两边 KL 直接推出实际 forward-vs-reverse KL。
有用的 exact even defect energy 形式：令 C=V_s−dV_a，
 ½Σ_± Eρ_±||δ_±||²
 =Eρ_s [ (||C||²+||∇d||²−2d C·∇d)/(1−d²) ].
若局部/相机条件后可定价，这是真实非微扰 drift difference 的明确组合。特别地，d=0 时恒为0；但不能把它误作完整 A KL 的定量上界，也不能只靠全场 d smallness 来声称固定物理临界 scaling。

真正目标：把完整 detector signed numerator 的两项分别投影到相机兼容的 energy-like p 方向与 actual J；为真实 finite-drive 条件 d、δ 的高低 sector 付款、排除其他 slower terms，并证明共同时间规范或短时阶。数学公式已精确，实际三维定量非零与支配性仍待证，Gate D NOT PASS。未新采样或改变原协议。

## 5. 真 parity Fisher、odd current energy 与实际参考路径代价的精确二次恒等式
上述 d, V_s,V_a 均为真实 active ρ 的组合。有限 R 的 true Fisher 及漂移矩保证 w_±,v_±,w_s,V_s,V_a 的 L²。d 的导数也有 exact
 ∇d=(1−d²)(w_+−w_−)/2.
令 I_d=Eρ_s ||∇d||²/(1−d²)，是两边相对 ρ_s Fisher 的均值。由 V_a 的 true-ρ_s 无散式，测试 atanh(d)（先将其导数换为 1/(1−d²+η)，η>0；V_s 相关项是另一个 scalar(d) 的 gradient，积分消失），再单调/支配极限得到
 **I_d=Eρ_s b1·∇d≤Eρ_s[(1−d²)||b1||²].**
因此 actual asymmetry Fisher 由真实 physical gradient coupling 产生；它没有被 bare g 或纯坐标 p 假定。

定义 even-flow energy deficit
 E_def = ½Σ_± Eρ_±||v_±||² − Eρ_s||V_a||²
       = Eρ_s ||V_s−d V_a||²/(1−d²)≥0,
第二等号由 flux 加减的显式分母展开。它说明不可见 odd reference 流携带的部分耗散可以从实际总 current energy 精确剥离。相同 R-conjugacy 下两边总耗散相等。§4 drift cost 的 cross term 也恰好消失：写 C=V_s−dV_a，Eρ_s[d C·∇d/(1−d²)]=0；先带 η 的分母分别为 V_s·∇scalar(d),V_a·∇scalar(d) 再取极限，combined integrability 由 sqrt(I_d E_def) Cauchy。因此
 **½Σ_± Eρ_±||δ_±||² = I_d+E_def**.
这是真非微扰 parity reference 的有限时间漂移代价，完全真实 ρ；仍包括 hidden all modes，可能远大于可见的弱 KL 信号。

## 6. 严格从参考路径走到实际 observed KL：不使用非法 KL 三角
令 actual A 前后 movie densities P,Q (Q 是 P 的帧反序)，pure odd reference 的可逆 observed movie N。真实 initial parity Jensen–Shannon J_s=½Σ D(ρ_±||ρ_s)。stationary localized Girsanov entropy inequality、真实同 detector data processing 与 R-conjugacy 给
 JS(P,Q) ≤ ½[D(P||N)+D(Q||N)] ≤ J_s+T/4 (I_d+E_def).
这里 JS(P,Q)=½D(P||r)+½D(Q||r), r=(P+Q)/2；第一 inequality 是 JS 的 reference density minimizer identity，第二利用 N reversal-invariant。没有把 JS 上界直接冒充 KL 上界。

实际独立 Gaussian detector whiten 后 (共 Dobs 维) density p(y)=M E exp(−||y−Z_f||²/2)，q 同样。Jensen 给 p(y),q(y)≥M exp[−||y||²−M₂]，M₂= max E||Z_f||²,E||Z_rev||²（任意 mean；同 stationary marginals 实际相同）。因此 |log(p/q)|≤||y||²+M₂。令 s=(p−q)/(p+q)，由于 time reversal，D(P||Q)=D(Q||P)=∫r s log((1+s)/(1−s))，且 JS≥½∫r s²。固定 whitened core ||y||≤L，B=L²+M₂；由 |atanh(s)|≤[B/(2tanh(B/2))]|s| 在该 core，
 **I_A ≤ [2B/tanh(B/2)] [J_s+T/4(I_d+E_def)] + E_r[(||Y||²+M₂) 1_{||Y||>L}].**
最后的尾可用 true detector high moment，若 p>1，≤ E_r||Y||^(2p) [L^(−2p+2)+M₂ L^(−2p)]。这才是合法 actual finite-drive movie KL upper interface；不需要伪造 KL triangle。系数与 all-field parity entropy 可能过大，当前未数值封闭 original frozen Gate D。要证明 J×p dominance，仍需要替换全场费用为 true conditional/movie signed projection，或者得到实际 fixed-drive uniform bound；本页只给精确结构与完整合法推导。
