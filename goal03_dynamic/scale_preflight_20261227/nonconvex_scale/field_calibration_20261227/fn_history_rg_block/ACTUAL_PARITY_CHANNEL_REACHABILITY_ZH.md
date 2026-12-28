# 实际物理双通道有限电影：奇可达性、符号源与统一标度的独立充分条件

2026-12-28；实际相互作用、固定物理驱动、原 A 相机五帧同一 Gaussian detector。不添采样、不改间隔、不打开确认。本结果是新的真实生成元/Dirichlet 结构，不是已经证明 K_*²/(1+B_*)=ξ^{o(1)}。

## 1. 精确双通道

实际两符号驱动 b_σ=b0+σ b1, σ=±1, R_* b_+=b_−，b0 是真被动梯度，b1 是真实局域 Fourier 生成顶点（不是 RG eigenfield）。A camera O(Rx)=O(x)。ρ_σ 为真实固定驱动稳态，ρ_s=(ρ_++ρ_−)/2，d=(ρ_+−ρ_−)/(2ρ_s)，s=√(1−d²)>0。V_s= b0−∇logρ_s+d b1 是真实偶无散流，V_a 为旧奇流。已证 V_s=P_sol^(ρ_s)(d b1)。

令 π(x,σ)=ρ_s(x)(1+σd(x))/2，为真实 joint stationary law（σ 固定，不引入物理过程）。在 L²(π) 生成元 L f_σ=Δ f_σ+b_σ·∇f_σ。设 ζ=(σ−d)/s，条件均值0、条件方差1。任何 f=f0+ζ f1，二范精确 ||f0||²+||f1||² in ρ_s。J=diag(1,−1)。观察乘子 M_i(x)（实际独立 detector 在每帧积分后的 likelihood/box 概率）为同一 scalar multiplication，和 J commute。初始/终止常数 e0=(1,0)。

实际双通道生成元：
 L00 f=Δf+(b0+d b1)·∇f,
 L10 f=s b1·∇f.
后者因两真实漂移的条件方差求差，完全不需反向得分。真实 Dirichlet identity
 <u,L v>+<L u,v>=−2 Eπ[∇u·∇v].
且 ∇ζ=−∇d/s+ζ d∇d/s²（对两符号逐项微分）。所以
 L01* f=−s b1·∇f+2(∇d/s)·∇f.
这是精确的 actual offdiag adjoint cancellation，而非只保留 P_sol 投影。

J L* J 为对照 contraction generator（不当成新的物理模拟）。原前后电影矩差正好比较 L 和 J L* J：倒序 adjoint，J 穿过所有 scalar M_i 且端点 e0 不变。R 对 A detector 恒等使实际 + drive 与 joint mixture 有同一电影密度。因此确实是原 +drive 的方向差，不是改变 drive labels 后差。

## 2. 实际箭头缺陷算符的三个源

D=L−J L* J。由双通道：
 D00=2 V_s·∇;
 D10=2 (∇d/s)·∇;
 D01=D10*;
 D11= L11−L11* = 2 Vopp·∇ + div_ρs Vopp （按双线性形式），
 Vopp=Eπ[ζ² v_σ|x]
     = b0−∇logρ_s−d b1+2d∇d/s²
     = V_s−2d b1+2d∇d/s².
这里 v_σ=b_σ−∇logρ_σ 为真实 stationary velocity。11 式从 <ζF,(L−L*)ζG>=Eρ_s[Vopp·(F∇G−G∇F)] 得出；ζ∇ζ 交叉严格消掉，不假定 Vopp 无散。

任意两个实测试 U,V 的 D pairing:
 <U,DV>=Eρ_s[V_s·(U0∇V0−V0∇U0)]
  +2Eρ_s[(∇d/s)·(U1∇V0+V1∇U0)]
  +Eρ_s[Vopp·(U1∇V1−V1∇U1)].
每项确有真实静态 parity defect；d≡0 则 ∇d=V_s=Vopp=0，D=0。不用将 bare g 视作小量。11 源不是可删的 J² nuisance；它自身含 d，但 d 在 UV 可饱和，必须在真实 reachable odd channel 定价。

对五帧矩乘积，用精确 telescoping 取前缀 J L* J，当前边 Duhamel，后缀 L。边上的左测试移到 adjoint 后为 J L J 的乘积；J 穿透所有 M，端点仍 e0。因此**左右两个 chain 都是实际正向 L 的传播，只在左奇分量乘负号**。无需传播 reverse score，也不会使 odd reachability 误带 p-sized reverse forcing。全部四条边按原 .004 时间积分。

## 3. 奇可达性与奇通道内的真实能量

从两通道投影、stationary Dirichlet：
 E1(u)=−<u,L11 u>
      =Eρ_s |∇u+(d/s²)u∇d|² + Eρ_s[u²|∇d|²/s²].
这是 exact positive energy（第二项是 hidden sign score 的 barrier，d→±1 不作均匀远离假设）。定义 covariant ∇1=∇+(d/s²)∇d；在 11 skew pairing 中 F∇G−G∇F=F∇1G−G∇1F。因此奇分量上使用该真实能量，而不是误用 passive Gaussian kinetic rates。

一个实际 forward chain 在每段满足 ∂u1=L11 u1+F, F=s b1·∇u0。M_i box likelihood 0≤M≤1；对 two-channel norms 均 contraction，两个 endpoint odd component=0。于每连续段
 (1/2)∂||u1||²+E1(u1)=<u1,F>.
通过正则化范数、跨乘子跳跃累加，
 sup_t ||u1(t)||≤A:=∫_chain ||s b1·∇u0|| dt,
 ∫_chain E1(u1) dt≤A²/2.
因而 ∫||u1∇d/s||² dt 和 ∫||∇1u1||² dt 均≤A²/2。此为新的 actual source reachability bound。它避免全场 parity Fisher 乘隐藏态奇响应，且 ∇d/s 的奇测试能量不因 d 饱和自动发散。对概率事件用途，不能把此式当作已经包含 p 的证书：其 fallback 仅有 J-sized A。保留 true ∇d/s 对**偶**传播测试的方向性可得更细的 offdiag Jp 乘积。
所有推导可先做 compact supported tests，利用 smooth positive finite-R steady、真 stationary Fisher/moment 和实际 Markov semigroup form 域截断；若特定 detector chain 的源不在 L²，费用记 +∞，不假定正则化常数 R-uniform。

## 4. 具体可检验的独立充分条件与仍欠的物理付款

对于任一 whitened detector box C=∏ C_i，实际 M_i=P(Y_i∈C_i|X_i)，上一节的两个 actual forward chains U,V。在某边取时间积分。直接由式2与式3：
 offdiag fee ≤2 A_U (∫|| (∇d/s)·∇V0 || dt)+2 A_V (∫|| (∇d/s)·∇U0 || dt).
00 fee 可用真正 Hodge P_sol^(ρ_s)(d b1) 对 U0∇V0−V0∇U0 的 signed overlap；11 fee 用 Vopp 的实际方向性与 ∇1，而非 unconditioned ρ_s current amplitude。若给定独立物理 J_R (B odd flow normalization) 和 p_R (B 静态 energy-spin mixing normalization)，则以下三种付款足够统一控制每格有向差：
  (i) A_U,A_V 的 physical low-direction source s b1·∇u0 为 J_R scale；
  (ii) ∫|| (∇d/s)·∇u0 || 为 p_R scale，且 00 Hodge sandwich 为 J_R p_R；
  (iii) 11 actual Vopp sandwich 对 normalized reachable odd=covariant gradients 不超过 p_R/J_R（更强的 O(p_R J_R) 也充分）。两个 odd factors 已由 (i) 提供 J_R²；不可把 uniform bounded Vopp 自动当足够，若 J 衰减慢于 p，尤其会留下 J² 竞争。
以上乘积/积分还必须针对每格分母支付 √m_C，至多 ξ^{o(1)} 乘子。可直接以左右链的乘积费界在每格以 √m_C 归一化；不是声称 A_U 单独≤J√m_C，对条件 rare event 不能从 contraction 推出。若真这些盒费用满足 J_R p_R √m_C ξ^{o(1)}，协作者最强事件定理给 H_A≤J_R²p_R² ξ^{o(1)}。相反 H_A 下界依旧需要 Λ_h 方向不抵消、静态 probe 与 B 动态 probe 的矩和饱和度；此双通道机制解决的是上端的真实算符接口，不是全 Gate。
在固定白化 typical core 且相对 noise 二矩一致有界、格边 polylog^-1 时，Gaussian Jensen 给 m_C≥c a^30，故分母仅次幂，此时只需 uniform absolute source estimates on core. 但一般 increasing core 或极稀格并无这个结论，不能用固定核截断取代全电影尾部。协作者 binning theorem 控制格数量与总尾，但不自动提供上述带格概率的源费。

具体 physics 障碍：真实 local Fourier b1_p=g Σ_{q+l=p}(q·l)X_qX_l，camera derivative 可开始只落在固定可见 charge，但 real propagation 的 ∇u0 到达 hidden directions；虽然 charge/Parity selection 可以限制整数 charge 的合成，却不能删去 q≈−l、总 charge=p 的高高→低组合。现有实际高壳 signed L4/3 residual 控制要求真实传播 dual 空间额外 rate^-3/8；它未提供此 reachable odd chain 的完整强加权 norm。PDE 的 ∇d/s 源来自真正 stationary label conditional score（不是 B 单个三角矩），其投向传播后的偶函数的 scale 也未由静态校准/有限盒 dominance 自动证明。原 R3 D3、D5、73.81% signed overlap 不填补此三项 uniform source 费用。须独立证明真实 projected charge kernel regularity/matching 或直接取得上述 signed source bounds，且实际时间归一化另证。

结论：新得到纯实体 odd forcing（无需逆得分）、精确局部 parity-gradient arrow defect、以及真实 odd barrier 和四段可达能量上界。该算符级结构能将 strongest-event proof 缩到三个独立物理通道，并明确 11 竞争及 rare-box 费用；目前没有它们的全尺度定量证书，K_*²/(1+B*)=ξ^{o(1)} 未证明，Gate D 不通过。零物理采样。
