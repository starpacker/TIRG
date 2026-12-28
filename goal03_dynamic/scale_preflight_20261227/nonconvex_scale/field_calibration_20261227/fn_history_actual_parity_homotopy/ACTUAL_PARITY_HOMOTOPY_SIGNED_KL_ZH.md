# 实际固定物理驱动的 parity-current homotopy：signed posterior KL 与真正混合方向

**范围**：独立校准的实际 finite R continuous steady diffusion，全五帧原 A camera；没有新增物理采集或改读出，不与原 MH 混同。审计 root `ACTUAL_NONPERTURBATIVE_PARITY_ARROW_KL_BOUND_ZH.md`。给出更强的精确条件定理和 actual source 匹配路线，不声称 uniform three-dimensional RG 或 Gate D PASS。

## 1. 原 nonperturbative likelihood 审计


ρ_±=ρ_s(1±d), b_±=∇logρ_±+v_±，div(ρ_± v_±)=0，ρ_s even，R swaps ±。Q 为 stationary reversible diffusion drift ∇logρ_s，D=1。两路径 law 在 fixed finite horizon 等价：局部化到紧集，平滑同非退化噪声，positive initial density；两者 nonexplosive，compact exits union 覆盖 almost surely，因此不能用未验证 global Novikov，但确实互绝对连续。stationary Q 由 positive smooth ρ_s 与 integrable true Fisher 的 FP 构造。

设 δ=b−b_s，Itô Girsanov：
  log L=log h(X0)+(1/2)∫δ·dX−(1/2)∫δ·b_s dt−(1/4)∫|δ|²dt.
转 Stratonovich 扣 (1/2)∫divδ dt。代 δ=∇log h+v，gradient path integral 给 endpoint 差，div v=−v·∇logρ，mixed 漂移严格抵消。最终
  L=U exp A,
  A=(1/2)∫v∘dX,
  U=√(h(X0)h(XT)) exp[−(1/4)∫(|v|²+2 L_s log h+|∇log h|²)dt].
A reversal odd，U reversal even（同路径 symmetric stochastic line integral；可局部化定义）。K=4 L_s√h/√h。直接代 h±=1±d 验证 root 的
 K+−K-=4L_s d/(1−d²)+4d|∇d|²/(1−d²)²；
 D_U endpoint factor (1/2)atanh d each，integral −1/8，均正确。stationary flux representation 中 A_e,A_o 及 |v+|²−|v−|² 的交叉项 signs/factors 正确。

原 A detector 对 R invariant，故 P_mix=(P_++P_-)/2 真实 observed movie 与物理 P_+ 相同，reversal 亦同。同一 detector 每帧 noise law 在 reversal 下等变，不需要 latent 后验 independent。M=(P_mix+T P_mix)/2，exact
 Z=atanh s_X=A_e+atanh(tanh D_U tanh A_o),
 |Z|≤|A_e|+|D_U A_o|.
atanh product bound 对实数正确。若某积分无界，upper ∞ 而非证明通过。

## 2. 更强 signed conditional projection bound：只线性 tail price

原 noisy observation Y，M_Y=pushforward M，
 m_Y=E_M[tanh Z|Y], c_Y=E_M[|Z||Y].
反向对称性给 (I_A=2 E_{M_Y}[m_Y atanh(m_Y)])。Jensen concavity of tanh in positive domain 和 |`E tanh Z`|≤E tanh|Z| 给 |atanh m_Y|≤c_Y。

对实 t≥0，(1≤t coth t≤1+t)（e^(2t)−1≥2t）。故严格
[
 2 E_{M_Y}m_Y² ≤ I_A ≤ 2 E_{M_Y}[m_Y²(1+c_Y)].
]
该上界比把 Z 取绝对再平方根本不同：保留 signed conditional cancellation，全场 Z 无需小，rare tail 只通过 conditional log-odds 的一次权重。若 (||m_Y||_4=O(j_b p_b)) 且 (||c_Y||_2=O(1))，则 I_A=O(j_b²p_b²)。更一般直接证明 weighted signed norm 即可；如果 global action grows with scale，L2 c_Y 可能不 uniform，不能假设成立。下界仍可用 frozen bounded witness 或 m_Y norm。相比此前 Gaussian detector K_δ bound，本界无需潜状态指数尾但仍须 conditional log-odds price；二者是不同合理路线。

另有显式共同 even reference：令
 W=√(U_+U_−)cosh A_e cosh A_o cosh D_U,
 r=tanh A_e, t=tanh D_U tanh A_o.
则 M=dQ W(1+rt)，half signed difference=dQ W(r+t)。因此若 QW 总质量有限，以归一化 QW 为参考：
 m_Y = E_{QW}[r+t|Y]/E_{QW}[1+rt|Y].
这是 exact signed physical sources with common measure；W 若不 integrable，可直接使用局部有界积分，不能把它称概率。U/A signs 以及 time-reversal even W 均正确。两项可能真实抵消，不能用 separate abs upper 代替主项。若需要，可在 scalar s 的 exact denominator 中直接价格 (E_{QW}[1+rt|Y])，不依赖 global smallness。

## 3. 真实际路径的双参数 homotopy，非任意 readout-only 控制

从原 physical ± path 中提取实际 ρ_s,d,V_s,V_a，
  ρ_± v_±=ρ_s(V_s±V_a),   div(ρ_s V_s)=div(ρ_s V_a)=0.
构造数学 family，j,p∈[−1,1]，仅 plus branch：
[
 ρ_p=ρ_s(1+p d),qquad
 v_{j,p}=j(pV_s+V_a)/(1+p d),qquad
 b_{j,p}=∇\logρ_p+v_{j,p}.
]
ρ_p positive smooth（实际两分支均正），exact stationary FP，(1,1) 即真实物理。注意 j,p 是从真实 flux/density decomposition 提取的 interpolation multipliers，不是已经匹配的 RG amplitudes。

该 family 的存在性不是任意外插：设 a=(1+p)/2,b=(1−p)/2，则 ρ_p=aρ_++bρ_-，ρ_p b_{j,p}=aρ_+(∇logρ_++jv_+)+bρ_-(∇logρ_-−jv_-)。实际 stationary finite Fisher/current L² 使 RHS 积分有限，并对 convex posterior Jensen 给统一 stationary L² drift；按 parent 同 FP stationary construction（smooth local uniqueness 与 integrable drift）可得 nonexplosive stationary family。反向 drift 对应 j→−j（真实 density 保持）；在 R 下 (j,p)→(−j,−p)，因为 R fixes Vs、flips Va 与 d。原 A camera R-even，故任意真实 horizon / fixed gap:
[
 P_A(j,p)=P_A(-j,-p),quad T P_A(j,p)=P_A(-j,p)=P_A(j,-p).
]
**完整 signed difference Δ_A=P_A(j,p)−T P_A(j,p) 在 j,p 各自严格 odd。** 所以 p=0 或 j=0 整电影严格零；如在轴附近 analytic，只允许 j^(odd) p^(odd)，没有 pure J²。这比仅在 Gaussian source 或 stationary pure-solenoidal control 证明 selection 更强，因为本 family 上 (1,1) 是实际物理路径。但它没有证明在 RG 路径真实 parity-asymmetry 方向恰好 ∝b^{−(ΔE−Δσ)}，亦不排除不同 physical p-vector directions 中更慢者。

Endpoint p↑1 continuity（对于有限 R, fixed j）：写 posterior β=bρ_-/ρ_p，b_{j,p}−b_{j,1}=β(B_-−B_+)，B_± 上述 drift 两分量。初态 D(ρ_+||ρ_p)≤−log a。因为 ρ_+β²=(b/a)ρ_-β(1−β)≤(b/4a)ρ_-，
 `E_{ρ+}|β B_-|²≤(b/4a) E_{ρ-}|B_-|²→0`，
 own `E_{ρ+}|β B_+|²→0` by dominated convergence（β→0 pointwise）。局部化 Girsanov entropy inequality（under stationary P_{j,1}, finite drift difference energy）给
 D(P_{j,1}||P_{j,p})≤−log a+(T/4)E_{ρ+}|b_{j,p}−b_{j,1}|²→0。
精确 TV continuity follows。p=-1 对称。这个结论只负责 ordinary finite R probability continuity；不能自动转为 exponential kernel norm continuity。

## 4. Actual mixed score 与 actionable matching

真 drift 的 p、j 导数：
 `∂j b=(pVs+Va)/(1+pd)`,
 `∂p b=∇d/(1+pd)^2+j(Vs−dVa)/(1+pd)^2`,
 `∂jp b=(Vs−dVa)/(1+pd)^2`.
分母来自真实 asymmetric stationary normalization，不能把 d 近似小量；Vs−dVa 正是 actual A_e numerator。旧静态 energy proxy 不包含全部 Vs 与 dynamics。

对于 interior |p|<1，localized Itô score（parameter dependence of dW included）：
 `S_j=2^{-1/2} ∫ ∂j b·dW`,
 `S_p=d(X0)/(1+pd(X0))+2^{-1/2}∫∂p b·dW`,
 `H_jp= 2^{-1/2}∫∂jp b·dW−(1/2)∫∂j b·∂p b dt`.
混合 likelihood derivative (∂jp L=L(S_jS_p+H_{jp}))。这里 initial endpoint 对 p 的 derivative 不缺；j 不改 stationary density。仅局部 score 公式严格直接；去 localization 的 L1 derivative 和跨尺度 norm 需要 integrability；特别 p→1 分母不能假定 uniform。也可以用 semigroup Dyson derivative 从同一实际 stationary and drift source 得到相同 signed measure，不要求全 path score small。

若 P_A 在所需 signed norm 中混合 absolute-continuous，则 exact rectangle formula
[
 Δ_A(1,1)=\frac12 \int_{-1}^1 \int_{-1}^1 ∂_j∂_p P_A(j,p)\,dj\,dp.
]
由四角 parity 恒等式验证 factor 1/2；如果端点 derivative paid 不够，先用 interior rectangle 并取真实 TV continuity limit。这个式子不包含近轴 Taylor remainder，也不要求 (1,1) 为小物理驱动。

额外可行的 matching target：将上述 actual mixed score 的 signed detector projection 在真实归一化 fixed physical R path 中整体积分，证明同一 actual parity source 族的
 `||Δ_A(1,1)||_(Gaussian weighted detector kernel) = O(J_R p_R)`,
 或直接通过 §2 signed posterior weighted L2。所需尺度来自 Vs−dVa mixed current source、d stationary odd component 与实际 ∂p dynamics，而非 bare λ 输入。另用独立 frozen bounded A witness 付 lower。P_B 无 R fixed camera selection，需其自身 j direction witness/upper。

关键未付账：真正 p_R 与 E/σ Wilson coeff 对应，Vs/d 动态 projection 的 mixed term 不被其它 parity asymmetry fields 夺主；归一化 time/geometry 保持同 fixed point；endpoint localization/rare posterior tails uniform；actual lower witness at original .004。既有 finite R conditional currents 和 actual passive weak B 不证明该混合 score 在 fixed physical R→∞ 有非零 uniform coefficient。

**判决**：原 log-likelihood algebra valid；得 strictly stronger signed conditional upper 与从实际稳态本身定义的 exact parity-bilinear homotopy。它排除纯 current axis 的独立 J² A response，但并非建立实际 RG 的 p scaling。无新的物理状态；Gate D NOT PASS。
