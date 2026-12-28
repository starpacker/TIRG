# 同预算 B 匹配的奇偶群审计、条件 odd arrow 与 Gaussian source 能量混合不可辨识定理

**范围**：原 A/B 五帧原 detector；独立校准连续路径的 exact population identities，以及冻结工程 Gaussian 的 source-only 数学计算。没有新增实际样本/确认，没有改变 camera 或帧距。真实三维固定点与真实 fixed-drive 指数仍未付款。

## 1. 群投影审计与更强的 B log-odds 分解

Root `PARITY_RESOLVED_OBSERVER_ARROW_EXACT_ZH.md` 正确：R=spin sign×πx translation，Θ=reverse；两 involutions commute。A 三 kx odd，R acts identity；B 第三 kx even、前二 odd，R_B 只翻第三 complex mode。各帧独立 Gaussian detector 始终 equivariant。四群正概率平均 M，relative signed u (R−,Θ+), v(R−,Θ−),w(R+,Θ−)，四 density 1±u±v±w，组合 signs 正确。Character projectors commute with pushforward, and log character tanh identity exact. A 隐 u,v，B 的 v,w 在 M 正交。Root (I_B≥E_M(v²+w²)) 成立。

更强：三 sector KL 中 (K_V,K_W≤I_B) 分别由 joint convexity（mixture 与 reversal commute、R conjugacy preserves KL），从而 (I_B≥2E v²) 以及 (I_B≥2E w²)。

另取 B 的 R_B orbit quotient，忽略翻第三模的 sign label 但不丢其它读数。除 Gaussian 零测度固定点，可选任一 measurable representative y。Given orbit，M 的 sign label uniform。P 与 ΘP 的 orbit densities 相对 M_orbit 分别 1+w 和1−w；label Bernoulli mean 的 signed parameters
  a_+=(u+v)/(1+w), a_-=(u−v)/(1−w).
严格 chain rule
[
 I_B=K_W+E_{M_{orbit}}[(1+w) D_{Bern}((1+a_+)/2||(1+a_-)/2)].
]
差 (a_+−a_-=2(v−u w)/(1−w²))，因此 Pinsker 加 Θ symmetry 后
[
 I_B≥K_W+2E_M[(v−u w)^2/(1−w²)^2].
]
结果不依赖选 representative，signed quantity 看出 B true conditional parity arrow **v−u w**，并非总把 v 当“pure J”而忽视 u, w。若 uniform u=O(p), w=O(Jp)，则修正 uw=O(Jp²) 在适当乘积 norm 下次阶。群投影后的 log character γ 还分离直接 even-arrow 与 αβ product；实际 γ 不可预先删掉（true stationary V_s≠0）。

Root actual B static tail Hess 审计：graph second correction d_h·x*''=−z0·D²G_h[Ja,Jb]，故 source 的 Jaᵀ C Jb 加此项正确。纯 high-c 的 effective χ3 mixed a,b Hessian R3,4,5,6 =27√2/10、−2151√2/70、−981√2/20、6093√2/68，均非零（unit g,u）。R flips c, fixes a,b，故真实 marginal χ3 parity asymmetry 非零；单帧 detector Gaussian convolution injective，K_U at any frame gap >0 finite R。真实 logtail Lipschitz+conditional moment 给 projected current c_B(te)/t²→V2(e)，且 V2(Re)=−R V2(e)，因此 parity-odd signed current measure J_-(te)/[t²(ρ(te)+ρ(tRe))]→V2/2；无需假定两个指数不等的 marginal densities 之比有界。既有 projected nonzero curl 给 V2 nonzero，故 bounded noise-convolved odd-current witness 存在并使 K_V(h)/h² liminf>0 finite R。full upper O(h²) 需真实 log-likelihood/score 控制，不能由 positivity 单独推出。没有 .004 或 uniform R positivity claim。

## 2. Source-only 可分辨测试与不可分辨的能量 admixture

冻结工程 B modes k1=(1,0,0),k2=(1,1,0),k3=(−2,−1,0)，三者和为0。三 rates λ_i=9|k_i|²+m，m actual binary Gaussian proposal 2.9078145815721927；h=.004，R=3,4,5 三者都存在，且保留实际 per-shell frozen gains/noise。Z=(X_{k1},X_{k2},X_{k3}) complex stationary OU 独立 modes（conjugates understood），s_i=1/λ_i，C_i(t,t')=s_i exp(−λ_i|t−t'|)。只计算数学 source derivatives：
- p: readout X+pE，E=+½Pφ²（若用负号 E 则 p sign 翻），动力学不变；
- q: reversible potential perturbation q∫φ³/6（数学稳定化 O(q²) 可选，不改一阶）；
- M: reversible mobility perturbation I+M PφP，drift 与 noise FDT 配套（可用 I+M C+M² C² globally positive family，只有一阶参与）；
- J: physical active quadratic force 的 Gaussian solenoidal Hodge projection，保持原 stationary Gaussian，并非原实际 interacting fixed drive。

原三复模的 neutral cross moment derivative 在任意时间分配 t=(t1,t2,t3)：
[
 T_p=\sum_i C_j(t_i,t_j)C_k(t_i,t_k),\qquad
 T_q=-\sum_i\int_{-∞}^{t_i}e^{-λ_i(t_i-r)} C_j(r,t_j)C_k(r,t_k)dr.
]
j,k 为另两个 indices。T_q 从稳定 stationary force response 的 retarded integral；equal-time 得 −s1s2s3。Mobility derivative 用 stationary OU Duhamel on ordered times t_i≤t_j≤t_k，u=t_j−t_i, v=t_k−t_j,
[
 F(a,b;t)=\frac{e^{-bt}-e^{-at}}{a-b},quad
 T_M=-(s_j+s_k)e^{-λ_k v}F(λ_i,λ_j+λ_k;u)
       -(s_i+s_j)e^{-λ_i u}F(λ_i+λ_j,λ_k;v).
]
这是 Dirichlet form matrix element (\langle X_i,L_M X_jX_k\rangle=−(s_j+s_k))；equal-time zero，因为 reversible mobility 不改变 stationary Gibbs。物理 Gaussian J 的矩阵元素
 f_i=2[-9 k_j·k_k]s_js_k,quad C3=Σf_i/Σλ,quad J_i=f_i−λ_i C3,
 ΣJ_i=0.
于是
[
 T_J=-J_i e^{-λ_k v}F(λ_i,λ_j+λ_k;u)+J_k e^{-λ_i u}F(λ_i+λ_j,λ_k;v).
]
其 time reversal odd；其它三项 even。以上均直接来自 Gaussian generator 或 stationary one-jet，不假设实际 interacting operator transfer。

**精确 no-go**：对每个 t（不只 equal-time），
[
 T_p+(λ_1+λ_2+λ_3)T_q−2T_M=0.
]
独立解析原因是坐标 Ward：Y=X+pE(X), derivative DF=PφP。transformed Gibbs potential U0(Y)−p∇U0·E+p div E；transformed mobility I+2p PφP。非零 B modes 只有 neutral triad 及共轭，在该 triad ∇U0·E 的 coefficient 是 λsum 乘 ∫φ³/6 的 coefficient，div E 只涉及均匀零模不进可见三阶。故 genuine readout-only p 可由 q=−λsum p 与 M=2p 的 reversible dynamic perturbation 在相同 B 观测一阶复现。这个不可辨识方向不等于实际 p=0；它说明没有 independent physical information 时从 B u 无法解释其成因。

事实上覆盖**完整 Gaussian B movie 一阶 law**而非只三阶矩：p readout quadratic 和 q/M generator first derivatives of characteristic function 给 degree≤3 polynomial × Gaussian factor（OU Duhamel 对指数函数至多二阶 derivative，drift quadratic、diffusion linear；Wick contraction）。translation invariance eliminating nonzero charge 排除 degree1；唯一三模式 neutral triples 是 k1+k2+k3=0 与 conjugate，无其它第三阶重复 mode closure。反射保证对应复矩实数，全时序各 triple responses 决定全部三阶 coefficients。因此上式是全 B u first-jet rank deficiency。不能靠换更多 B bounded characteristics 或同五帧 time placements 打破。若额外开放别的 geometry，不同 λsum 可以打破仅 local q/M 的有限字典，但仍不能消除真正 coordinate null（weighted-gradient cubic potential 一并允许时，整个变换为无效重参数化）。不建议改变原 camera 为此“验证”。

## 3. 125 个同预算 bounded test 的 directed interval fixture

定义 F_t=∏ sin(1.5 Re Y_i(t_i))，|F_t|≤1。随 R third flip 为 odd。U test=(F_t+F_{Θt})/2，V test=(F_t−F_{Θt})/2；用同一电影算，无额外探测预算。在 Gaussian baseline，三 distinct real mode values independent，complex triple neutral projection 因两共轭项有 factor1/4，source response:
 `T * f³ exp[−f² Σ Var(Re Y_i)/2]/(4 prod gains)`.
这里 gains/noise 来自冻结工程 values，variance=(s_i+noise_i)/(2gain_i²)。频率从固定源网格取得最大上述 common factor；1.5 优。对125 time triples 全 interval 算术 70 decimal digits：
- Ward fee enclosure 1.70e−72；time parity fee6.37e−73；
- λα sum=80.72344374471658；
- 两个 U rows 足以识别 quotient (q_eff=q−λsum p,M_eff=M+2p)；rank2，p 仍不单独可辨。
- 选源 2×2 maximum absolute determinant rows t=(0,0,0),(0,0,4)，响应(q,M)：
  [−.0014039682240103415,0],
  [−.0012178753755412413,−.01855910514860483].
  det≥2.6056393894707906e−5，σmin≥.001396980632410427，condition≤13.351607.
- V odd source row t=(0,0,4) 为 −.01391681851290697 per unit physical Gaussian solenoidal current. 绝对 magnitude 选择仅 Gaussian source mathematics，真 interacting transfer 未证，非测量数据或门槛。
- all125 retained; stable source null analytic，interval fee 只是计算检查，并非以近零数值假装严格 rank deficiency。

这三个 bounded tests 表明同 B 电影能够识别两个 time-even parity quotient coordinates 与一个 odd irreversible source，无法辨识 p 的独立根因。用实际 physical readout 不变的 transfer 检验，不要把 energy p 模型人为指定成为 u_B。

## 4. 从 quotient calibration 到真实 uniform critical matching 的充分条件

真实 normalized B path sectors 仍为 u,v,w，A only w_A。令 s_B=(v+w)/(1+u)。由 t coth t≤1+t，
[
 I_B≤2E_M[(v+w)^2(1+|atanh s_B|)/(1+u)],\quad I_B≥K_V≥2E_M v².
]
因此假设真 R→∞ B odd witness Ω(J_R)，L4(v,w)=O(J_R)，L2((1+|atanh s_B|)/(1+u))=O(1)，即可无DQM得 I_B=Θ(J_R²)。A 使用 (2E w_A²≤I_A≤2E w_A²(1+|atanh w_A|))，或者先前 actual signed posterior version；需 lower witness Ω(J_R p_R) 与 weighted signed upper O(J_R² p_R²)。若 p_R 真物理 Wilson coefficient∼R^−(ΔE−Δσ) ，则目标 θ 差成立。若 dynamic macro time 不匹配、或 u tail denominator 无 uniform control、或其它 parity even TR odd fields 支配，这个结论不成立。

具体可证伪匹配方案：
1. Frozen B U two tests 对实际 fixed-point candidate asymmetry directions 计算真实 transfer matrix（不能直接沿用本 Gaussian 数），并对全部 nuisance 留出残差预算。只凭两 test 识别 q_eff,M_eff；若另一个独立物理 R-matched calibration 确认 q 或 M 到 o(p)，则分别可由 p=(q−q_eff)/Λ 或 p=(M_eff−M)/2 求 p。Λ 必须在真正固定点 normalized rates 有定义且 uniform，不能拿此页 engineering Λ 当真实 interacting coefficient。更一般需要 actual operator quotient，direct E/σ projection 与 field calibration Schur complement。
2. B V 测 actual odd irreversible amplitude。与 conditional v−u w 校验；若 u=O(p),w=O(Jp)，其 contamination uw 是高阶。反过来仅 V 非零不能证明 A 的 jp。
3. 在 A 的 exact physical mixed homotopy 上，把已校准 stationary asymmetry vector 与 actual solenoidal current source 放入 mixed derivative rectangle；对所有競争 TR-even/R-odd fields, TR-odd/R-even fields 与 direct γ 项给 signed response transfer bound。已存 frozen A source-only four-test null 的三 nuisance 条件仍待真实 interacting transfer，且额外方向不能漏。
4. 证明真实 uniform normalized signed detector norm 及 rare-tail weight，上述 KL 两侧方可付款。不能把 static-only U positivity、Gaussian B V strong source 或 finite-R actual projected V positivity 替代 uniform theorem。

**结论**：精确 group identity audit、B conditional odd-arrow chain rule、source-only quotient matrix 与根本性 coordinate-Ward rank deficiency均成立。新测试不是实际物理样本，真实3D p Wilson coefficient、非冗余 mixed Jp dominance 和 actual fixed-lag/full KL scaling 仍未付款，Gate D NOT PASS。
