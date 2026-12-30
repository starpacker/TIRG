# 夜间并行轮 27：真实低场条件熵的精确平方预算、临界标签条件浓缩二分，及 A/B charge-resolved 时间标度

**Gate D OPEN。** 原 3D 固定驱动零外场、原相机与冻结间隔保持不动；0 新物理积分。继续将真实 extensive low background 的欠账从平均场推向实际可证的条件 entropy 与 spectral channels。

## 1. 原真实低变量向 nonclamped 高隐态供给多少熵：精确平方预算

沿 ROUND26 的数学立方体 low L（|k_i/R|≤.35）和原球内 H；固定 ℓ 的 ν_ℓ 为原 active clamped 高 invariant law，原真实 ρ=μ_L μ_ℓ。定义联合参考 λ(ℓ,y)=μ_L(ℓ)ν_ℓ(y)，r_L,r_H 均为实际相对 score ∇ log(ρ/λ)，r_H=∂_y log(μ_ℓ/ν_ℓ)。ν 已有 high T2/LSI C_H/V，C_H<2.271。Σ_lag=E||r_H||²/V 是 ROUND26 的真实 EPR 正分量。

### 1A. 真实参考的 low parameter Fisher：不用 reversible 把活性项省掉

固定 ℓ，方向 e 属于 L（单位 L² Fourier e）。ν_ℓ 的参数 score s_e=∂_e logν_ℓ 具有 Eν s_e=0。原 finite-dimensional clamped elliptic density 与参数可微；可先在有限球光滑强椭圆、边界局域化后取 confining tail 极限，或用同一固定 ℓ 高指数收缩的 Poisson 逆构造弱导数。定义 v_H*=b_H−∇_y logν_ℓ/V，div(ν_ℓ v_H*)=0。微分其 stationary Fokker–Planck 方程，得到精确弱式
  div_H[ν_ℓ(v_H* s_e + ∂_e b_H − (1/V)∇_y s_e)]=0.
以 s_e 测试，真正 active reference current 项 Eν s_e v_H*·∇s_e=(1/2)Eν v_H*·∇s_e²=0，而非假设 v_H*=0。Cauchy 与参考 Poincare：
  (1/V) Eν||∇s_e||² = Eν <∂_e b_H,∇s_e>,
  Eν |s_e|² ≤ C_H V Eν||∂_e b_H||² .
可由有限能量 mean-zero 解直接证明：上述高 Poincare 控制 coercive Dirichlet form，skew current 不改变能量，对 truncated test 作极限；不要求对原低 marginal 的 Poincare。对 e low，
  ∂_e b_H=−P_H X²e/6+2a P_H DX·De
（同一 cutoff 的线性项 P_H(9K+τ)e 精确为零）。
把 e 遍历实规范 Fourier L 基，∑ e_j(x)^2=d_L，∑ |De_j(x)|²≤d_L，故
  ∑ Eν||∂_{e_j} b_H||² ≤ d_L Eν[Q/18 +8a² G],
  E_{λ}||∇_ℓ logν_ℓ||² ≤ C V d_L .
末式用 ROUND26 E_{μ_L} Eν Q≤C 与 G≤||X||²≤sqrt Q；**这是真实参考 λ 下的 Fisher，不能误作实际 ρ 下的同一上界**。逐方向也有上界，可用于发现哪些 low parameter sensitivity 需要真实 density transfer。活性 skew 的存在不破坏 Fisher 控制。

### 1B. 联合参考的精确 stationary entropy-work square

人为数学比较过程（不运行）：low drift b_L^ref=(1/V)∇_ℓ logλ，high drift 保留原 b_H（所以 high 仍活性而不假设可逆）。联合参考 λ 的 low current=0，且每个 ℓ 的 high current div_H(λ v_H*)=0，故 λ 真实地满足这个比较 Fokker–Planck。

原真实 current v=b−∇logρ/V，对 log(ρ/λ) 做 stationary IBP（在相应实际 score 配对可积的范围；high score finite-R 见 ROUND26；low parameter score 实际 ρ 的转移仍有真实债务），则定义
  A_L=b_L−(1/V)(∇_ℓ logμ_L+∇_ℓ logν_ℓ)
后，
  Σ_lag + E||r_L||²/V = E<A_L,r_L>.
等价精确平方
  **Σ_lag = (V/4) E||A_L||² − (1/V) E||r_L−(V/2) A_L||².**       (A)
这比只用 Cauchy 的 entropy transfer 上界多保留一个非负 remainder。也可在截断低相对 score 尾可支付时作为界。实际 Σ_lag 是 ROUND26 已定义真实正分量，不是数学比较过程的 EPR。

若 ROUND26 的 clamped restoring branch 发生，实际 χ→∞ 要求 Σ_lag≥cχ。则 **V E||A_L||²≥4cχ**。按任意 low Fourier 方向组分解 (A)，如果假定 entropy work 只由 d 个方向提供、其余方向的总 signed work=o(χ)，且这些方向平均实际 V E A_j²=O(1)，则必有 d=Ω(χ)。所以“只有 q 一个慢变量调节高场而其它中间波无贡献”并不能以 bounded per-direction mismatch 支撑这里的临界熵代价；须有 growing number 或 growing direction-wise residual/parameter sensitivity。对于固定立方体 d_L=Θ(V) 不构成自动排除，不冒充 d_L=o(χ)。

实际 A_L 可拆成 marginal stationary current + actual conditional low drift fluctuation −∇_ℓ logν_ℓ/V。1A 已闭合最后项的参考 Fisher，**仍需原 conditional law 下的二阶 transfer 或 signed work 控制**。这才是第一关下一项能被实际否证的上界，不再泛称需解决整个随机 Schur。

## 1/3. 不依赖 clamped 参考的真正 label–hidden concentration 二分（固定幅度 bounded label）

设 regular actual candidate 如 ROUND16，Z0=(q−m)/sqrt S，S→0、χ=VS→∞、标准化有限阶矩一致。令 Y=X−q 含全部非零 Fourier；A=∫Y²,C=∫Y³,G=∫|DY|²，H_m=aG−m A/6−C/18。实际
  b_q=H_m−τq−q³/18−(q−m) A/6 .
之前用 unbounded Z0 与 H_m 的 covariance 得 .098 S。本轮得到一个**固定有界函数**标签同样需要 O(sqrt S) feedback，避免用不均匀尾截断而损失真正信号。

取 smooth cutoff 0≤g≤1、g=1 on [-1,1]、紧支撑，f(z)=z g(z/M)，M 为足够大但固定。则 f Z0≥0 bounded Lipschitz，E fZ0→1、E f→0（M→∞；uniform normalized higher moments）。真实 stationary zero-flux
  E[f(Z0)b_q]=−E f'(Z0)/(V sqrt S)=o(sqrt S).
真实 q 展开、mean stationary balance ⇒
  Cov(f(Z0),H_m)/sqrt S
      =E[(f(Z0)−Ef) Z0 Λ] + o(1), Λ=τ+m²/6+A/6.
q cubic 二三阶 remainder 为 O(S) 由候选 moments。ROUND12/15 的 actual regular slow bounded positive label weighted Λ≥.098，在此权重 f Z0 上精确适用；E Z0 Λ uniformly bounded 由 E A²≤E||X||₄⁴+常数以及 normalized moments。于是选 M 足够大、固定，真实
  **Cov(f(Z0),H_m)≥.09 sqrt S** eventual R。
f 的幅度与 Lipschitz 常数不随 R 变。无额外物理测量。

现在任意选一组 other-low 非零坐标 Z（可取 growing low band 或 cube 内除 q 的全部坐标），Y=(Z,H)。原真实 law 的条件协方差精确分解：
  Cov(f,H_m)=Cov(E[f|Z],E[H_m|Z])+E Cov(f,H_m|Z).
至少一个有 ≥.045 sqrt S。
- mediated branch: Var(E[H_m|Z])≥c S。这是**实际 other-low background 的 q-label correlated force**，不可用仅 q+高 clamped 的小软模均匀响应排除。
- residual branch: E Var(H_m|Z)≥c S。若实际条件 hidden marginal μ(H|Z) 有 scaled Poincare 常数 P_R/V uniformly in Z，则
      E Var(H_m|Z)≤ (P_R/V) E||∇_H H_m||² ≤ C P_R/V,
  最后梯度 2a K Y−(m/3)Y−P_H Y²/6 的实际均方由 Q,z,m 真界支付。因此实际条件 high Poincare 必须 **P_R≥cχ**；或者用更一般 weighted condition upper 本身必须发散。这是实际 law，不是 clamped Gaussian/Poincare 的性质。

### 真实标签的信息上限与 selected conditional transport 的发散效率

原实际 q score E s_q²≤C V（ROUND12/16；可用全态方向 score），且对给定 Y 的 q conditional density p(q|Y)，一维
  sup p≤(1/2)∫|p'|≤(1/2) sqrt(J_Y), J_Y=E[s_q²|Y].
于是 h(q|Y)≥log 2−(1/2)log J_Y；平均 Jensen，h(q)≤.5 log(2πe S)：
  **I(q;Y)≤.5 logχ+C**, hence I(q;H|Z)≤.5 logχ+C.
无 clampedness 或 Gaussian 假设，这个静态 upper 与 ROUND22 对真实 future histories 的信息容量一致。

对 residual branch，比较两个**actual** conditional laws μ(H|q,Z) 与 μ(H|Z)。后者已对 q 自身 marginal 化，单独固定背景 Z。H_m 对 H 高分量的 transport derivative 如 ROUND26，且所需四阶矩在两侧按 q,Z 积分后均是原真实 Y 的实际矩（不需要 clamped 参考转移）。耦合 Cauchy 与 bounded f：
  |E Cov(f,H_m|Z)|² ≤ C E_{q,Z} W₂²(μ(H|q,Z),μ(H|Z)).
因此真实 residual feedback 逼迫平均 quadratic transport ≥c S，而 associated conditional KL≤.5 logχ+C。**这些实际 label-selected pairs 的 entropy-to-transport efficiency 的 scaled 比值至少 cχ/logχ**（若条件 KL=0 则 residual 为0，与本支矛盾）。只需在这些特定 conditional pairs 上有 W2²≤2 T_R/V D，便必须 T_R≥cχ/logχ；不要求全 law 的 T2。如果真实际 conditional Poincare uniformly bounded，上一段已更直接排除 residual。此结论将纯静态 extensive clamped mismatch 与**确切 q 标签所携带的实际高条件偏差**分离，避免 D(μ_ell||ν_ell) 本来 extensive 因此 lower Ω(χ) 可能不具有临界专属性的问题。下一步真正欠账仍是实际 mediated branch 或 conditional concentration。

## 2/3. 原 A/B 第三、四阶 Hermite 的精确 charge 分解及 charge-resolved physical clock

原 signed camera charges（平面内，z=0）：
a=(1,0), b=(−1,−1), c_A=(1,2), c_B=(2,1)。
实际 translation symmetry ⇒ 任意多时多项式矩只允许 signed total charge zero。逐一枚举 degree 3 / 4 的 multiset（六个 signed choices、允许重复，time assignment 随意）：

| 条件 | A | B |
|---|---|---|
| d=3 | 无 | a−b−c_B=0 及共轭 |
| d=4 | a+2b+c_A=0 及共轭；另6类 pair-balanced | 仅6类 pair-balanced |

6类 pair-balanced：a² ā²、b² b̄²、c² c̄²、a ā b b̄、a ā c c̄、b b̄ c c̄。这里的 b,c 指复实 Fourier pair（写作 a,ā 等），不是另一个物理量。A 的 irreducible 4-wave 两类均无真 proper zero-sum subset；B 的 triad 同样。可重新核查：枚举 6 个 signed mode index 的 nondecreasing 3/4-tuples，sum (kx,ky)==(0,0) 即得到上表。

### 原真实 charge sector mixing，区分零荷能量/功率与非零相位

在实际 stationary Hilbert L² 中，空间平移的 unitary representation 分成 Fourier charge 子空间 H_k；原 Markov P_t 与其 adjoint 都与平移交换。定义 δ_k(t)=||P_t|H_k||，k≠0；k=0 时限制 centered H_0（排除常数）。δ_-k=δ_k（实过程共轭），均≤1且随 t 不增。对真实固定多时 monomial，把 distinct times t_1<...<t_m 在任意 consecutive cut r 分开，两侧 total charges k,-k，gap g=t_{r+1}−t_r≥h 原 physical h=.004R²。写成两块 conditional tests A(X_{t_r})、B(X_{t_{r+1}})，分别由实际过去/未来块对边界 state 条件期望得到。Markov property, conditional Jensen, equivariance 保证其 charge 和 L² norm 上界。故：
- k≠0，两个块均值0，绝对 expectation≤δ_k(g)||A||₂||B||₂，同一 reversed term 也如此。
- k=0，减去两个块均值；在 B 三阶或 A 四阶中分块各自至多3阶，真正时间反向矩在这些较低阶均完全一致（A cubic spatially forbidden；所有二阶因 spatial translation+inversion 与 stationarity 可逆）。因此 product of block expectations 在正反中逐项抵消，差额同样 ≤2 δ_0(g) 乘积矩界。
所有同时刻的 monomial 自身无 time reversal 差。统一真实 normalized p moments 下，每个 time-odd coefficient Δα 有
  **|Δα|≤C min_{consecutive time cuts} δ_{k_cut}(gap)** .
这不是全 Markov gap 的粗界。对 A irreducible quartic，所有 cut 非零，可能荷为 ±a,±b,±c_A,±(a+b),±(b+c_A),±2b；对 B triad 所有非零且 cut 必为 ±a,±b,±c_B。对 A pair-balanced quartic，可能 cut 精确零荷，尤其每帧本身是 power |ψ_k|² 时只有零荷，故真正慢的 scalar energy/shape channel 可与非零 charge 的 order-parameter clock 不同。

### 对真照片排序及 J² 竞争的意义

在 ROUND19/25 的 small detector ε regime，以 real/imag unitary 变换到复 charge basis 保持 degree-d moment tensor 的 Frobenius norm（时间 index 不动）；Hermite L² 每一阶平方 norm 正是 1/d! 乘 ordered tensor norm²。不同 signed charge multisets 是不同 tensor component，不存在相互抵消。只含 a,b 的 terms 与 shared movie 完全一致，故在 leading KL（half of squared contrast）中减去 I_S 只去掉这些 terms。**A 仍有3类涉及 c_A 的 pair-balanced quartic** a ā c c̄、b b̄ c c̄、c² c̄²，另外是 irreducible phase quartet 及共轭。B cubic 全部触及 c_B。若真实 B3 leading 与 A4 leading 的相对余项支付（ROUND25 的 b_d≫δ ε，真实统一矩/多项式非零条件），可对原 I_C−I_S 分别用这些非负 leading sums。绝不能因共享 a,b 已扣掉，就说所有 A 的 J² power-channel 已排除：extra c_A 的3类 pair-balanced 仍可能竞争，更不能把 A4 全标为 Jp。需要原实际系数及物理耦合阶的分别验证。

如果真正某 leading coefficient 为多项式非零，序列任一 cut 的实际 δ_k(g) 必≥相应 polynomial floor。若某 charge sector 实际 δ_k(t)≤C exp(−t/T_k(R))，dominant coefficient 所涉及的**每个 cut sector**均需 T_k(R)≳R²/log R。特别若 B 的三个 measured nonzero charge 都比 R²/log R 快，B3 在原固定 .004R² lag 超多项式消失，任何 B 幂律 arrow 必来自更高阶，拟议 B cubic standard/Jp 比较失败。A 的 zero-charge power route 可有独立时钟，不能以 B 的一条 autocorrelation 归一化。此为跨尺度 θ 独立 clock 的强必要条件而非实际成立证明。

**三关仍 OPEN。** 本轮仅原模型的 subgroup/entropy 推导，不增加 physical integration；真实 critical family、实际低场 signed work、frozen moment tensors 与 J²/Jp 具体比值仍未闭合。