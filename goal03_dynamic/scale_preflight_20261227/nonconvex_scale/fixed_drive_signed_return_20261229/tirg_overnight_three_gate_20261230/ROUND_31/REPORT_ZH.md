# 夜间并行轮 31：真实方向 score 的全阶与稀有窗界；原 B mixed-curl 的可见 Markov／隐藏 memory 精确分摊

**Gate D OPEN。** 原 3D zero-field fixed drive、原 cameras / 冻结 lag 不变；0 新物理积分。本轮用 ROUND29 true aggregate tails 支付原实际 directional score 的一致高阶与稀有窗预算，并将原全部 R 的正 B 三帧 mixed coefficient 准确分成瞬时投影 Markov current 与真正条件 hidden response。这一分解直接针对“非零短时 B 仅是 Markov active phase”可能错误的解释。

## 1. 原真实任意规范 Fourier direction 的 score：无 Girsanov Novikov 假设的 terminal identity

原 stationary X, generator L=b·∇+(1/V)Δ，s_e=∂_e logρ。e 为任意 real normalized retained Fourier basis direction，sup|e|+sup|De|≤C。取固定 physical T=1, θ(0)=0、θ(1)=1 smooth bounded ramp。对 bounded smooth terminal test g，令 f_t=P_{1−t}g。直接 generator commutator
  (∂_t+L) ∂_e f_t = − (Db(X_t)e)·∇ f_t.
积分 θ∂e f_t，stationary 或一般 initial 同样可；故
  E ∂_e g(X_1)
     = E∫_0^1 (θ' e−θ Db(X_t)e)·∇ f_t(X_t) dt.
通过真实 backward martingale f_t(X_t) 的 Itô 协方差，这等于 E[g(X_1) Z_e]，其中
  Z_e = sqrt(V/2)∫_0^1 [θ'e−θ Db(X_t)e]·dW_t.
所以实际 terminal score **−s_e(X_1)=E[Z_e|X_1]**。这在 finite R 用 localization 后去截断（ROUND28 actual moment bounds）即证；不需声称 finite polynomial drift-shift exponential Novikov。原 Db e 的线性项、cubic X² e、active DX·De 全保留，
  ||θ'e−θ Db e||² ≤ C (1+Q), Q=∫X⁴.
ROUND28 all fixed Q moments 与 BDG ⇒
  sup_{R,e} E |s_e/sqrt V|^p ≤ C_p,
任意固定 p。与此前只 Fisher (p=2) 相比，真实 weighted label / soft modes 高阶 tails 可支付。

### 真实 Gaussian core / exponential far tail 与任意事件 Fisher budget

ROUND29 Q 在固定阈值以上 P(Q>K+t)≤C exp(−c V t)。对 normalized martingale M=Z_e/sqrt V，quadratic variation≤C(1+∫_0^1 Q_tdt)。Jensen over time、stationary Q tail 给对 0≤u≤c' V：
  E exp(u <M>) ≤ C exp(C' u).
指数 martingale stopped supermartingale 和 Cauchy：
  E exp(λ M) ≤ [E exp(2λ² <M>)]^.5 ≤ C exp(Cλ²),
|λ|≤c sqrt V。conditional Jensen 将其原样转移到 s_e/sqrt V。真实边际 score s_e^U=E[s_e|U]，hidden conditional score h_e=s_e−s_e^U 由 Jensen/Hölder 同 shape tail。统一
  P(|s_e|/sqrt V>t), P(|h_e|/sqrt V>t)
        ≤ C exp[−c min(t²,t sqrt V)] .
它只承诺 Gaussian core 到 t~sqrt V；不声称全程 sub-Gaussian 或 soft standardized field exp-quadratic。对任何真实 stationary state event E（或 0≤w≤1 的 bounded weight），p=E1_E or Ew，以 quantile integration：
  **E[1_E s_e²]/V,  E[1_E h_e²]/V
       ≤ C p [log(C/p)+log²(C/p)/V].**                  (1)
weight 形式同理，对 tail 用 p 与全 tail bound 的 min。此是原实际 full score（不是改变为 rare conditional path score），与 ROUND10 的 path-dependent tilted density Fisher 不混用。

另 max over d real Fourier basis scores 的 expected normalized square ≤C(log(2d)+log²(2d)/V)，union bound；即使 selecting direction after state（只限基底中选一个，不自动扩展到 arbitrary unit linear combo），新 score cost 仅 log d。

### 原临界反馈不能靠 vanishing-probability 标签窗口而隐藏 bounded force risk

沿 ROUND12/16 regular slow candidate，q marginal g(q)=E[b_q|q]，r=b_q−g，h_q=s_q−s_q^m；true covariance transfer 对 fixed bounded nonnegative Lipschitz normalized label f_R(q)=f((q−m)/sqrt S)，f∈[0,1]，实际 E_f r h_q≥.098−o(1)。令 p_R=E f_R、D_f_unweighted=V E f_R r²。
  (E f_R r h_q)² ≤ D_f_unweighted · E f_R h_q²/V .
结合 (1)，对于 p_R 有正极限/liminf 的任何此固定 label，得到
  **D_f_unweighted ≥ c p_R/[log(C/p_R)+log²(C/p_R)/V]**
eventually，c>0 independent R（可随原 uniform bound 常数）。因此在 genuine critical candidate 中 driver-restoring feedback risk 需要分布在每个固定正质量 label 窗；不能只凭未条件总体 lower 就说所有 q 都一样，也不必相信罕见域不影响。对任意实际 rare sequence E_R，若全 D=V E r² 有限 O(1)，
  |E 1_E r h_q| ≤ sqrt[D × C p(log(C/p)+log²(C/p)/V)]→0.
即使 label window 由实际隐藏场选择、只要 p→0，同样不能单独支撑全 covariance≥.098。若声称由 rare E supply O(1)，必须 D p[log(C/p)+log²(C/p)/V]≥c，D 必增大。此与 ROUND15 quantitative .0356 与 ROUND27 bounded label positive covariance 相容；仍不证明 actual D upper O(1)，不能从 finite nominal receipt 直接得总体反证。真实 other-low mediated control、criticality 仍 OPEN。

## 1/3. clamped 参数 score 的参考 Gaussian core 与 actual truncated-transfer（真实尾债缩小）

ROUND26-30 数学 low cube 分解与高 clamped ν_ell。固定 ell 和一个 low normalized Fourier direction e。真实 high parameter pullback tangent
  v_e(t)=∫_−∞^t U_H(t,s) ∂_e b_H(X_s) ds
exists in L² and all fixed probability moments conditional ell：same-clamped contraction、||∂e b_H||²≤C(1+Q_t)，ROUND28 conditional Q moments。有限时间 tangent 再用 metric pullback forgetting gives parameter derivative of stationary expectation (finite R smooth; initial param difference at −T O(δ) L² times exp−κT, 切断后取 T→∞)。用 θ 在最后单位时间渐进 shift：ramp tangent θ v_e 的演化减 Db_H θ v_e 恰为
  u_e^par=θ' v_e+θ ∂_e b_H.
因此同上 martingale covariance identity（可由 d(θ v_e·∇P g) 直接求得，避免 stationary law density 差分 Novikov）给 parameter score s_e^*=∂_e logν_ell:
  s_e^*(y_1)=Eν[ sqrt(V/2)∫_0^1 u_e^par·dW_H | y_1].
这里 sign 与 terminal shift score 相反（parameter derivative Eν g=Eν g s_e^*）。由于
  ||v_e(t)||²≤C ∫_−∞^t e^(−κ(t−s))(1+Q_s) ds,
quadratic variation 由 deterministic integrable weighted sum of Q history 控制。按 normalized time weights Jensen，ROUND29 actual clamped tail threshold C(1+Qell) 得
  Eν exp(λ s_e^*/sqrt V) ≤ C(1+Qell) exp(C λ²(1+Qell)),
|λ|≤c sqrt V。再按真实 μ_L、Qell≤C Q_actual 的 volume-speed tail 积分（λ bound 常数取得足够小），联合 λ_ref=μ_Lν_ell 中
  P_{λ_ref}(|s_e^*|/sqrt V>t)≤C exp[−c min(t²,t sqrt V)]
uniform e,R。这增强 ROUND27 reference Fisher，仍把 true reference λ 与 actual ρ 严格分开。

由于 D(ρ||λ_ref)=barD≤C V (ROUND26 actual EPR), entropy variational inequality 可支付：
  Eρ |s_e^*|/sqrt V ≤ C sqrt(1+barD)
（对线性 test 优化 mgf parameter 至 c sqrt V）。
任意固定 K>0，reference tail 给 exp(c_K min((s_e^*/sqrtV)²,K V)) 的 expectation uniformly bounded，因为在 t≤sqrt(K V) 的 linear tail 仍支配 c_K t²。故有真正 partial transfer
  **Eρ min((s_e^*)²/V, K V) ≤ C_K(1+barD)**.             (2)
这说明若 minimal barD=Oχ=oV，则 actual threshold |s_e^*|>sqrt K V 的 mass≤C_K χ/V=O(S)。在低参数 current work 里 typical-region |E v_e s_e^* 1_{typ}|≤C sqrt[Σ_e(1+barD)]；若 Σ_e=oχ、barD=Oχ，这项 oχ。**未证明 rare |s_e^*|>sqrt K V 在 actual ρ 下的 second moment**（reference rare tail 不自动转移），所以不能把 (2) 写成 full actual reference Fisher。它正定位 ROUND27 score-work debt：actual 非典型 score values 若提供 critical Ωχ work，就必须有相应 rare-tail current or other-low multiplicity。不因缺口就丢掉 ROUND29/30 已避开 actual param-score 的 finite-time Poisson method。后续可用 score tail concrete threshold 与 true conditional concentration 探索是否 rare debt 可以排除。

## 2/3. 原 B protected mixed-curl 的 exact instantaneous Markov current / hidden conditional-memory 分摊

取 original same B real cos directions i=a=(1,0,0), j=b=(−1,−1,0), c=i−j=(2,1,0)，U 完整原 B camera real latent pairs（非加噪。共享原三模，不改传感器）。ROUND10 的 actual mixed three-frame rectangle coefficient
  M0=E[ψ_c(b_i^rev b_j−b_j^rev b_i)]
      = 2 sqrt2 a S_c/(V R²)>0, S_c=E ψ_c².
其中 b^rev=−b+2s/V。上述数值是原 true model all R retaining modes；不假设弱驱动、独立校准或代理 OU。

令 real projected Markov mean g_i=E[b_i|U]，s_i^m=∂_i log μ_U，j_i^m=g_i−s_i^m/V；conditional residual r_i=b_i−g_i，h_i=s_i−s_i^m。原 b_i^rev 的 conditional mean 是 g_i^rev=−g_i+2s_i^m/V（与具有 same μ_U 的 stationary Markov closure drift g 的 reverse 一致），residual r_i^rev=−r_i+2h_i/V。按 U 条件展开 exact cross terms vanish:
  M0 = E ψ_c(g_i^rev g_j−g_j^rev g_i)
        + E ψ_c(r_i^rev r_j−r_j^rev r_i)
     = (2/V) E ψ_c [s_i^m j_j^m−s_j^m j_i^m
                       +h_i r_j−h_j r_i].              (3)
记前者 M_vis、后者 M_hid。瞬时 Markov chain with conditional mean drift g 只能产生 M_vis；真正原 latent 的 mixed-curl 还含 hidden conditional term。物理上 M_vis 可来自 ROUND30 radial/phase/gauge currents，M_hid 来源于 unexplained hidden force/score matching。两个 terms signed，可互相增减。

等价 conditional curl identity:
  ∂_j g_i−∂_i g_j
    = E[∂_j b_i−∂_i b_j |U]+Cov(b_i,s_j|U)−Cov(b_j,s_i|U).
conditional Jacobian 的 score correction **不允许省略**。乘 ψ_c 后 stationary integration by parts in U（c distinct from i,j）给与 (3) 相同的 weighted identity
  sqrt2 a S_c/R²
   = E ψ_c(s_i^m j_j^m−s_j^m j_i^m+h_i r_j−h_j r_i).
因此即使完整 observed latent marginal Markov current j^m 精确0，原 ROUND10 正 coefficient 不消失；此时 **M_hid=M0>0 由真正隐藏 conditional memory 独立供给**。在 equilibrium a=0，j^m=0 且 r_i=h_i/V，hidden antisym 精确0；故 nonzero active bare first-order term 完全可以藏在 history，而非必须是显式 Markov phase circulation。这对于 J² vs Jp 的解释重要。

用本轮实际 score fourth moments 及 normalized candidate E ψ_c^4≤C S_c²（若不假定，保留真正 fourth moment 因子），得到 E ψ_c² (s_i^m)²、E ψ_c² h_i² ≤ C V S_c。令 Σ_{ij}^m=V E[(j_i^m)²+(j_j^m)²]，D_{ij}=V E[r_i²+r_j²]（实际 hidden conditional drift risk）。Cauchy on (3):
  sqrt(Σ_{ij}^m)+sqrt(D_{ij}) ≥ c sqrt(S_c)/R²,
  **Σ_{ij}^m+D_{ij}≥ c S_c/R⁴**.
特别若 visible static current contribution negligible in this bound，D_{ij} 必非零。此 lower 小，但是真正 all R conditional partition，非把 full total EPR 错传给 observed modes。

### Markov closure 的 dynamic entropy 缺口可由实际 mixed memory coefficient 认证

为避免把三帧差错写成 two-time first derivative，定义 D(t,s)=E[ψ_i(X0) ψ_c(X_t) ψ_j(X_{t+s})−swap i,j]；mixed rectangle T_h expectation
  Δ_h=D(h,h)−D(h,0)−D(0,h)+D(0,0),
D(0,0)=0。可在 0,h,2h frame 构造：D(h,0) 用 0,h；D(0,h) 用 h,2h（stationarity 同值），故整个 T_h 反转变号。ROUND10 exact ∂t∂s D=M(t,s)、M(0,0)=M0，finite R ∆_h=M0 h²+o(h²)。

对数学 stationary Markov comparator U with drift g=E[b_U|U]、same covariance/marginal μ_U，Fokker–Planck stationary，finite R smooth comparison/localization。其同一 observable rectangle leading coefficient M_vis。故 actual continuous latent path 与 comparator 的 T_h mean difference
  (M_hid) h²+o(h²).
同一 stationary marginal的 true standardized moments给 E T_h²≤C S_i S_j S_c 在两 path laws（Hölder，不要求三时独立）；Hellinger Cauchy & data processing：
  liminf_{h→0} h^(−4) D(P_{U,[0,2h]} || M_{U,[0,2h]})
      ≥ c M_hid²/(S_i S_j S_c).
ROUND28 filtering equality 对 comparator drift g（不需可逆）：
  D(P_U||M_U)=(V/4)∫ E||hat b_t^+−g_U(U_t)||² dt.
所以 actual M_hid nonzero 给真正 history-memory cost 的定量 short-time lower。若 j^m=0，则 M_hid=M0 known strict，所以上式 lower ≥c S_c/(V² R⁴ S_i S_j) in h⁴ coefficient；true S_i∼R^(−1−η) 则系数 ≥c R^(−9+η)。这是 physical h→0 at each R，不将 h_R=.004R² 代入 Taylor remainder。完整 frozen original propagation 仍需要按 ROUND10 actual mixed response residue 或其他真 nonzero certificate。

**总结**：本轮已实际证明 directional full/reference score core bounds、真实 rare-label feedback restriction 和 B bare mixed-curl 的精确 Markov-memory 分摊；原真 critical fixed-drive family、coefficient at original frozen five-frame lag、Jp vs J² independent clock 仍 OPEN。零新 physical integration、确认集封存。