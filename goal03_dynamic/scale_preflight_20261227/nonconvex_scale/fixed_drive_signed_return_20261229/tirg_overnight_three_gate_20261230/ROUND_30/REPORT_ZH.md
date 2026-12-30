# 夜间并行轮 30：真实 low Poisson gradient 从 d 到 sqrt(d)，再定位到 clamped 条件均值；原 phase/radius/gauge current 的严格分解

**Gate D OPEN。** 原 fixed-drive zero-field 3D、原冻结相机与协议不变。0 新物理积分。此轮改善真正 finite-time actual parameter derivative 的维数损失；若临界反馈无法由低 q 单方向支持，则进一步明确是 growing low channels 或 clamped low-background 的条件 composite spatial structure，而不是任意假定高噪声自平均。

## 1. high adjoint 的真实 retained quartic energy 支付 low-direction operator norm

沿 ROUND26 low cube 与原 high complement，h_H contraction exponent κ_H>.5795。ROUND29 的 u_T=−∫(P_t^ell F−barF) dt，F=b_q。取 low real Fourier **完整正余弦 pair 子空间** U⊂L，实维 d，e∈U、||e||₂=1，k_U=max physical |k/R|。U 须在 D_j 下封闭（否则补其 paired subspace，维数至多×2）。定义实际瞬时非负 multiplier op
  M_U(X)=||P_U M_{X²} P_U||op,
  G_U(X)=||P_U M_{|DX|²} P_U||op .
其中 M_g 是 spatial multiplication，P_U orthogonal。固定 ell、initial y 的 clamped trajectory 上，令 g_t=∇_y F(X_t); adjoint w_s=U_H(t,s)^* g_t, 0≤s≤t。使用原 high metric contraction 的 Euclidean norm 版 ∥w_s∥≤C exp(−κ_H(t−s))∥g_t∥，以及 ROUND24 原 actual Euclidean retained quartic form
  <w,A_H^* w>=<w,A_H w>≤C||w||²−c||X_s w||² .
在 r=t−s 的反向方程乘 exp(κ_H r)，积掉 adjoint energy，右端 C∫e^κr||w||²≤C||g_t||²，因此
  ∫_0^t exp(κ_H(t−s))||X_s w_s||₂² ds≤C||g_t||₂² .
这不同于估计 ∥X_s∥∞（真实 sharp ball 下不能这样做）。对任何 low e，linear homogeneous component P_H(9K+τ)e=0；parameter drift B e=P_H Db e。精确保留 active term：
  |<w_s,B_s e>|
   ≤ ||X_s w_s||₂ sqrt(M_U(X_s)) /6
      +2|a| ||w_s||₂ k_U sqrt(G_U(X_s)).
后项因 D_j e∈U，∑||D_j e||²≤k_U²；Cauchy 对 |DX|²|De|²。所以 pathwise 取 sup_e 再做时间 Cauchy：
  ||∫_0^t P_U B_s^* w_s ds||₂²
   ≤ C ||g_t||₂² ∫_0^t e^(−κ_H(t−s))[M_U(X_s)+k_U²G_U(X_s)] ds.   (1)
此处不要求 e 与 X/噪声独立。∇ell P_tF 是 E_noise[∇ell F+上式 response]；direct derivative norm²≤C(1+Q_t) independent of d。参考 ∇ell barF 用 ROUND28 精确 stationary response <B^*∇_yu_∞>：u_∞ 高 y-gradient 由 semigroup integral；stationary time shift 将 Eν ∫_0∞ B_0^* U_H(t,0)^* g_t 移为 Eν ∫_−∞⁰ B_s^* U_H(0,s)^*g_0，与 (1) 同一 infinite-past bound，不需要证明 ∂ell u_∞。

### A. 无条件的 actual dimension improvement d→sqrt(d)

仅用 normalized spatial Cauchy/Fourier evaluation ∥e∥∞≤sqrt(d)，∥e∥₄²≤sqrt(d)，故
  M_U≤sqrt(d) ||X||₄²=sqrt(d) sqrtQ,
  G_U≤sqrt(d)||DX||₄²≤9 sqrt(d) sqrtQ .
ROUND28 true actual initial nonstationary clamped Q^p moments、reference λ all fixed moments 支付 (1) 中 product with ∥g_t∥²≤C(1+Q_t)。于是对 actual joint initial μ_L μ_ell，均匀 t：
  Eρ||P_U∇ell P_tF||² + Eρ||P_U∇ell barF||² ≤ C(1+sqrt d).
integrate t over T:
  **Eρ||P_U∇ell u_T||² ≤ C T²(1+sqrt d).**              (2)
ROUND29 是 O(d T²)，此处真正开方，且对随机实际 full low background 与 arbitrarily aligned high adjoint 有效。

## 1. 更细：actual gradient 成本由 clamped 低条件平均 composite multiplier 控制

### uniform-in-time volume-speed Q tail，including actual-initial clamped trajectories

ROUND29 exponential Lyapunov 对 frozen ell 的 Q，取 λ'_R=cV 足够小（可小于 V/288）。outside Q0(ell)=C(1+Qell) retain negative rate λ' W；inside source≤ Cλ'(1+Qell) exp(λ' Q0(ell))。Dynkin/截断给
  E_noise exp(λ' Q_t) ≤ e^(−λ't) exp(λ' Q_initial)
                         + C(1+Qell) exp(λ' Q0(ell)).
真实 initial ρ 与 Qell≤C Q_actual，λ' 取足够小使上式第二项指数系数也在 ROUND29 原 exp-tail 范围，积分 ell,y 得 sup_t E exp(cV Q_t)≤C exp(C'V)。所以对某固定 K，actual-initial clamped trajectory Q_t>K 的概率及固定阶 moment tail uniformly ≤C exp(−c'V)。不是假设其已 stationary。这让 (1) 中 ∥g_t∥² 的 rare high-Q tail 可直接吸收：M_U+G_U≤C sqrt(d) sqrtQ_s、d≤N=O(V)，all moments + exp tail ⇒ tail expectation exponentially小。其余区域 ∥g_t∥² 有固定上界，无 Cauchy 造成的额外 d 次方。

### 真实 conditional reference 的 high fluctuations 对任意 soft U 的 operator cost ≤ d/sqrt V

定义 deterministic reference fields
  m_ell(x)=Eν_ell X(x)²,
  g_ell(x)=Eν_ell |DX(x)|²,
以及
  C_U = E_{μ_L} [||P_U M_{m_ell}P_U||op
                    + k_U² ||P_U M_{g_ell}P_U||op].
这些是 μ_L-dependent clamped conditional mean，可能继承 actual extensive low background 的临界空间结构。不能把它们当作 homogeneous constants。

对 fixed ell，clamped ν uniform Poincare C_H/V。任意 real/complex Fourier coefficient z_k(X²) 的 high gradient norm≤2||X||₂；同理 z_k(|DX|²) gradient norm≤2||DX||₂（band derivative op≤1，IBP P_H D）。因此
  Varν z_k(X²), Varν z_k(|DX|²) ≤ C (1+sqrt Qell)/V
uniform k。无需 homogeneous mean。Fourier multiplier matrix restricted to U 共 O(d²) entries，每个 entry 为上述 coefficient 或固定 2 项 cos/sin combo。HS norm squared 的期望为各 entry variance 之和，得到
  Eν||P_U M_{X²-m_ell}P_U||op
   ≤ [Eν||...||HS²]^.5 ≤ C d (1+Qell^1/4)/sqrt V
（|DX|²同理）。按真实 μ_L 积分，reference clamped stationary X' 有
  Eλ[M_U(X')+k_U²G_U(X')]≤C_U+C d/sqrt V .
**高条件随机涨落并不需要 d 次独立性**，是真实 high Poincare + HS estimate；conditional mean 才是非均匀项。

再用 actual-initial high y↔ν y' optimal conditional transport coupling，同 ell 同噪声。δ_s=y_s−y'_s，E||δ_s||²≤C e^(−2κs) barD/V，barD=E conditional KL。对于任何 normalized e in U，
  ||X_s e||₂≤||X'_s e||₂+sqrt d ||δ_s||₂ ;
active composite similarly DX difference ≤||δ_s||₂, evaluation sqrt d.
因此 actual-initial trajectory
  E[M_U(X_s)+k_U² G_U(X_s)]
    ≤ C[C_U+d/sqrt V+d e^(−2κs) barD/V].
把此式代 (1)，并使用上 uniform Q tail 去掉高随机 terminal g_t 的额外 Cauchy loss，reference mean derivative 同理无 actual coupling term，得到更强的
  **Eρ||P_U ∇ell u_T||²
       ≤ C T² [1+C_U+d/sqrt V+d barD/V].**             (3)
取 (2),(3)较小者。真实 high fluctuations / actual high initial mismatch 的影响已 quantifiably 分离；**尚欠 C_U 的 actual low-marginal bound**。若 only conditional mean composition 非均匀造成 C_U growing，恰说明 clamped low effective background 已携带宏观反馈，而非高噪声 bare amplification。

### 临界必要机制的范围：低 block 至少多大，或 conditional mean 必须变大

ROUND29 fixed restoring branch 与 regular χ:
  c≤C e^(−κT)sqrt(barD/χ)
       + (C T/sqrtχ)Σ_i sqrt(Σ_i × min{1+sqrt(d_i), 1+C_{U_i}+d_i/sqrtV+d_i barD/V})
       + C sqrt[Σ_q(1+barD)]/χ +o(1).
原 actual Σ_i=V E||v_{U_i}||²。若 minimal entropy barD=Oχ、regular B_R=oχ（Σ_q=oχ），取 fixed T 足，前后可忽略/小。若所有反馈 work 只能由 d 个 Fourier soft directions，且 per-direction EPR average bounded (Σ_U=O(d), 未从数据证)，generic (2) 强制
  d^(3/4)≥c sqrtχ,  即 **d=Ω(χ^(2/3))**.
原候选 χ~R^(2−η)，η≈0.036 的传统量级，则 d≥R^(1.309...)、radius integer K≥R^(.436...)；ROUND16 已排除 direct low terms 的 K_R=R^α, α<(1+η)/(3+1.5η)≈.339 ⇒ d=oχ^(2/3)。因此在这些明确真实条件下，该 growing ultra-low block 仍不能 alone produce restoring cancellation，必须中间波或 divergent per-mode EPR；并非只能排除 q。

若 d=o(sqrt V)、dS=o1、C_U=O1，则 (3) 给 uniform-in-d bound，甚至不需 per-direction estimate，只要 Σ_U=oχ 即不能供应该 work。反之若 actual other channels negligible、Σ_U≪χ，必须 C_U 或 d barD/V growing enough。对有正 η 的 Round16 narrow band，d~R^(3α) 的上述 d/sqrtV 与 dS 可同时→0；在 barD=Oχ branch 中，(3) 真实 high fluctuation 是严格小量。因此真正 next bottleneck 可精确定位到 **clamped conditional mean spatial multiplier C_U under actual low marginal**, 而不是 unknown random high noise derivative sup。实际 C_U、Σ_U 和 low restoring gap 仍没有总体证书，Gate1 OPEN。

## 2/3. 原 A/B 的 actual marginal Markov current：径向、相位闭合、gauge 相位与 history 的正分解

沿 ROUND28 真实 projected marginal μ_C，以及 j_C^m=E[b_C|U]−∇log μ_C/V。原每 complex Fourier pair 写 ψ_i=r_i e^(iθ_i)（用原 normalized real pair 的一致复坐标；若采用 1/sqrt2 complex amplitude，统一欧氏 metric 常数即可，以下用 Cartesian real pair radius）。原 spatial translation 是二维 phase group，其在三个 mode 的 orbit 由两个独立 charges a,b 生成；唯一 invariant phase
  φ_A=θ_a+2θ_b+θ_c, n_A=(1,2,1);
  φ_B=θ_a−θ_b−θ_c, n_B=(1,−1,−1).
n 原整数 primitive，translation group images 完整 kernel（共有 a,b det −1）。所以 actual density 与 equivariant current 的 polar components 只依 (r_a,r_b,r_c,φ)，空间 inversion 使 φ→−φ。真实 μ density 及径向 current j_{r_i} 对 φ even，角速度 current j_{θ_i} 对 φ odd。原 2-mode shared 没有 invariant φ，所以角 current exact0（ROUND28）；三模有 φ 后，不能宣称 gauge 角 current 为0。

在 r_i>0（实际平滑 density 使 singular axes measure0），polar EPR metric：
  Σ_C^m=V Eμ [∑_i j_{r_i}²+∑_i r_i² j_{θ_i}²].
置 D_r²=diag(r_i²)，invariant phase rate ω=n·j_θ。用 metric orthogonal projection
  j_θ^phase=D_r^(−2)n ω/(n^T D_r^(−2)n), 
  j_θ^gauge=j_θ−j_θ^phase, n·j^gauge=0.
精确 energy splits
  **∑ r_i² j_{θ_i}² =
     ω²/(∑_i n_i²/r_i²) + ∑ r_i² (j_{θ_i}^gauge)²**.
前项仅 closed phase φ drift，后项改变绝对 phases、保持 φ（沿 translation orbit）。因 μ 与所有 polar components 只依 φ，
  ∑_i ∂_{θ_i}(μ j^gauge_{θ_i})=∂_φ[μ n·j^gauge]=0.
故 gauge current 在实际 marginal divergence 中自动 solenoidal；即使 φ distribution 无 stationary circulation，gauge phase arrow 仍可能被原 camera 的 absolute phases 看到。此处 radial + invariant-phase Markov current + gauge-phase Markov current **各非负 EPR**，再叠加 ROUND28 independent history-memory cost in reversible comparator (E)。不能从一张 invariant phase histogram 证明 time arrow 无/有，也不能只用 φ clock 为整个 camera 标度。

### 原 charge irreducible mixed derivative 的实际物理归属

对任一 current-state functions f,g of camera U，actual stationary two-time difference derivative at zero physical lag exact
  lim_{t→0} [E f(U0)g(Ut)−E g(U0)f(Ut)]/t
    =2 Eμ f j_C^m·∇g .
由 L 与 L* difference 2v·∇；conditional E[v_C|U]=j_C^m。此瞬时导数由 actual static marginal current 完全决定；非 Markov memory 可以在更高时阶进入。

B irreducible triad example f=ψ_a conjugate(ψ_b), g=conjugate(ψ_c), total charge0. Inversion kills imaginary part；上 derivative equals
  2 E r_a r_b [ j_{r_c} cosφ_B + r_c j_{θ_c} sinφ_B ] .
A irreducible quartet f=ψ_a ψ_b², g=ψ_c similarly
  2 E r_a r_b² [ j_{r_c} cosφ_A − r_c j_{θ_c} sinφ_A ] .
因此即便相位 irreducible moment，瞬时 arrow 也不是纯 closed-phase current，可有 radial-phase coupling 或 gauge angular work。Cauchy gives strict possible lower on actual marginal c-sector EPR, e.g. B:
  V E[j_{r_c}²+r_c²j_{θ_c}²] ≥ V |Δ'_B(0)|²/(4 E r_a²r_b²).
A denominator E r_a²r_b⁴。只对**真 nonzero two-time first derivative**使用，ROUND10 protected three-frame h² mixed curl 并非该 derivative，不把它错误当作已证静态 Markov current nonzero。B 已证明某个真实 higher-order short-time contrast nonzero，若 instantaneous Markov currents 全为0，则该 arrow 必通过 memory，正是需要检验的分支。A/B pair-power time difference f=r_i²,g=r_j² 的 initial derivative 恰 4 E r_i² r_j j_{r_j}，完全 radial，与 ROUND27 extra power J² competition 直接一致。还需要真实有限 h、posterior/history propagation；不宣称瞬时计算证明原 frozen I_A<I_B 或 θ。

**结论**：新实际 Poisson gradient 界真正减少维数损失，同时把高 conditioned randomness 和 actual low-dependent mean structure 分开；原相机 Markov arrow 的 radial、closed phase、gauge 和 memory 机制精确区别。真实 C_U/Σ_U、同临界族及 finite frame propagation 均 OPEN，未改变原确认门槛。