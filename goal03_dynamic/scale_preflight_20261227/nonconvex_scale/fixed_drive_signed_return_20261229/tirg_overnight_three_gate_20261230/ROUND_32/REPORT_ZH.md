# 夜间并行轮 32：真实临界隐藏 feedback 的低频谱必要质量；原 detector 快/慢 cadence 双侧障碍

**Gate D OPEN。** 原模型、原协议、原固定物理驱动、原 .004 工程五帧均不变；0 新物理积分。本轮把第一关所要求的 hidden force correlation 从静态转成严格的真实有号低频谱质量，并给出真正的 partial current clock 条件。对第二三关，在只用实际 normalized finite moments 的情况下，除了 old fast-mixing 消失界，新增 lag 太短时的 variogram-suppression；原冻结 cadence 不可凭想象归一化。

## 1 / 3. 真 q-label 对 required hidden feedback 的 Abel resolvent 与 spectral mass

沿 ROUND27 actual regular critical candidate：
  S=Var q→0, χ=VS→∞, z=(q−m)/sqrt S；
固定 bounded smooth label f(z)=z cutoff(z/M)，M fixed large，**actual Cov(f,H_m)≥.09 sqrt S**。H_m=aG−m A/6−C/18 是原真实全部隐藏非零波的 force composite。对任意 other-low Z，ROUND27 的 conditional covariance 分解至少有一个 genuine scalar
  F=E[H_m|Z]   或   F=H_m−E[H_m|Z]
满足 Cov(f,F)≥.045 sqrt S；也可直接 F=H_m。以下均取 centered f,F。若 Z 为真实完整 Fourier pairs、空间 equivariant 子空间，则这些 F 是零空间 charge（H_m 本身 invariant）。真正 aggregate Q all moments 给 Var F=M_F≤C, Var f≤C；没有 Gaussian substitution。

原真实 stationary generator L=S_op+A_op（避免与方差 S 混淆），S_op=(1/V)(Δ+s·∇) self-adjoint、A_op=v·∇ skew，Dirichlet ℰ(g,g)=V^−1 E||∇g||²。令 Σ_q=V E v_q² actual zero-mode component EPR，f normalized q label有
  ℰ(f,f)≤C/χ,
  ||A_op f||₂²≤C Σ_q/χ,
  ||L* f||₂≤C(1+sqrt Σ_q)/sqrtχ
（最后用 ROUND31 true score s_q/√V uniform L²，f'' term O(1/χ)）。在 ROUND22 genuine slow q branch B_R=1+V E b_q²=oχ 时 Σ_q=O(B_R)；若 static current 小可用更好的 Σ_q 而不用整体 drift fluctuation。

### A. 必须存在真正可预测的 zero-charge low memory，而非只静态相关

对原 actual semigroup P_t，C_f(t)=<f,P_t F>，有
  |C_f(t)−C_f(0)|≤||L* f||₂ ∫_0^t ||P_s F||₂ ds .
在 finite R ergodic stationary law 下 P_tF→0 in L²（或取 Abel），因此 genuine feedback 必须
  ∫_0∞ ||P_s F||₂ ds ≥ c χ/[sqrt(V(1+Σ_q))].
此积分为原真实 conditional predictive memory，不是把 clamped fast law 当作 full。normalized by sqrt M_F 后，若 F covariance itself scales S (M_F=O(S))，下界 ≥c sqrt(χ/(1+Σ_q))；若 F variance O1 且 χ∼R^(2−η), bounded Σ_q, η<1/2，则 even unnormalized memory 必 ≥c R^(1/2−η)。趋于 infinity；真实 F 不可能只来自 uniformly fast background。若 Σ_q→∞ 该结论可弱化，须用其真实值。直接用 b_q² 的旧 variogram 只有较粗界，本式用 exact stationary reversed generator。

### B. Abel spectral lower：保留 reversible Dirichlet 部分比粗 norm 更强

对 λ>0，u=R_λ F=(λ−L)^−1 F，actual
  K_λ=<F,u>=λ||u||²+ℰ(u,u)≥0 .
由
  <f,F>=λ<f,u>+ℰ(f,u)+<A_op f,u>
取 Cauchy，每项通过 sqrt K_λ 得（常数独立 R）
  **K_λ≥ c S/[ λ + 1/χ + Σ_q/(λχ) ].**               (1)
全 proof 在 actual nonselfadjoint L²(ρ)；skew 只是在能量式精确抵消，并未改成 equilibrium。若 Σ_q≪1/χ，λ∼1/χ 时 K_λ≥c Sχ；若 bounded Σ_q>0 且 Σ_qχ≥1，λ∼sqrt(Σ_q/χ) 时 K_λ≥c S sqrt(χ/Σ_q)。普通 direct L* norm lower 在 almost reversible q 时只给 sqrtχ，本式保留 Dirichlet 而改善。K_λ 是 true stationary F autocovariance 的 Laplace transform，可能有负 time lobes 但 Abel 值正；Bochner real spectral measure K_λ=∫ λ/(λ²+ω²) dμ_F. 若 M_F∼S，这是直接的 normalized slow spectral lifetime restriction，不从现有有限 R 名义计时推 z。

### C. signed low-frequency cross ownership，直接定位 actual scale

在真实 stationary process 的 reversible+irreversible generator 分解，Lyons–Zheng forward/backward martingale：
  f_t−f_0 = (M_t^+−M_t^-)/2 + ∫_0^t A_op f(X_s) ds.
两 martingale variance=2t ℰ(f,f)；因此 true variogram bound
  E(f_t−f_0)²≤C[t/χ+t² Σ_q/χ].
令 μ_f actual temporal spectral measure（real stationary centered f），对 t∈[0,1/Ω] 平均 variogram：
  2∫ [1−sin(ω/Ω)/(ω/Ω)] dμ_f
     ≥ c μ_f(|ω|≥Ω).
得到严格
  μ_f(|ω|>Ω)≤C[1/(χ Ω)+Σ_q/(χ Ω²)].                   (2)
对 actual joint stationary process (f,F) 的 matrix-valued spectral measure，任意频带 B 上 |μ_{fF}(B)|≤sqrt(μ_f(B) μ_F(B))。已证 real zero-lag cross covariance≥c√S。取
  Ω_R=K [ M_F/(χ S) + sqrt(Σ_q M_F/(χ S)) ]
      =K [ V M_F/χ² + sqrt(V Σ_q M_F)/χ ],
K fixed sufficiently large. 代 (2) 使高频 real cross contribution magnitude≤.5 c√S。于是 **signed** actual
  Re μ_{fF}(|ω|≤Ω_R) ≥ c' sqrt S,
  μ_F(|ω|≤Ω_R) ≥ c'' S.                              (3)
这里第二式 Cauchy 使用 μ_f 总质量≤C；没有将正负交替 autocovariance 当作 positive kernel。若 M_F=O1, χ∼R^(2−η), bounded Σ_q, η<1/2，则 Ω_R≤C R^(−1/2+η)→0；至少 order S spectral mass **必须位于趋零 physical frequency**，不可能是 ordinary independent UV background 即使其 total variance O1。若 M_F=O(S)，Ω_R≤C(χ^−1+sqrt(Σ_q/χ))，更接近真实 critical clock。若 q 的 Σ_q 随 χ 快速增大或 F variance 分支不满足条件，需用 actual Ω_R 判定，不能一概说指数。这个 low-frequency mass 是原物理 clock，对于 R-dependent fixed physical h_R=.004R² 必须另外证明 measured nonzero charges 的 clock；mediated hidden composite 是 zero charge。**第一关的临界反馈如果成立，必须同时带来这种真实低频物理内容**。若能证明 actual other-low mediator 与 high residual 都在 Ω_R 内 spectral mass=o(S)，就严格排除该 actual regular family；这比在固定盒减少静态 drift error 更直接。

## 2/3. 真实 measured nonzero charge 单模的 clock 也受其 partial current 限制

对任意原 real Fourier e_k coordinate ψ_k, variance S_k, χ_k=V S_k，take X_k=ψ_k/sqrt S_k（translation mean0）。Dirichlet=1/χ_k，A norm²=Σ_k/χ_k，Σ_k=V E v_k²。完全同 (2) 与 (1)（此处 f=F=X_k，cov=1）：
  μ_{X_k}(|ω|>Ω)≤C[1/(χ_k Ω)+Σ_k/(χ_k Ω²)],
  <X_k,R_λ X_k> ≥ c/[λ+1/χ_k+Σ_k/(λχ_k)] .
因此至少固定正质量 normalized autocovariance spectral weight 位于 Ω_k=C(χ_k^−1+sqrt(Σ_k/χ_k)) 以下。若 true critical χ_k∼R^(2−η)、actual Σ_k=O1，则 nonzero charge 的某个 physical low-frequency scale 至少 R^(1−η/2)；若 Σ_k≪χ_k^−1，则更慢 ≥χ_k。此是 independent actual current-sensitive spectral clock bound，不证明唯一 dynamic exponent，也不证明原 h_R=R²×.004 落在最佳时间尺度。与 ROUND27 charge-resolved L² mixing necessary floor 相互补充：zero-charge mediator slow 不蕴含 measured nonzero charge slow at required lag。

## Gate 2/3. 去掉指数矩前提的 detector variogram 上界：lag 太短也能真正抑制时间箭头

ROUND29 在 only true normalized all fixed moments 假设下，对 original raw Gaussian amplitude ε_R∼R^−η/2 (η>0) 得 fast-mixing 上界。现在取 actual stationary normalized latent movie U_P=(U0,...,U4)，reversal ℛU=(U4,...,U0) 是 Q 的 exact latent sampling coupling。定义
  V_C(h)=E||U−ℛU||²
        =∑_{j=0}^4 E||U_j−U_{4−j}||² .
此为 actual normalized variograms（lags 0,2h,4h），不是任意 time-series fitted clock。Same observation Gaussian independent。

用 ROUND29 reversal-symmetric central event max_j||U_j||≤M_R=R^ν, 0<ν<η/2；tail mass和 moments superpoly small，KL convexity plus Gaussian transport 支付 tail；中央 ratio forward-reverse
  Δ_c(z,y)=E_c[exp(z y·U−z²||U||²/2)
                     −exp(z y·ℛU−z²||ℛU||²/2)] .
由于 reversal 保持 vector norm，沿两线性 exponent 连线，对 |z|=1/M_R，
  |Δ_c(z,y)|≤ C |z| ||y|| exp(C||y||+C) E_c||U−ℛU||.
故 Gaussian L² norm ≤ C √V_C(h)/M_R。无真实 mixing rate assumption。在 central analytic expansion，原 lower-degree time-odd Hermite zeros (A d=4, B d=3) 仅被 tail O(R^-N) 微扰；同 ROUND29 Cauchy 及 Q_c/φ Jensen lower。于是
  **I_C ≤ C ε_R^(2d_C) M_R^(2d_C−2) V_C(h) + C_N R^−N.**   (4)
该式在 ε_R M_R<1/2 eventual；d_A=4,d_B=3。与 ROUND29 independent-product mixing upper 并用，取 min：
  I_C≤C ε^(2d) min{ M_R^(2d) δ_C(h)^2, M_R^(2d−2) V_C(h)}+tail.
如果真实 δ_C(h_R)=O(R^-ζ_C)、actual V_C(h_R)=O(R^-v_C)，I_C∼R^-θ_C，任意 ν→0 得
  **θ_C≥d_C η+max(2ζ_C,v_C).**
这给出真正的双侧 cadence debt：采样间隔太长（predictive mixing）时 arrow 消失；太短（normalized latent essentially unchanged）时同样消失。只有 actual nontrivial scaled time window 可以支持没有额外 attenuation 的 proposed θ。若 true dynamic clock T_C∼R^z, z>2 且 actual normalized variogram short-scaled-window exponent γ>0 verified，h_R/T_C∼R^(2−z) ⇒ v_C≥γ(z−2)，有额外 detector exponent。若 z<2 且 actual sector exponentially mixes, ROUND29 排除 polynomial. 这不证明 z=2，也不把 candidate z 带回改 protocol。原 IA<IB conditional R3 结果保留，但 critical scales 未认证。

### 更尖锐的 original B protected rectangle 具有双 increment 几何

ROUND10/31 actual B mixed rectangle，使用同 0,h,2h 三帧，exact algebraic random variable
  T_h = ψ_c(h)[(ψ_i(0)−ψ_i(h))(ψ_j(2h)−ψ_j(h))
              −(ψ_j(0)−ψ_j(h))(ψ_i(2h)−ψ_i(h))].
其 expectation 就是 D(h,h)−D(h,0)−D(0,h)+D(0,0)，D(0,h) shifted by stationarity，equal-time last term cancels。故不是一般 cubic 一次 increment test；**两个 legs 的实际变动都必要**。除以 sqrt(S_i S_j S_c)，记 standard variograms v_i(h)=E|ψ_i(h)−ψ_i(0)|²/S_i，实际所有固定 moments 下 Hölder & Lp interpolation（对两个 increments 用 p>2 arbitrarily close to2，第三变量 high moment fixed）：
  |E T_h|/sqrt(S_i S_j S_c)
      ≤ C_ε [v_i(h) v_j(h)]^((1−ε)/2)
对任何 fixed ε>0。这里 ε 是 interpolation slack，不是 detector amplitude。若 v_i=O(R^-p_i),v_j=O(R^-p_j)，该 specific squared normalized B contrast upper R^{−(1−ε)(p_i+p_j)}。ROUND10 若真能把 micro h² coefficient 相对误差控制至 original h_R，预测 squared normalized mixed signal ≳R^{−(1−η)}；于是另一个必要条件 **p_i+p_j≤1−η**（任意 slack→0）。若 true scaled dynamics z_i,z_j>2 and small-time exponents γ_i,γ_j verified，p_i+p_j=(z_i−2)γ_i+(z_j−2)γ_j 过大则 protected propagation 假说不可能。此只约束实际 protected mixed coefficient，不说所有 B cubic moments 都是该 rectangle。真实 signed residual 仍需直接证，不可用此 upper 反推 B lower。

**结论**：原三关尚无 PASS；真实 critical feedback 的动态 spectral mass 与原 detector cadence 双侧必要条件已严格给出，避免将局域正 curl、full EPR、zero-charge 隐反馈的 clock 与 observed nonzero charge 的 fixed five-frame arrow 混在一起。下一步要从原实际模型证明或排除这些真正的低频质量条件，而非再做未获授权的物理积分。