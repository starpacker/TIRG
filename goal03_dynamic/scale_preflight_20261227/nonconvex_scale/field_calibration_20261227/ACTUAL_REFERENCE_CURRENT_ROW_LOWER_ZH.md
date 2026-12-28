# 真 active ρ 下低模反对称参考流的非零一致下界
在同一原 fixed physical drive 3D continuous Galerkin，前几轮已证明参考 S row 的实际 H^-1 上界及真 UV 漂移矩。此处进一步证明 reference row **在真实 active ρ 中也不能自然消失**。参考与实际 current 不等价；实际 v−V_ref 可能抵消，未证明 Gate D。

## 1. 真 stationary Fisher identity 提高物理漂移矩上界
w=∇logρ，v=b−w。真实 stationary div(ρv)=0 给 Eρ v·w=0。可从有限漂移矩、截断 entropy integration 合法化 Fisher：I(ρ)=E||w||²≤E||b||²，随后分部积分
 E||w||²=E b·w=−E div b=Tr K+rN+(uN/2) E Z.
active Jacobian trace 严格0，均匀 H 亦不贡献。于是
 E||b||²=E||v||²+TrK+rN+(uN/2)E Z.
实际 v 是 β 在 true-ρ gradient complement 的投影，E||v||²≤E||β||²。用上轮物理参数包 |r|/R²≤.17, |H|/R^2.5≤.15, E Z≤16R，Eβ²≤116.822R⁵，得更紧
 E||b||²≤(106.53+116.822)R⁵=223.352R⁵
（旧独立 Young upper 893.410，不再需要）。这仍不说明真实 global current 的尺度指数。

## 2. 真 active ρ 中任意固定宽度比例 UV annulus 有非零统一能量
对任一实 Fourier subspace J=−J（例如 shell aR≤|q|≤bR, 0<a<b<1），Z_J=Σ_J |X_q|²，N_J 为该子空间实维数。真实 additive noise D=1 的 stationarity
 N_J=−E ReΣ_(q∈J) conj X_q b_q.
Cauchy gives
 E Z_J ≥ N_J²/(EΣ_J |b_q|²) ≥ N_J²/(E||b||²).
当 annulus 固定比例宽，N_J/R³→(4π/3)(b³−a³)>0。结合§1，E Z_J≥c_(a,b) R，已知 E Z≤16R。故真实 active stationary 的 broad UV shell energy 同阶 R，不需 Gaussian wick、actual density LSI 或任何新静态观测。对 shifted annulus 可取严格内缩的 symmetric J；固定 shift p 不影响 leading count。该下证非常保守，但严格。

## 3. 参考 j 的 true H^-1 lower，不只是显式 tensor row lower
S^sm_{p q}=2g (K_p−K_q)/(a_p+a_q+a_(p−q)) Θ_{pq} X_(p−q) 为本轮 smooth anti reference（θ=1≤.75,0≥1）。固定 nonzero low p（原 A/B modes），令 I_p={q: aR≤|q|≤bR, aR≤|p−q|≤bR}, 0<a<b<.75。受真实 covariance 的 translation symmetry，cos/sin 等价。R 充分大时 Θ=1，q high, l=p−q≈−q，故 c_{pq} 具有同一负号且 |c_{pq}|≥|g|/2（g 正号时，反号相同绝对）。选 **显式 actual polynomial dual**
 F_p(X)=½ Σ_(q∈I_p) X_q X_(p−q).
I_p 在 q↔p−q 下不变，故对实 Fourier 复扩展梯度 exact ∂F_p/∂X_q=X_l。以 real ψ=√2 Re F_p 和 real unit linear f=√2 Re X_p，平移对称消去 charge 2p cross terms：
 E||∇ψ||²=Σ_(q∈I_p) E|X_l|²=:M_I.
真实 V_ref=δ_ρ S^sm 的 row integration by parts（complex covector conjugate，通常梯度的−q coordinate 对应同 q）给
 |〈ψ,V_ref·∇f〉| = |Σ_(q∈I_p) c_pq E|X_l|²| ≥ |g| M_I/2.
不需要 Gaussian fourth moments、未知 steady score 或 actual projector gradient correction；只用同号系数与真实第二矩。M_I≥E Z_J≥c R，通过选内缩 symmetric annulus J⊂I_p。true symmetric A_ρ=−ρ^-1 div ρ∇ 的 Dirichlet variational 下界
 ||A_ρ^-1/2(V_ref·∇f)||² ≥ |〈ψ,V_ref·∇f〉|²/E||∇ψ||² ≥ g_R² M_I/4 ≥ (3/10000)c.
结合已证 true row upper ≤.0768（物理包），得到每个原固定 nonzero low Fourier 的 **true-ρ reference current H^-1² 严格统一双侧界**。常数保守、lower 非零；这与 prior Gaussian UV force limit 是不同的 actual stationary 数学结果。

重要欠款：真 current v=V_ref+w，w=actual coexact residual，可能抵消或增大本参考信号；以上没有证明 true v 的 inverse lower/upper。更没有把这个全场 hidden source 的 inverse norm当 noisy camera score 非零。要拿下 Gate D，仍须 true w 的 signed low observable projection、actual Q2 inverse传播、实际 p coupling 和时间尺度。若能证明 ||A_ρ^-1/2(w·∇f)||<½ reference lower norm，则 triangle 给实际 current 非零（只是低 Fourier inverse source，不自动 KL）。本页为真实 nonperturbative fixed physical drive 的结构结果；无数据新采集。
