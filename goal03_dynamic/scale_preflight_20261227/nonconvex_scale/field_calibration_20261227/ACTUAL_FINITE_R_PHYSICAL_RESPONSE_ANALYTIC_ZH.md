# 从真实能量空间到局部全阶物理 response：有限 R 可收敛 resolvent
此前只证明质量/场首次 stationary density tangent。这里在同一真实有限 Galerkin R 给出实际局部多参数 analytic response；没有新物理采集，亦不把局部收敛半径外推至 R→∞。

真实 ρ、A,T,δ_ρ 如前。实际 quartic logtail 与 globally Lipschitz subleading residual 给 symmetric Lyapunov V=e^(ε||X||²) 满足
 −S V/V≥c_R Z²−C_R, Z=||X||², S=−A.
Ground-state identity 因而推出 **∫ρ Z² f² ≤ C_R'(∫ρ|∇f|²+∫ρ f²)**。结合 actual finite-R Poincaré, centered energy space H={mean0,H¹(ρ)}, norm ||∇f||。任何固定 physical drift perturbation F of degree≤2 满足 |F|²≤C(1+Z²), 因而 f→F f 是 H→L²(ρ) 的 bounded multiplication。对 mass/field 甚至至多 degree1。

定义 true response operator B_F on H by
 (A+T) B_F f=−δ_ρ(F f), mean0.
其存在可由 compact smooth centered test functions 的 dense Galerkin construction：每个有限维矩阵 coercive A 且 T skew，能量估计 ||∇B_F f||≤||F f||，weak compactness 与 compact-supported tests 通过实际 smooth coefficients。唯一性的 energy test 可先局部截断；实际 v polynomial growth≤C(1+||X||)^3，T cutoff boundary ≤C ∫_{outer shell} (1+Z) z² ρ 对 solution z，因 ground-state estimate gives ∫ Z² z²ρ<∞，趋0。diffusion boundary 由 H¹ norm 控制。故全域 energy identity 合法。该操作也定义 B_F 1，因 F 的 true moments finite。

对 actual perturbed density ratio h_t=ρ_t/ρ，stationarity exact：
 (A+T)(h_t−1)=−t δ_ρ(h_t F),
所以
 h_t−1=t B_F 1+t B_F(h_t−1).
对固定 r,H mass/field perturb，前页已付 h_t∈1+H；更一般至多 quadratic physical perturbation 若保持 same quartic leading drift，χ3,χ2 可变但 compact parameter tail comparison gives ratio ≤exp(O_R(1+||X||³))，仍足够被真实 quartic tail 支付。后者需要对应的 tail transport smoothness uniform over compact parameter set（此处首先应用已审计 r,H，不擅自改实际模型）。

在 |t| ||B_F||<1 时严格
 **h_t=1+Σ_(n≥1) t^n B_F^n 1**, 收敛于 H¹(ρ)。
对多个 physical parameters t_i, F_i，取 B(t)=Σ t_i B_Fi，当 ||B(t)||<1，exact h=1+(I−B(t))^-1 Σt_i B_Fi1。于是 baseline true active stationary local physical response derivatives 对 L²(ρ) 任何固定 test 满足 convergent expansion；first score s=B_F1，mixed/higher responses 非形式 Taylor。一个显式 remainder
 ||∇(h_t−1−t s)||≤ |t|² ||B_F|| ||∇s||/(1−|t| ||B_F||).
这也说明如何在合格有限 R 给 Schur physical responses 做真正的数学 finite-difference fee（尚未支付可用的 numeric ||B_F||、λ_R，不能宣称当前旧数据已验证 derivative）。

不以这一定理将 finite-drive g 替换成无穷小 g，也不宣称 R-uniform analyticity、actual Wilson p amplitude、原 .004 KL 或 Gate D。真实 critical R dependence 仍需单独攻克。
