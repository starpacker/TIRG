# 夜间并行轮 29：真实 Q 大偏差尾；有限时 Poisson 参数敏感度与 q-only 反馈排除；无指数矩前提的原电影 KL 幂律必要界

**Gate D OPEN。** 原 3D zero field fixed drive、原 cutoff、原 A/B h=.004 五帧均保持。0 新物理积分。此次在已证 ROUND28 基础上真正支付 aggregate exponential tail，移除 Poisson transfer 的 R^γ 损失，并用有限时解（不需要 infinite-time parameter derivative）闭合逐 Fourier 方向 actual sensitivity；第二三关把 detector KL mixing 指数必要界从 uniform exponential quadratic normalized latent 放宽到所有固定有限矩。

## 1. 实际 aggregate quartic 的 volume-speed 上尾（不是单点或标准化软场 Gaussianity）

沿 ROUND28，Q=∫X⁴, Z_abs=||X||₂², P3=||P X³||²。已证 pointwise
  LQ≤−P3/9+C(1+Q), P3≥Q^(3/2), Γ(Q)=16P3/V.
取 λ_R=V/288，则
  L exp(λ_R Q)
     ≤ λ_R exp(λ_R Q)[−P3/18+C(1+Q)].
选择固定 Q0 足够大，Q≥Q0 方括号≤−1（R 一致），inside 的 positive part≤C0。用 concave bounded smooth cutoff of W=exp(λ_R Q)（chain rule 第二项非正），stationary IBP 后 Fatou：
  Eμ[exp(λ_R Q) 1_{Q≥Q0}] ≤ C0 exp(λ_R Q0).
因此 **Pμ(Q>Q0+t)≤C exp(−V t/288)**，t≥0。这是原 actual interacting invariant law（active skew term 由真实 quartic barrier 支付）。同时对固定 p、固定足够大 K，E Q^p 1_{Q>K}≤C_p exp(−c V)。不从 finite R 定标拟合出该 tail，不声称 Q 集中在单一值。

对 ROUND26 low cube 解析分解固定 ell，clamped reference 真法 ν_ell 的 ROUND28 点态
  L_H Q≤−P3_H/9+C(1+Q)+C Q^(3/4) Qell^(1/4),
  P3_H≥Q^(3/2)/16 when Q≥C(1+Qell), Γ_H=16P3_H/V.
同 λ_R 负项保留一半。选 Q0(ell)=C_*(1+Qell)，outside bracket≤−1、inside positive part≤C(1+Qell)，于是
  ν_ell(Q>Q0(ell)+t)≤C(1+Qell) exp(−V t/288).
同一 cutoff 论证无需额外 tail assumption。ROUND26 cube L4 pointwise operator bound 使 actual Qell≤C Q_actual；上 true actual exp tail 因而给 Qell 固定 K 以上的 exp tail。联合 λ=μ_Lν_ell 用 split Qell≤K / >K 和 ROUND28 uniform moments Cauchy，得 **λ 的 Q 亦有固定阈值以上的 exp(-cV) 尾**（需阈值可更大）。此结论含 extensive 任意低背景的实际 μ_L 采样权重；非针对新物理试验。

## 1. 真 Poisson force correction 的逐 Fourier 参数敏感度：有限窗口 exact identity 足够

原 F_ell(y)=b_q(ell+y), bar F=Eν F。取有限时数学 high semigroup solution
  u_T(ell,y)=−∫_0^T [P_t^ell F_ell(y)−bar F_ell]dt,
  L_H^ell u_T=F_ell−P_T^ell F_ell,
  Eν u_T=0.
不假设无限时 ∂_ell u uniformly 存在。ROUND28 same-noise high contraction + weighted radial ∫ e^(−κt)EQ_t 证明的 weighted y-Lipschitz 适用于全部 T，常数一致：
  |u_T(y)−u_T(y')|≤C||y−y'||(1+||y||+||y'||+||ell||₄²),
  Eλ u_T²≤C/V .
现在 true actual μ_ell 对 ν_ell transport T2，bar D=E D(μ_ell||ν_ell)。记 coupling M=1+||y||²+||y'||²+Qell，V Eρ u_T² ≤ C + C V Eπ ||y−y'||² M。第一节证明对某固定 K，Eπ M² 1_{M>K}≤C exp(−cV)（M≤C(1+Q_ell+sqrt Q_y+sqrt Q_y')，用两边 marginals 和真 exp tails、uniform moments）；||y−y'||²≤C M，低尾用 T2。故彻底移除上一轮的 R^γ loss：
  **V Eρ u_T² ≤ C (1+bar D)**  uniformly T,R.             (1)
此式针对真正原 cubic force，并非 clipped observable。

### 逐规范 real low Fourier e 的实际 ∂_e u_T L² 成本 ≤CT

单位实 e 的 ||e||∞+||De||∞≤C 对原所有 retained low Fourier 成立。固定 y 初值，clamped param derivative v_e(t)=∂_e y_t 起始0，方程为
  ∂_t v_e=A_H(X_t) v_e+P_H Db(X_t)e .
source（线性项低高正交）≤C[||X_t||₄²+||DX_t||₂] in L²；共 high metric contraction 给
  ||v_e(t)||₂ ≤ C ∫_0^t e^(−κ_H(t-s))(1+sqrt Q_s)ds .
ROUND28 Foster 对 Q^p 在 deterministic ell、initial y 的 nonstationary 版
  L_H Q^p≤−c_p Q^(p+.5)+C_p(1+Qell^(p+.5))
蕴含 uniform t moments，依赖 initial Q 与 ell 多项式；现在在 actual initial ρ 与 clamped fresh noise 下积分，真实 initial/actual Qell 所有固定 moments 已证 ⇒ Eρ E_noise Q_t^p≤C_p uniformly t,R。故 v_e all fixed probability L²-norm moments 均有一致界。不需要 uniform spatial Lp of v_e。有限 R differentiation 局域化后由这些 moments 取极限。
  ∂_e P_t^ell F_ell(y)
    = E_noise[∂_e F(X_t)+<∇_y F(X_t),v_e(t)>].
其中两个 scalar/gradient derivative 分别≤C(1+sqrt Q_t)；Cauchy + Jensen 给 Eρ |∂_e P_t F|²≤C uniformly e,t,R。对 reference mean derivative 使用 ROUND28 exact
  ∂_e bar F= Eν∂_e F− Eν<∂_e b_H,∇_y u_∞>,
其 RHS 由 reference actual moments ≤多项式 Qell，按真实 μ_L 积分也给 Eρ |∂_e bar F|²≤C。这只用 u_∞ 的 **high y-gradient** 已证，而不是 ∂ell u_∞。Minkowski：
  **||∂_e u_T||_{L²(ρ)} ≤ C T** .
所以任意 subset U of d actual low Fourier directions
  Eρ ||P_U ∇_ell u_T||² ≤ C d T².                       (2)
这支付了前几轮的 finite-time actual parameter sensitivity。全 low cube d=Θ(V)，不能把 (2) 当作 independent-of-d bound。

### finite-time residual 以真正 conditional entropy 恢复小尺度，避免必然 logR 时间罚

同一 ell 的 actual μ_ell 初态与 ν_ell 初态，在同一真 high Brownian 演化。F 的 actual Lipschitz-on-Q 差异与 high contraction：
  |Eρ f_R(q)[P_T^ell F−bar F]|
   ≤ C ||f||∞ e^(−κ_H T) sqrt(bar D/V).                 (3)
因为 E初始δ²≤2C_H barD/V，E终端[1+sqrt Q_t+sqrt Q'_t]²≤C（上述 actual-initial Q moments），Cauchy 即证。对任意 actual barD 也可使用 coarse initial norm 给 C e^-κT。若 barD=O(χ)，真实尺度 √S 内先固定 T 足够即可，不需 T∼logR。

## 1/3. 明确排除“只靠 q 的直接低流”在合理临界候选中的最小熵反馈

对 real regular critical candidate 如 ROUND16/27，S=Var q、χ=VS；固定 bounded normalized label f_R。真实 original stationary force E f_R F=o√S。若 ROUND26 的 strict clamped restoring branch E f_R barF≤−c√S，结合 finite-time Poisson exact current IBP，
  E f_R(F−barF)
     =−E f_R v_L·∇ell u_T−E f_R' (u_T−E[u_T|q]) v_q
       + E f_R(P_T F−barF).
用 (1),(2),(3)，分任意 real low Fourier 组 U_i、d_i 及真实 partial EPR Σ_i=V E||v_{U_i}||²：
  c−o(1) ≤ C e^(−κ_H T) sqrt(barD/χ)
           + CT /sqrtχ × Σ_i sqrt(d_i Σ_i)
           + C sqrt[Σ_q(1+barD)]/χ.                    (4)
对某组若真正 signed current work 已证明为 o√S，可合并进 o(1) 而不需支付该组绝对 bound。公式 (4) 以有限时 exact solution 工作，不用未证 actual low parameter score transfer。

**1.** 若 barD=Oχ，选充分大固定 T 使第一项<c/4；如果只有 q-only signed work（other-low contribution=o√S），且真实 regular-slow candidate 的 B_R=1+V E b_q²=oχ（ROUND22），则 Σ_q≤2(V E b_q² + E s_q²/V)=oχ，后两项皆 o(1)。矛盾。因此 strict clamped restoring 下，**最小量级 conditional entropy Ωχ 的反馈不能由 q-only current 供给**；必须 other-low channels 真实 work，或 barD/χ 无界（超出 minimal conditional entropy）。

**2.** 对 q-only signed assumption 和 Σ_q=oχ，即使 barD≫χ，若 Σ_q(1+barD)/χ²→0，令 x=Σ_q/χ→0，y=(1+barD)/χ；取 T=max(T0,Cκ^-1 log(1+y))，第一项<c/4 且 T sqrt x→0（当 xy→0，有 log(1+y)≤log(1+1/x) eventually）；最后项也 o(1)。因此该假设要求
  **Σ_q(1+barD)=Ω(χ²)**.
这里 “q-only” 要在所选 finite T_R sequence 的其他 low signed work o√S，不能从 marginal q current zero 自行假定。若不是 q-only，(4) 则是 necessary actual other-low work。

**3.** 原实际 full EPR 已证 Σ<4.207788 V，ROUND26 barD≤C_H Σ_lag/2≤C V。若 actual Σ_q=O(1)、χ∼R^(2−η)、η<1/2，则 q label term≤C sqrt V/χ=o1；取 T∼logR 使第一项小，q contribution≤C logR/sqrtχ=o1。因此若 strict clamped restoring 的 actual regular critical family 存在，就 **必须有 actual other-low signed Poisson current work of order sqrt S**；q-only 不可能，即使 conditional entropy 是 extensive。等价 q-only 必须 Σ_q≥c χ²/V≈R^(1−2η)，与 bounded q EPR 不兼容。这是对临界微观反馈机制的真正强必要条件，未测真 Σ_q population 上界及 other-low signed work；不把有限 nominal D_force 当作 population O(1) 证明。全低背景仍可能支撑临界，故 Gate 1 OPEN，未证不存在临界点。

## 2/3. 无 uniform exponential quadratic latent 假设的原 frozen noisy movie mixing 幂律必要界

ROUND25 I_A≤Cε^8δ², I_B≤Cε^6δ² 要求 actual normalized latent uniformly exp quadratic。现在仅假设 true regular candidate normalized per-mode all fixed p moments（ROUND16 的明确候选条件），η>0, ε_R∼R^(−η/2)，维数固定 5×6；可完全消除 exp quadratic 前提，允许任意小幂损失。绝不将本轮 Q exp tail 自动当成 normalized soft-mode exp moment。

设 original true latent movie U，P,Q latent forward/reversal；实际 projected Markov full mixing δ_R(h). 取 ν>0 任意且 ν<η/2，M_R=R^ν；事件 E_R: 每一帧 normalized latent norm≤M_R。此事件严格 frame reversal & spatial symmetry invariant；P,Q tail mass p_R 相等，且由真实 moments，p_R 与 tail 所有固定 moments 都是 O(R^(−N)) for arbitrary fixed N。分条件中央/尾的 noisy output，两混合权重相同；KL convexity：
  I_C≤(1−p_R) D(P_c^Y||Q_c^Y)+p_R D(P_t^Y||Q_t^Y).
后项 Gaussian transport ≤C ε_R² E[||U||²1_tail]，superpolynomial small，无需分布尾部 likelihood 直接放缩。

中央 conditional law 注意 **不再保证原 stationarity 的逐帧 covariance**（conditioning 改 law），故其 degree1,2 与 A3 的 time-odd terms 不能直接全部设0；但与原真实 moments 的差仅 tail O(R^−N)，所以那些 coefficient norm 任意小幂。对 central analytic likelihood，write
  L_c(z;y)=(1−p_R)^−1 E∏_j 1_{||U_j||≤M_R}
                               exp[z y_j·U_j−z²||U_j||²/2].
在复圆 |z|=1/M_R，每个 factor 的 modulus≤exp(||y_j||+.5)，Gaussian L² uniformly integrable。Markov telescope 与 ROUND25 一样（indicator 也为单帧函数），与同一边际因子 independent product 的差≤C δ_R(h) exp(C||y||)，后者 independent product 帧反转不变，即便除以共同 1−p_R。反转差 Δ_c(z) 的 supremum Gaussian L²≤C δ_R(h)。中央 actual charge symmetry 保证 mean0；Jensen 给 Q_c^Y/φ≥exp(−ε² E_c||U||²/2)≥c>0。Hermite low coefficients k<d_C （A d=4, B d=3）从原 exact symmetry 零加 tail 小量。解析 Cauchy 在 |ε|M_R<.5 取 degree≥d remainder：
  ||Δ_c(ε)||₂ ≤ C δ_R(h)(ε M_R)^d + O(R^(−N)).
D≤χ²_divergence，加上 tail bound，得对任意固定 ν∈(0,η/2)、N：
  **I_A≤ C δ_R(h)² R^(−4η+8ν)+C_N R^(−N),**
  **I_B≤ C δ_R(h)² R^(−3η+6ν)+C_N R^(−N).**
如果真实 δ_R(.004R²)=O(R^−ζ)、I_C∼R^−θ_C，任意 ν→0 ⇒ **仍严格必要 θ_C≥d_Cη+2ζ**。同样非零多项式 I_C≥cR^−θ 要求 δ_R(h)≥cν R^{−(θ−dη)/2−dν}。因此 original independent clock obstruction 不依赖强 exp-quadratic 假设，只需明确的 finite moments；没有把 weaker power loss 忽略掉。

反向 lower：对真实 degree-d Hermite component H_α(Y) 考察其 forward/reversal expectation difference 恰为 ε^d Δ moment（Gaussian noise identity），其两边第二矩由 uniform true normalized 2d moments 有界。不需要 exp moments，由 Hellinger-Cauchy 得 I_C≥c ε^{2d}|Δα|²。因 B true cubic possible、A quartic first，若 actual B cubic tensor squared b3² ≫ R^{8ν} ε² δ_A(h)²（任一固定小 ν 的 strict polynomial margin），且 leading term polynomial，结合上述 A upper 可认证原排序。此处可用 camera-specific L² mixing δ_A: 定义在 P_h 的 domain 限制最后一帧各 centered latent camera function；上 telescope 的每一步仅使用这个 restriction，reverse law 等价正序反排序 y（independent product symmetric），故无需把 δ_A 当成 backward 混合率。实际 b3_R(h) 原 fixed lag sign/size 尚未证。ROUND27 charge-resolved channel 与 pair-power J² 竞争仍必须对真实 leading 系数做独立验证，不能从上界直接推出 θ_A−θ_B。

**结论：Gate D 三关仍 OPEN。** 本轮强化 actual moment and nonclamped feedback 必要机制，证明固定 Fourier q-only 低 current 在明确真实 minimal entropy/slow conditions 下不可能支撑 clamped restoring cancellation；仍需真实 other-low signed transfer 或直接证明 clamped reaction softens。原同临界族排序与 Jp、独立 z 仍未经证实。