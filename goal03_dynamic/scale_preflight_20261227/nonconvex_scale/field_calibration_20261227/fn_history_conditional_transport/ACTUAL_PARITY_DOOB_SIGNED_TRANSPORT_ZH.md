# 实际条件第三模输运：奇偶 Doob 共轭、梯度边界及 signed transport 替代

2026-12-28。继 root ACTUAL_CONDITIONAL_CAMERA_TRANSPORT_ZH.md。原 true stationary Galerkin、固定 physical drive、原 A/B 五帧共用 noisy B=(a,b) 历史不变。无物理积分、无确认集。不证明 Gate D。

## 1. Doob bridge 的真实物理奇偶关系（不是裸 v）

实际 b_σ=b0+σ b1, σ=±1, R_* b_+=b_−, ρ_σ 对应真实 steady。ρ_s=(ρ_++ρ_−)/2, d=(ρ_+−ρ_−)/(2ρ_s), w=1−d>0；E=b0−∇logρ_s=−P_grad^(ρ_s)(d b1)，由实际 stationary total flux V_s=P_sol(d b1) 得出。R 是原场反号×πx 平移，A 全模与 shared B detector R 恒等，C detector whitening 后 ΠR=Π。

给定完全相同的 B 读数 y。设 h_+(t,x)=actual forward+ future-likelihood，h_-(t,x)=actual REVERSE− future-likelihood（由 stationary reverse− diffusion 生成）。它们为实际 backward equation 解，含每帧同一个 Gaussian K_j(x); future terminal h_+(T)=h_-(T)=1（最后观测因子在 T^− 的共同 jump 另按同样 K_T 计）。实际 reverse+ 经 R 共轭恰为 reverse− with same y；因此条件 visible C law 保持不变。此不是随意改驱动或观测：R 是原真实 law symmetry。

forward+ 和 reflected reverse+ 条件漂移
 b_y^+=b0+b1+2∇log h_+,
 b_y^{-,ref}=2∇logρ_-−b0+b1+2∇log h_-.
同一 x 上差
 **b_y^+−b_y^{-,ref}=2E+2∇log(h_+/(w h_-)).**
Pure odd physical b1 直接取消；独立 gradient asymmetry ∇d/(1−d) 移至 h gauge，而非被遗漏。初态 density 分别 proportional to ρ_s(1+d)K_0 h_+(0+) 和 ρ_s K_0 w h_-(0+)（反射后）。若 d≡0，则 E=0，b_-=b_+†，故相同 h、相同 initial laws、相同 projected conditioned c histories。可以取 X^-_0=R X^+_0 和 dW^-=R dW^+ 在原未反射坐标，反射后共用 Brownian；ΠR=Π 保留完全相同低噪声。**条件 W2²=0 exact**，即使 hidden pure odd actual current 很强。通常同噪声直接耦合两原过程未必抓住此 cancellation。

若纯 gradient p-only drive 使 b_+ gradient reversible，则原 forward/reverse+ 相同，另一种 identity coupling 直接为0；上述 reflected coupling 在全隐藏态需匹配非同初态，不能声称同一种 pathwise coupling 同时自动控制两种零点。两个零点的实际可见 signed law 精确相同，不蕴含选择的隐藏 path coupling 的绝对漂移差平方小。

## 2. 非奇异 gauge 方程及其仍欠的费用

记 ˜h_-=w h_-；由 w L_-^{†ρ_-} (u/w)=L_-^{*ρ_s}u（测度相对权共轭）得 ˜h_- 服从真实 adjoint with ρ_s 的反向传播、终止 w。L0=Δ+b0∇，B=b1∇，
 L_+−L_-^{*ρ_s} = L0−L0*+B+B*
 = 2E·∇ + c0, c0=div_ρs E − L0* d,
其中 B+B*=−div_ρs b1=B*1=−L0*d 由真 odd stationary equation。令 η=log h_+−log ˜h_-，每个 gap 真实 PDE:
 ∂t η + L_+η +(∇log h_+ +∇log ˜h_-)·∇η
             +2E·∇log ˜h_-+c0=0,
 terminal η(T)=−log(1−d).
每个 B 更新两 h 同乘 K_j，˜h 也同乘，η 精确连续、各 projected gradient 无 jump（单独 h 的 c-direction jump 也为0，因为 K_j 仅依赖 B）。此为实际条件 steering equation，无裸 v shortcut。若 d=0，E,c0,terminal η 都零，复证 pure odd cancellation。若隐藏态 d 饱和，其 log terminal 可大，不能把 gauge 变换当成全域 small perturbation。

进一步，forward raw sign future h_σ^+=p+σ q（所有 B multiplier R-even），p R-even、q R-odd，∂_gap q=L0 q+B p（按 backward remaining time 正向参数），q terminal0。任意 R-even visible initial test F：
 ∫ρ_s (1+d)(p+q)K_0 F = ∫ρ_s (p+d q) K_0 F.
所以 actual visible initial conditional density 的 endpoint d 不会单独出现，必须经过 q（真实 B forcing）。forward/reverse 的完整 B 与 C0 signed difference 也可直接用 raw source telescope 对 K_0 F×其余 B factors，是真 d×B。再减去 B marginal signed term 才是第三模 conditional discrepancy。这得到真实初态**有号观测边缘**的混合结构，不自动给初态 conditional W2² 的平方率。对 c 后续任意时点同理用原产品观测核。η 条件漂移差若要给同步 coupling 费用，需要第二项的真实投影、桥路径差导致的 b mismatch 与初态付价；现有 d×B signed integral 不蕴含绝对 L² coupled drift 上界。

注意同一个正放 bridge 的反时间 drift 是 v 的条件修正：若当前 density ∝ρ h_past h_future，则 half difference v+∇log(h_future/h_past)。但它对应 y 的反序，不是 root P|B=y 与 Q|B=y 两边同一 y。不能偷换条件 data。

## 3. Strict concrete counterexample to inferring W2² quadratic rate from signed smallness

此为 stationary mathematical movie example，不是 actual M1 counterexample、无物理采集。令 shared B latent constant，独立 Gaussian B 噪声不改变条件。第三模 5 frame complex latent histories
 z_j^(σ,θ)=exp(i(θ+σ 2πj/3)), j=0,...,4,
 θ uniform, orientation fixed σ=±1 chosen with weights (1+ε)/2,(1−ε)/2; 随时间平移仅改变 uniformly distributed θ，故真 discrete stationary，global U(1) invariance。反序交换两 arm，latent F/R law 权重反转。可令 ε=Jp，使 simultaneous sign flip even。两个 history circles 的最小欧氏平方距离
 min_θ,θ' Σ_j |z_j^+(θ)−z_j^−(θ')|²
 =10−2|Σ_j e^(4πij/3)|=8.
每个 arm 公共质量可原样耦合，剩余不匹配质量 |ε| 必须跨 circle，且固定最优 phase translation 保持 θ uniform。因此 **W2²=8|ε| exact**（按此单位 whitening）。而 latent KL=ε log[(1+ε)/(1−ε)]=O(ε²); independent Gaussian C detector 只降低 KL。真实 stationary/translation movie 与 drive-even signal 可以有平方信息却只有一次 Wasserstein cost，故仅从 signed d×B theorem 推 required W2²=O((Jp)²) 不合法。这不证明真实相互作用族存在该 obstruction，只证明在 general smoothing/selection 结构下必须另付 conditional transport regularity（如平滑正密度与可控 transport PDE）。连续高维 true latent laws 也可能缺乏 R-uniform such regularity。

## 4. Signed weighted conditional Gaussian transport 替代

对任意真实条件 latent coupling π_b（不需最优），δ=Z+−Z−, Z_t=Z−+tδ, φ 为共同 C Gaussian kernel。定义有号 vector density
 J_b(y)=∫_0^1 E_{π_b}[δ φ(y−Z_t)]dt.
由 derivative φ(y−Z_t)=−δ·∇φ, conditional endpoint density difference
 D_b(y)=p_b(y)−q_b(y)=−div J_b(y).
尤其 D_b 线性在净有号运输，先求条件平均再平方。Exact conditional Jeffreys:
 KL(p_b||q_b)+KL(q_b||p_b)
 =∫_0^1∫ [div J_b(y)]²/[(1−s)q_b(y)+s p_b(y)] dy ds.
由 log ratio fundamental calculus + Tonelli nonnegative，严格无需 W2 或 uniform density denominator 假设；若费用 ∞ 则不许小界。此为充分上端付款接口，不是自带临界 rate。上例 rare moved fraction ε 可以使 signed numerator O(ε)，平方费用 O(ε²)，而 W2²线性；故必须保留 averaging。任何额外 comparator 需真实支付，不得将 conditional likelihood 平滑直接等同于 relative denominator。

对应 whole joint noisy direction densities P,Q，m=(P+Q)/2,D=(P−Q)/2,u=D/m,u_B=D_B/m_B. Exact conditional signed difference and posterior increment:
 p(c|b)−q(c|b)=2 m(c|b)(u(b,c)−u_B(b))/(1−u_B(b)²),
 H_A−H_B(common ab)=∫ (D−u_B m)²/m.
后一个公式是精确 actual centered conditional direction numerator，可避免把 B 的罕见概率单独除掉。它允许对真实 product Gaussian kernels 用已证 raw d×B telescope，再做 common ab signed marginal subtraction。要给 KL 全 bound 尚需 Jeffreys weighted denominator 费用；不能直接以 H_inc 代替 KL。对临界 pJ 的 sufficient proof 需要这个**中心化全条件 signed source**在上述相对 norm 中的统一界，或严格的 conditional transport regularity +实际耦合漂移费用。没有它，不可从当前 pure-odd cancellation 或单个三角/功率 witness推出 K_*²/(1+B*)=ξ^{o(1)}。无任何新物理积分；Gate D NOT PASS。

## 5. 更安全的 signed partial-Gaussian transport：原始 KL 的直接平方费用

Root/Dreamer 提议数学分解同一个原 C 独立 Gaussian N=N_α+N_(1−α)，固定 0<α<1，两个 independent covariance α I,(1−α)I。最终原 detector law 完全相同，没有增加测量或改噪声。B 的条件 law 与噪声不改。对固定 b 定义 partially smoothed endpoints p̃_b=μ_b^+*φ_α、q̃_b=μ_b^-*φ_α；m̄_b=(p̃_b+q̃_b)/2。任意 distributional vector flux j_b 满足 div j_b=p̃_b−q̃_b，定义 E_b=∫ |j_b|²/m̄_b (若非有限则无有效上端)。

设线性 interpolation m_s=(1−s)q̃+s p̃，有 m_s≥2 min(s,1−s)m̄。避免未重参的 action 在端点对数发散：取 s(t)=2t² (0≤t≤1/2)，s(t)=1−2(1−t)² (其他 t)。m_{s(t)} 与 flux −s'(t) j 满足 continuity equation，且 (s')²/[2 min(s,1−s)]=4 a.e.。所以 Benamou–Brenier action
 ∫_0^1∫ |s'(t)j|²/m_{s(t)} ≤4 E_b,
 W2²(p̃_b,q̃_b)≤4 E_b.
用于 endpoints 具有 finite second moments，j distributional divergence 与 E_b finite 的情形；实际 finite R Gaussian mixture endpoints 有矩，flux E finite 时 ∫|j| finite by Cauchy，弱 continuity curve 合法。没有非退化 hidden diffusion/Doob coupling regularity requirement；∞ 仍是合法失败上端。

最后独立残余 detector covariance (1−α)I 的 Gaussian shift joint convexity 给
 **KL(P(C|b)||Q(C|b)) ≤ [2/(1−α)] E_b.**
因此 original complete I_A≤I_ab +[2/(1−α)] E_{P_B} E_b，直接 KL 而不是仅 posterior/Hellinger；同样 reverse。此前 unconditional C transport 或 partially smoothed B 替代都不合法。此 bound 是新较稳健 sufficient interface: source flux signed 平方价格在固定小 C 维度，不用将整个 hidden coupling displacement 取平方平均。它仍必须 actual constructed flux 和条件相对范数付价。

Explicit candidate using ANY true latent conditional coupling: j_b(y)=−∫_0^1 E_{π_b}[δ φ_α(y−Z_t)]dt, δ=Z+−Z−,Z_t=(1−t)Z−+t Z+。Exact divergence p̃−q̃. Sign convention consistent with continuity −s'j. If wanted minimal norm one can solve distributional weighted Poisson −div(m̄∇ψ)=p̃−q̃ and set j=−m̄∇ψ; finite solution or bound requires actual conditional weighted inverse, not assumed.

### ε-sparse stationary fixture: signed flux really quadratic

In §3 exact two orbit fixture, match shared arm weights identically, remaining |ε| mass transported by optimal phase shift, ||δ||²=8. Equal midpoint m̄=(p̃_arm+q̃_arm)/2 independent ε. Gaussian identity
 φ_α(y−Z_t)=φ_α(y−Z−)^(1−t) φ_α(y−Z+)^t exp[t(1−t)||δ||²/(2α)]
 ≤e^(||δ||²/(8α))[(1−t)φ_α(y−Z−)+tφ_α(y−Z+)].
On moved arm conditional coupling, integrate t and endpoints: |j_move(y)|≤√8 e^(1/α) m̄(y). Common arm flux identically zero, so j=|ε| j_move (sign/orientation as ordered) and
 **E_b≤8 ε² e^(2/α).**
Hence same original full C detector KL ≤16 ε² e^(2/α)/(1−α), correct quadratic order (constants conservative). In contrast raw unsmoothed latent W2²=8|ε|, strictly weaker. This counterexample validates signed alternative but no assertion actual interacting model has such sparse decomposition.

The remaining actual task is to control this partially smoothed C flux/weighted inverse conditioned on noisy B, exploiting true raw d×B and parity-centered conditional source. The bound does not itself prove E_b is (p_R J_R)² times subpower, nor B common I_ab. Original Gate D stays open.

Verification note: the two-orbit fixture may be made continuously stationary by C_t=exp(i(θ+σ 2π t/(3h))) for real t, θ uniform; its five observations at t=jh are exactly the same. This is only a deterministic stationary process benchmark, not an M1 diffusion. Set ε=pJ with |ε|<1; under simultaneous (p,J) sign flip the A law is unchanged, and either p=0 or J=0 gives exact reversible mixture. Thus the transport overprice persists even with these exact two-zero/drive-even symmetries. Time reversal on [0,4h] changes σ and shifts θ, preserving the uniform measure. W2 matched-mass claim is exact in real Euclidean complex convention: any coupling transports at least |ε| arm mismatch (marginal mass difference), two circles' min distance²=8, and common-arm identity plus fixed optimal phase rotation on mismatch attains lower bound. This tests the desired logical implication, not actual physical exponent.
