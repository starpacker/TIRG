# 夜间并行轮 21：原临界高复合反馈须为可预测的初态信息；冻结相机的单帧预测 TV 与条件噪声判据

**Gate D OPEN。** 这轮不再把 deterministic mean Schur margin 误当真实 low history response：利用真实全态 tangent 上界，严格把临界所需高复合关联分解为已编码初态与 fresh noise两部分，并在对数窗口内去掉高壳旧 seed 的直接影响。第二关把 ROUND20 的全系统 L² mixing 界进一步推进为只需**相机自身被真实全态预测的单帧条件 TV/MI**，不依赖全系统是否另有慢模。零物理积分、协议不变。

## Gate 1 — 真 stationary critical feedback covariance 的 fresh-innovation 贡献是 o(S)

Let original real stationary M1, V=R³, t0=.234 and G_metric=I−.24K. 826822c common adjoint metric (all retained modes, including low-negative mass) gives for true full tangent U(t,r)
```
||U(t,r)||op ≤ (.76)^−1/2 exp(t0(t−r)).
```
Indeed F_s(k)≥−t0 in the full band, and retained potential damping nonpositive in energy; no assumption of uniform true exponential mixing. For any differentiable scalar F with actual finite Eρ||∇F||², conditional on actual X0 the future independent Brownian noise is Gaussian. Gaussian Poincare and exact tangent derivative of F(X_T), integrated over **original stationary X0**:
```
E Var(F(X_T)|X0)
 ≤ (2/V)∫_0^T E||U(T,r)* ∇F(X_T)||² dr
 ≤ [(exp(2t0 T)−1)/(.76 t0 V)] Eρ||∇F||² .
```
This is actual finite-window conditional variance, not a Gaussian approximation to ρ. The gradient formula follows using finite-R differentiable diffusion, pointwise global tangent bound and polynomial/gradient-moment localization; Gaussian Poincare applies given initial state and averaging restores actual stationary moments. It agrees with the exact stationary prediction variance identity.

Use ROUND16 explicit regular slow candidate with standard static spectrum S=Var q≈R^(-1−η), χ=VS→∞, normalized higher moments per mode, η∈(−1,2), J=R^α with α<min(1/2,(1+η)/(3+3η/2)); low L=P_{0<|k|≤J}X and H remaining. Its required hidden source
```
F=H_rem = H_hi+H_cross
 = a||DH||²−m||H||²/6−∫H³/18−∫L H²/6.
Cov(q,F)≥(.098−o(1)) S.
```
The new observation is the actual gradient norm of this scalar is uniformly bounded in L². Indeed ||L||₄≤C J^(.75)||L||₂, its fixed probability moments from candidate spectrum scale ≤C R^(-(1+η)/2) J^(1.25+.5η)=o(1) in stated α range. Hence H=X−q−L has uniformly bounded L⁴ moment (using actual X L4 tails) without assuming uniform L4 norms of spherical sharp multiplier. Gradient of H_hi is 2aKH−mH/3−P_H H²/6, and gradient of H_cross is −P_L H²/6−P_H(L H)/3. All bounded in true averaged L² by uniform fourth spatial moments. Similarly q gradient norm=1. The same result holds for each of H_hi/H_cross independently, or for unsplit H_m with no spectral assumption.

Set **physical** T_R=log χ/(4t0). Then fresh-innovation conditional variance averaged over true initial state of each q,F is at most O(S χ^(-1/2))=o(S). By stationary covariance decomposition:
```
Cov(q_T,F_T)=Cov(P_T q,P_T F)+E Cov(q_T,F_T | X0).
|E Cov(q_T,F_T|X0)| ≤ C S χ^(-1/2).
```
Thus **Cov(P_T q,P_T H_rem)≥(.098−o(1)) S**, with Var(P_T H_rem)≥(.009604−o(1)) S. Whichever of pure-high H_hi or cross H_cross paid the prior .049 branch, its predictive component also pays the same leading covariance. No assumption that true q autocorrelation is close to one on this growing logarithmic T is needed: stationary covariance and conditional variance bounds alone prove it. In particular the signed required hidden feedback at T cannot be attributed to independent *fresh-noise covariance* over this logarithmic physical window. Coupling two actual trajectories with same X0, independent entire future innovations, yields E|F_T^(1)−F_T^(2)|²=o(S). This is a statement about true actual innovation variance even when low and high fresh noises affect one another through the nonlinear path.

### At the same logarithmic time the highest shell prior state can be forgotten

Take top block P_{|k/R|≥.75}, high same-complement exact forward metric contraction κ_H=3.646153125 (826822c). On each actual path, keep actual other-low trajectory, same high Brownian noise, mathematically reset only initial top-high seed to zero in an auxiliary solution. No physical rerun. High initial discrepancy contracts in L² by C e^(-κ_H T)||X0||; difference in L4 bounded by C R^.75 times this (physical band Nikolskii). If actual χ=R^(p+o(1)), p=2−η, and p>.342, then at T_R above,
```
e^(−κ_H T_R)=o(sqrt S),     R^.75 e^(−κ_H T_R)=o(1).
```
(κ_H/(4t0)≈3.895, requiring p(3.895+.5)>1.5 and p·3.895>.75, compatible with conventional 3D critical p). Consequently true and reset high map scalar F at T differ by o(sqrt S) in probability-L²: cubic average difference bounded by actual plus reset L⁴ squares times L² difference, reset L4 via Nikolskii difference, gradient and mixed terms similar. For rigorous expectation use true higher fixed probability moments and contraction.

Therefore the required actual long-lived H_rem covariance is still in **initial-state predictive components** at a physical time when top-high seed alone has been forgotten along the actual complement. It must be transmitted via the other-low histories or the *systematic conditional* high mean along them, not saved as a direct ancient top-high fluctuation, nor as fresh innovation covariance. Do not conclude high Brownian noise independent given low histories: a label-dependent conditional mean bias can survive even when fresh noise variance given initial state is small. Importantly the full actual low path includes extensive intermediate waves. To exclude the criticality candidate one still needs upper on that predictable composite covariance, or actual entropy/tangent work bound (ROUND17/20). This is a more precise target than full-population finite-box force risk upper.

## Gate 2 — actual camera prediction total variation itself controls its own original five-frame KL

Let W_C(X) be one-frame latent camera vector in physical X units whitened by original detector, d=6 real coordinates; raw U_C=√R W_C. Original lag h_R=.004 R² (physical s). μ_C is true stationary law of W_C. Define actual *one-frame prediction* coefficient
```
b_C(h)= E_{X0∼ρ} TV( Law(W_C(X_h)|X0), μ_C).
```
This uses the actual full initial state, not a fictitious Markov camera projection. In true stationary full Markov system, conditional law of next camera latent given any camera history through preceding frame is a mixture of the full-state predictive laws. Convexity of TV gives
E TV(Law(W_j|W_0,...,W_(j−1)), μ_C)≤b_C(h).
Telescope sequential conditional laws replacing one conditional with μ_C; total variation of forward latent five-frame movie versus μ_C^5 ≤4 b_C(h). Same reverse (reordering product), hence
```
TV(P_latent,Q_latent)≤min(1,8 b_C(h)).
```
Equivalently via relative entropy chain and DPI, D(P_latent||μ_C^5)≤4 I(X0;W_C(X_h)) whenever the predictive MI is finite; Pinsker or direct averaged conditional Pinsker yields b_C≤sqrt(I_pred/2). No independence of actual projected past presumed.

Now maximal couple the two latent full vectors directly (not quantize): with prob≥1−TV they coincide. Uniform p>2 moments in physical units are from original radial moment bounds. Hölder on mismatch:
W2²(P_latent,Q_latent) ≤ C_p b_C(h)^(1−2/p).
Original detector same independent Gaussian covariance; joint convexity of Gaussian KL when forgetting arbitrary latent coupling:
```
I_C(h) ≤ (R/2) W2² ≤ C_p R b_C(h)^(1−2/p)
                 ≤ C'_p R [I_pred,C(h)]^((1−2/p)/2).
```
This is stronger than ROUND20 full-system L² operator/quantization bound when full mixing is slow due unrelated state variables. Here if original camera signal itself loses dependence on entire previous state then its observed arrow necessarily disappears, regardless of unobserved slow sectors. The result is an **actual frozen five-frame population upper** and requires only moment control (no conditional Gaussian latent assumptions).

### Refine at a genuine shrinking-signal scale by exact Hermite degree and predictive mixing

Suppose true standardized camera latent whole movie U^n_R has uniformly finite exp(c||U^n_R||²) for some c>0 (explicit extra candidate tail assumption), raw amplitude ε_R→0 (e.g. ε∼R^-η/2 if soft variance R^-1-η). The same camera predictive b_C is unchanged by a nonsingular rescaling of latent coordinates. Forward/reversed normalized movies have TV≤8 b_C. Under a maximal coupling, Gaussian likelihood ratios for complex ε within fixed small disk are
l_ε(y,x)=exp(ε y·x−ε²||x||²/2), ||l_ε(·,x)||_{L²(φ)}=exp(|ε|²||x||²/2).
Only mismatch probability O(b_C) contributes to the contrast. Minkowski/Cauchy and uniform exp moment imply analytic L² contrast norm sup_{|ε|≤r}≤C sqrt(b_C). The Hermite analytic expansion has first nonzero possible degree d_A=4 and d_B=3 by original charge/time symmetry (ROUND19; means and all second-order time-odd vanish, A no triad). Cauchy coefficient bounds (factor out ε^d) thus give for ε≤r/2
```
||p_ε/φ−q_ε/φ||₂ ≤ C sqrt(b_C) ε^d.
```
Jensen lower q_ε/φ≥exp(−ε² E||U^n_R||²/2), so true KL≤chi-square yields
```
I_A ≤ C b_A(h_R) ε_R^8,
I_B ≤ C b_B(h_R) ε_R^6.
```
This multiplies **true camera predictive decay** by the actual detector symmetry degree rather than treating them as alternatives. No weak-drive approximation. It is conditional on real uniform standardized exponential moments; the previous ordinary-moment/TV bound needs no such assumption.

Conversely let b3_R be norm of actual normalized B degree-3 time-odd tensor. A cubic Hermite witness of unit coefficient in that direction has forward/reverse mean contrast ε³ b3_R and variance bounded with uniform sixth moments. Symmetric reversal KL and triangular discrimination imply true I_B≥c ε^6 b3_R². Therefore a concrete strictly sufficient condition at **the original frozen detector** is
```
b3_R(h_R)^2 ≫ ε_R² b_A(h_R)  ⇒  I_A/I_B →0.
```
It is not enough to quote nonzero tiny-lag curl or generic-lag nonzero; b3_R here is real frozen lag cubic coefficient. Both b_A and b3_R remain unbounded only by unavailable actual population response. This gives a direct target comparing *B signed transfer* and *A predictive forgetting* on equal original detector budget.

## Gate 3 — 从原冻结相机幂律信息推得真正相机 predictive clock 条件

For true I_C(h_R)≥cR^-θ (finite exponent), ordinary moments bound forces
b_C(h_R)≥c' R^{−(θ+1)/(1−2/p)}
and I_pred,C(h_R)≥c'' R^{−2(θ+1)/(1−2/p)}.
With standardized shrinking-signal exp moment and degree upper, need stronger b_C(h_R)≥I_C/(C ε^{2d}). Thus each camera with claimed nonzero power law must retain at least polynomially small *actual predictive dependence on the previous full state*, not merely some unrelated full-system slow sector.

Suppose independent **actual** physical prediction clock for a camera has an exponential-tail bound b_C(h)≤C exp(−c h/T_C(R)) and T_C=R^{z_C+o(1)} (condition, not inferred). At frozen h_R=.004R² a polynomial arrow then necessarily T_C≳R²/log R, z_C≥2. If actual z_C<2 with such true forgetting envelope, camera KL decays superpolynomial regardless of symmetry degree. This is more directly observation-specific than ROUND20 full L² mixing time; no equality of T_C to scalar correlation/Abel clock is assumed. If true z≥2, still requires actual screen of raw attenuation vs J²/Jp and finite-gap cubic transfer. 

**Verdict:** true criticality/exclusion, original cross-scale IA<IB, and both positive physical exponents remain OPEN. Actual predicted high composite covariance, original camera predictive mixing/true signed cubic, and actual clock are now precise interlocking required population quantities. No physical protocol or detector changed.
