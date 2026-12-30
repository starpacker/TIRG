# 夜间并行轮 44：原实际连续低历史仍存在严格不可预测高反馈——固定低 cube 的因果 cut 代价为体积阶

**Gate D OPEN。** 0 新物理积分。ROUND43 给出的 subextensive causal-transfer tracking sufficient condition 现在被原真正模型严格排除（对固定物理比例低 cube）：即使给出低场整个连续历史，仍有每个低 Fourier 方向的正 hidden-force innovation，固定低体积比例求和即产生 Ω(V) path KL cut 代价。这是原真 interacting stochastic system 的无代理结论，不是证明 active irreversibility 或排除临界点。此前 naive 静态低场、无背景、subextensive tracking 三种捷径均不能再被误用。

## 1. 只平移未观测高轨迹，得到给定整个连续低历史的真实终端 score

有限 R 原 full stationary diffusion X，保留 Fourier P，b=−9KX+tX−P X³/18+aP|DX|²，V=R³。选低/高正交 split L,H，高方向 v∈H 为 start time s 的完整真实历史可测（包括 X_s），且 ||v||∞,||Dv||∞,||K v||∞ uniformly bounded。取 θ(s)=0, θ(t)=1。做数学路径平移
  X_u^ε=X_u+ε θ(u)v, s≤u≤t,
保持 s 之前不变。它**完全不改变任何时刻 low path**，且由于 v 在 s 已确定，映射可逆。移后 drift 对 Y 的额外项
  u_ε(Y)=b(Y−εθv)+εθ'v−b(Y).
真实 original trajectory 上 ||u_ε||²≤C ε²(1+Q+G), Q=∫X⁴, G=∫|DX|²≤sqrt Q. ROUND29 真 aggregate Q volume-speed exponential tail 给 fixed finite R、足够小 |ε| 的 localized/full finite-time likelihood 与 L^p moments。具体 Novikov 参数仅需 C V ε²∫(1+Q) small；这是有界方向的小平移，不是 polynomial drift shift 的无条件全局 Novikov。由 compact localization、stationary Q exponential integrability、BDG + exponential Taylor，(likelihood−1)/ε in L² 收敛到
  Z_v=sqrt(V/2) ∫_s^t (θ'v−θ Db(X_u)v)·dW_u.
例如 log-likelihood 的 martingale part O(ε) in any fixed L^p，quadratic-variation term O(ε²)，足够小 ε 时 fixed exponential moments 有界，Taylor remainder O(ε²) in L²。移后过程无爆炸（显式 bounded translation），Girsanov weak uniqueness follows original after inverse translation. 该证明不需要低/高 history 独立。

任何 bounded measurable test G of full low history (including before s), any smooth terminal test f:
  **E[G D_v f(X_t)]=E[G f(X_t) Z_v],**
因为同一个 G 在路径 shift 下严格不变。f=1 gives E[Z_v|low history]=0. f=b_j（polynomial）由真实 drift L² moments、bounded v derivative 与 dominated convergence 成立。历史可延至 −∞，通过 bounded cylinder approximation，同结论。也可额外给定 s 之前 entire full history，因为该部分同样被 shift 保持。

对于 deterministic real Fourier e∈H，用 ROUND42 ramp 可得高终端 score given **整个同时 low continuous path**，乃至 shift start 之前 full history：
  −s^{hist}_e=E[Z_e|X_t,low history, earlier full history],
  E|s^{hist}_e|²/V≤K_T(k)=[9k+1.285+(9k+1.315)coth((9k+1.315)T)]/2,
T=t−s, k=physical wave number squared. 此 score 为 conditional high density 的 weak IBP score，条件 Jensen 和 Cramer–Rao 足够，不额外假设 high law smooth tracking. 可再条件于 terminal high complement（shifted direction 之外），因 test 中该 complement 同样保持不变。For original stationary Fourier split, joint translation symmetry diagonalizes expected Fisher. 任意一个原 Fourier mode，即使给定其他所有 Fourier modes 的完整连续过去，仍有 terminal innovation variance ≥1/[V K_T(k)]。取 T→∞ 的 finite interval score bounds（或整个过去上 arbitrarily long terminal ramp）得 thermal floor 1/[V(1.30+9k)]. 给定某个临界 soft mode 的真实 S∼R^(−1−η) 若另证，便有 normalized floor order R^(−2+η). 不可把 perfect latent-state reconstruction 当作精确事实。

## 1. 真低力对高场的非零 bounded-gradient pairing：不假设局部 L6/L8

令 e_j 为任意规范 real low Fourier direction, |physical wavevector|≤.03 (含 q，或 sqrt2 cos/sin)。真 b_j=<e_j,b>，高方向的梯度
  F_j=P_H[−e_j X²/6−2a div(e_j D X)].
线性恢复项与 H 正交。选固定 real even nonnegative smooth multiplier S，support 在 ±.8 e_x 的半径 .19 球，S=1 on 半径 .175 球，0≤S≤1。它完全位于 original unit ball 内、outside low cube β≤.30，且有 uniform smooth convolution L∞→L∞ together with D,K（periodized inverse Fourier Schwartz kernel L1）。令
  f_j(x)=S[−e_j X²/6−2a div(e_j D X)](x)=S F_j(x).
目标 E∫ f_j clip_1(f_j)>c independent j,R；不能只凭 E||f||²>0，因为原 aggregate Q moments 不等于 local higher moments。以下 deterministic translation 小球法解决该问题。

选 real even nonnegative smooth bump A，support 为 ±.4 e_x radius .07 球，A=1 within radius .04，0≤A≤1。局域实 Fourier shift
  φ_{x,R}(y)=V^−1 Σ_p A(p/R) exp[i(p/R)·(y−x)].
Entire support retained original and outside cube β≤.30 (|p_x/R|>.33). Norm V||φ||₂²≤.003 eventual R, since continuum support volume 2*(4π/3)*.07³<.002874. ROUND42 actual stationary Fisher matrix ≤10.30 V I, hence for translations ±3φ:
  TV(law(X±3φ),law X)
     ≤ (3/2) sqrt[E(φ·s)²] ≤1.5 sqrt(10.30*.003)<.27. 
The first inequality integrates derivative of translated density in total variation, and uses exactly same stationary Fisher at every translation, via change of variables. No density tail assumptions beyond true Fisher.

Second derivative of f_j in X comes entirely from cubic drift term; active gradient part linear in X. Thus pointwise
  f_j(X+3φ;x)+f_j(X−3φ;x)−2f_j(X;x)=−3 S(e_j φ²)(x).
By evenness and Fourier convolution S(e_j φ²)(x)=e_j(x) C_{j,R}, where
  C_{j,R}=V^−2 Σ_{p,q} A(p/R) A(q/R) S(k_j+(p+q)/R)
for complex unit exponential k_j and same coefficient for real cos/sin. For |k_j|≤.03, p,q both in same positive or negative inner radius .04 ball, output within .11 of ±.8, inside S=1 (even entire support same-sided reaches .17<.175). All terms nonnegative. Each inner ball count/V>.00023 eventually (limit .00026808); hence **C_{j,R}≥2(.00023)^2>10^−7**, uniform j. For q identical formula k_j=0.

At spatial points |e_j(x)|≥.5 (at least half volume for each real direction, all volume for q), second difference magnitude >1.5×10^−7. Put r=3×10^−8. The three values f(X),f(X+3φ),f(X−3φ) cannot all have abs≤r (their second difference then ≤4r<1.5×10^−7). Using TV above, p=P(|f_j(X;x)|>r) obeys
  1≤3p+2*.27 ⇒ p>.15.
Since clip_1(z)=max(−1,min(1,z)), E f_j clip_1(f_j)≥.15 r² at each such point. Integrate over ≥half volume:
  **E∫ f_j clip_1(f_j)>6×10^−17=:c_* >0.**                          (1)
Numerical constants deliberately crude, purely geometric proof; no false claim practical magnitude. No stationary local L6/L8, no Gaussian or Wick identities, no use of actual mean m or assumed criticality. Can improve by sharper bump geometry/Fisher, but strict positivity is the needed step.

## 1/3. Continuous low history 的真正 hidden force innovation per mode and extensive cost

Define adapted high direction at start s=t−Δ:
  v_j=S[clip_1(f_j(X_s))].
By smooth multiplier, uniformly bounded sup, D,K norms, real and high. Symmetric S gives
  E <v_j,F_j(X_s)>=E∫ clip_1(f_j) f_j>c_*.
Need transfer to X_t without assuming conditioning slow. Direct actual SDE + true aggregate b²<32.217, n<4.189:
  E||X_t−X_s||²≤2Δ² E||b||²+4 n Δ.
For bounded v_j and Dv_j, |e_j|≤sqrt2, derivative difference exact:
  D_v b_j(X_t)−D_v b_j(X_s)
    =−<e_j v,X_t²−X_s²>/6+2a<e_j Dv,D(X_t−X_s)>.
Spatial Cauchy, actual z<7.71 and retained band gradient contraction imply absolute expectation ≤C sqrt Δ, uniform j,R. Choose fixed Δ>0 sufficiently small (C sqrt Δ≤c_*/2), independent R, no new physical sampling. Then
  E D_{v_j} b_j(X_t)≥c_*/2.
Use above simultaneous-low-history path translation on interval [s,t] with linear θ. Ito isometry and v_j bounded give
  E Z_{v_j}²≤ C_Δ V
(all components Db v included including low directions; ||Db v||²≤C(1+Q+G)). Thus for arbitrary original low history filtration F_t^L containing complete observed low path (up to arbitrarily far past), define g_j(t)=E[b_j(X_t)|F_t^L]. Because E[Z_v|F_t^L]=0,
  E[(b_j−g_j(t)) Z_{v_j}]
       = E D_v b_j(X_t)≥c_*/2.
Cauchy yields **V E|b_j−g_j(t)|² ≥ c_*²/(4 C_Δ)=c_f>0**.   (2)

This includes the q direction and EVERY real normalized low retained Fourier direction |k_j|≤.03 for the same c_f. It holds when the observed L filtration contains all low modes in the fixed cube and even arbitrary additional modes outside support S (as long as v_j remains unobserved). There is no independence assumption among residuals. For finite starting-time history need t≥Δ; entire infinite past no transient. It directly addresses original nonlinear hidden q-force: even the best predictor from the entire continuous low path has a genuine irreducible drift error at thermal scale, not just uncertainty from finite noisy movie.

For fixed cube β∈[.218,.30], number d_s of real directions inside radius .03 satisfies d_s/V→(4π/3)(.03)^3>.000113. Sum (2) (exact Euclidean squared residual sum):
  D_L^hist(t)=V E||b_L−E[b_L|F_t^L]||² ≥ c_f d_s.
Then ROUND43 exact cut entropy:
  **liminf_{R→∞} T_L(T)/V ≥ (c_f/4)(4π/3)(.03)^3 (T−Δ)_+ >0 for T>Δ.**       (3)
Also exact actual drift cap provides T_L(T)/V≤(32.217/4)T, so fixed-duration causal cut cost indeed Θ(V) (constants may tiny). This is a true all-large-R original path statement, any τ_R in original range, not a numerical estimate or new physical integration. If L shrinks to d=oV, same per-mode c_f lower holds but aggregate lower need not be extensive, and high uniform contraction was not proved there.

**Implications / limits.** ROUND43 conditional transport theorem remains valid, but the assumption T_L(T)=o(V) for fixed low cube is now ruled out. Thus cannot derive original high force tracking by merely discarding extensive causal feedback or calling most modes fast. Lower bound on KL does *not* imply a lower bound on mean force difference or W2, and is NOT itself an entropy production/time-reversal result. Indeed the cubic nonlinear interaction alone makes second difference nonzero even at a=0. This is an actual thermal information-transfer background, not Jp singular IR coefficient; do not count it as positive θ, detection resource or IA<IB. For original camera shared/all latent directions (finite low subset), (2) remains true even conditioning their entire noiseless history, so latent Markov closure cannot make instantaneous true full drift exactly known; this does not prove nonzero projected memory arrow, since equilibrium also has hidden prediction residual.

## Status

Gate 1 needs actual renormalized restoring or true exclusion; now have a rigorous extensive-history feedback floor, eliminating subextensive-cut shortcut as well as static-vanishing low background. A useful next proof must exploit signed residual/curl or actually absorb finite thermal feedback into redefined *mathematical comparison*, without altering original physics. Gate 2 same-family frozen five-frame total/extra KL and Gate 3 independent clock/J²/Jp/singular EPR remain OPEN. Zero new acquisitions, no Phase04, no changed acceptance.
