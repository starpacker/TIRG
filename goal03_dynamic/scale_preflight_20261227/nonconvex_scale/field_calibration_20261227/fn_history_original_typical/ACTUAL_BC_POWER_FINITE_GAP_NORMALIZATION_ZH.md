# 原 M1 的 b,c 双模功率方向：真实固定帧距、仪器归一与高壳奇源正确子
2026-12-28。用户指定的重点：原 M1 b,c 双模功率方向在冻结 h=.004 下是否能有号上包至 J_R p_R 同阶。只做数学、原 readout 不变，未新购物理积分或打开确认。b,c 为 A 的 K_b=18,K_c=45，B 中 b,d 经立方 x↔y 同一实际边缘（原各壳噪声相同）。下述量在两个相机严格共用。

## 1. 冻结 detector 的真实二维 covariance 和方向 witness
S_i=|X_i|²，P_i=E S_i，f_i=S_i−P_i。真实 circular detector Y_i=X_i+η_i（按原 gain 还原），E|η_i|²=ν_i，独立 across modes/frames and latent。实际 noisy centered powers u_i=|Y_i|²−(P_i+ν_i)。条件均值 f_i，真实 covariance
  Σ_Y=Σ_X+diag(2ν_b P_b+ν_b², 2ν_c P_c+ν_c²),
  Σ_X=E f fᵀ.
对不同帧任意 b,c moment cross C_ij(h)=E[f_i(X0) f_j(Xh)] 是原 noisy u_i,u_j 的同一 moment。方向 F_bc(h)=C_bc(h)−C_cb(h) 无 detector bias；真实 fixed h，无 h→0。定义 observed-whitened transfer A_Y(h)=Σ_Y^-1/2 C(h) Σ_Y^-1/2；它是 contraction (two-time joint L² Cauchy), 并且
  (A_Y−A_Yᵀ)_12=F_bc(h)/√detΣ_Y
（选 orientation b,c）。原 matched noise ratios ν_i/P_i>0 若只有次幂变化且真实 relative power fourth moments ≤次幂，则 Σ_Y normalized by diag P_i 的 eigenvalues 上下仅次幂，不需要 latent power correlation 非退化。低信号 noise→0 极限不可沿用。

与 actual latent Mori–Zwanzig precise projection result 对照：Σ_X positive definite at finite R（真实 density full support），R_X(h)=Σ_X^-1/2 C(h) Σ_X^-1/2. M=Σ_Y^-1/2 Σ_X^1/2，actual A_Y=M R_X Mᵀ. 因 M Mᵀ≤I, 2D skew transforms exact by det M. 因而最终归一费 F_bc/√detΣ_Y = determinant(M)·(R_X−R_Xᵀ)_12，若 latent whitening ill-conditioned 不要漏乘回 det M；直接把 latent covariance condition number 当 observed critical exponent 是错误。该关系不自动付 Mori memory，保留真实 signed transfer。

## 2. 原 b,c curvature 是一个特殊 geometry 事实，不可推广到所有 R 的固定 h
真实 steady generator second right-derivative（先前 actual curl identity），
 F_bc''(0+)=8g(K_c−K_b) Re E[X_b X_(c−b) bar X_c + 1_{b+c∈W_R} X_b X_c bar X_(b+c)]
  (原 b=(1,1,0),c=(1,2,0) 取共轭等价 orientation)。
R3 截断 b+c=(2,3,0) outside，故仅 SH 三角 by x↔y。原实际 certified SH 严格负，F_bc'' negative and abs≥.000222700411。R≥4 额外 (2,3) low relative wave number triad 真实存在；不允许把 R3 单三角简化沿用。以上仅 curvature not actual h; unknown F'(0), finite-time signed remainder and scaled time window. 用户指定 h=.004，不以小 h 代替它。新的 signed memory exact kernel (separate report) is correct way to retain actual propagation.

## 3. 高壳主动 odd forcing 的实际 finite-time corrected power identity
固定 k=b or c，R large enough |k|<ηR; high H fixed fractional shell. E_k=½Σ_{p,q∈H,p+q=k}XpXq，T_k=(φ_H P_Hφ³)_k；U_HH,k=Σ_{pq∈H,p+q=k}(−9p·q)XpXq。原 actual parity Lσ=L0+σ B, B includes fixed g. For k≠0
 L0 E_k=−U_HH,k−(2r+K_k)E_k−(u/6)T_k,
 Γ(X_k,E_k)=0.
设真实数学奇功率正确子 H_k=2g Re(bar X_k E_k) (not physical voltage/power readout). Bare HH source B_HH S_k =2g Re(bar X_k U_HH,k). 联合两式:
 **B_HH S_k=−L0 H_k+2g Re[E_k L0 bar X_k−bar X_k((2r+K_k)E_k+(u/6)T_k)].**
H_k under spin parity flips sign, S_k even. Define Z^σ_k=S_k+σ H_k as mathematical corrected power, then exact actual
 Lσ Z^σ_k = L0 S_k + σ [B_rest S_k + 2g Re(E_k L0 bar X_k−bar X_k((2r+K_k)E_k+uT_k/6))] + B H_k.
Corrector moves explicit HH active quadratic source in odd power drift into a time derivative and exact thermal/quartic/high-to-low residual. No path approximation, no assumed stationary gaussian, no dropping physical mass. At all finite h, for true directional antisym ⟨U P_h^σ V−V P_h^σ U⟩_σ (constants cancel) bilinear identity:
 F^σ(S_b,S_c)=F^σ(Z_b,Z_c)−σ F^σ(H_b,Z_c)−σ F^σ(Z_b,H_c)+F^σ(H_b,H_c).
True original S stays the readout; odd/even corrector channels remain in actual F. This supplies a concrete way to reorganize large high-high forcing in the **b,c** finite-time Mori source without calling it noise or dropping it. g² feedback B H_k is even; does not independently establish J² or Jp. Need show current coupling of H_k has physical p×J size, residual signed Mori memory uniformly small, and genuine actual high thermal correlated terms. Current actual bracket positive O(1) is not smallness of H_k nor a justification for discarding corrector.

## 4. Exact target for critical family
For original h, observable normalized F_bc requires |F_bc(h)|/√detΣ_Y≲|p_R J_R| ξ^{o(1)} to exclude this power direction stronger than Jp; if using single contrast variance rather than determinant, require corresponding true normalized second moment (including independent detector noise). True memory theorem supplies signed A skew and integrated K(t)skew on latent power span; corrector decomposition gives physical source candidates. Neither detector normalization nor finite-time reorganization proves that target. Independent p_R and J_R must remain physical calibration, not fit from this witness. No new integration, Gate D NOT PASS.
