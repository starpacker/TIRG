# 真 passive odd 低探针的非高斯 Rayleigh 数值上界与固定 h 有号 Ritz 提取

本补充仅数学、不新增积分。原 R3 被动基点 r=u=D=1,H=0, 123 retained real orthonormal Fourier modes, K_k=9|k|²；原相机 b,c、h=.004。不使用原主动 steady density 的矩，不把独立 active calibrated r/H branch 当作 passive moment。R4/5 真实无场 passive 同式适用其实际参数，未恢复到独立严格 low moments。

## 1. 档案审计和无采样真实被动数值

已检查 restored recovery_archives/phase_shared 与 collab/TIRG_Phase03_mixing 的 density_history_filter/moments.json、density_tri_sharp/static.json 等路径；它们的 g4 density radius 和 moments 是原 **主动**稳态证明，不是 passive Gibbs。独立 calibrated PROTOCOL_ZH.md 的 r,H 由 active static matching 获得，原样本同为 active。现有 fn_field_passive_low_calibration/ACTUAL_PASSIVE_CALIBRATION_GAP_POWER_PROPAGATION_ZH.md 给真实 passive covariance/Schur 的严格恒等式，未提供本次所需 b,c,d 三角混合矩数值。先前 calibrated passive density comparator（R3–5）有严格参考比界，但当前本地恢复只含部分数学文档，并没有该 probe Gram/held quadrature 证书；不能以记忆中的近似数填充。如下直接使用实际 quartic 权重的严格 bound，不需要任何旧矩。

令 S_i=|X_i|²，Z=||X||²，G=∇U，其中 U=(K+r) quadratic/2+u∫φ⁴/24；D=1。零模 IBP E X0 G0=1、E G0²=E Hess_00 U=r+u EZ/2，故

 E X0² ≥ [r+u EZ/2]^-1.

对 r>0, BL 给 EZ ≤ Σ_{|p|≤R} 1/(K_p+r)，在 R3 r=u=1，精确 rational sum 在 ACTUAL_R3_RAYLEIGH_BOUND.json。于是 odd neutral/Q_bc gap λ≤1/E X0²≤3.0838976912 (outward), hλ≤.0123355908。无假设实际零模为 Gaussian。对 r<0 用下文 same radial bound n=0，不能使用 BL global positive r。

对 distinct up-to-sign triad i,j,k，令 W=S_j S_k，和 q_i=(cos,sin), S_i=|q_i|²/2。实际 Gibbs weighted IBP：

 E[W q_i·G_i]=2 E W,
 E[W |G_i|²]=E[W tr Hess_ii U]=E[W(2(K_i+r)+u Z)].

W independent of q_i, Hess trace follows cos²+sin²=2 for normalized real basis. Weighted Cauchy yields

 **E(W S_i) ≥ E W / [K_i+r+(u/2) E(W Z)/E W]**.

Denominator strictly positive from Fisher identity; no global convexity needed. Since W degree4 homogeneous, exact all-coordinate Gibbs IBP E[W X·G]=(N+4) EW. K≥0 and quartic ∫φ⁴≥Z², hence

 (u/6) E[W Z²]+r E[W Z] ≤(N+4) EW,
 E[W Z]/EW ≤ x_4 = (3/u)(sqrt(r²+2u(N+4)/3)−r).

Works for any r∈R, u>0, H=0. For W=1 use x_0 with N replacing N+4. All W positive expectation by full support. Thus true complex triangle F=X_iX_jX_k (i+j+k=0) has Rayleigh

 **E(F,F)/||F||² = [E(S_j S_k)+E(S_iS_k)+E(S_iS_j)]/E(S_iS_jS_k)
 ≤ K_i+K_j+K_k+3r+3u x_4/2.**

Complex ratio is convex combination real/imag respective quotients, so at least one real odd probe satisfies same upper (for H0 sign parity real means 0). This is an upper on minimum odd eigenvalue/relevant trial Rayleigh, *not* upper on all eigenvalues reached by the true source. For R3 b=(1,1,0), c=(1,2,0), d=b−c=(0,−1,0), K sum72; x_4<24.766886754, quotient<112.150330131, h quotient<.448601320524. The retained low channel d+=b+c outside R3, present R4+; same bound Ksum180 using its own actual N,u,r. Do not infer cross-scale fixed gap from these finite-R upper bounds. In particular physical scaling of negative r_R and u_R can make radial bound rise; it does not prove actual λ small uniformly. Conversely a generic high-spectral claim cannot discard even R3 specific zero/triad probes without their amplitudes.

## 2. Exact finite time Ritz signed extraction (no stationary Markov assumption)

On actual neutral odd Hilbert L²μ let A=−L≥0. Choose finite independent real probes H_i: H0=X0, real/imag two low triangles (only retained), optionally orthogonal radial augmentations declared independently of arrow. Let Π finite span orthogonal projector, Q=1−Π; A_L=Π A∏ on the range, C=Q A Π finite-rank. All probes polynomial and in domain by confinement, so ordinary bounded finite-rank operators C on this span. The true actual propagation P_t=e^-tA. Ritz E_t=e^-tA_L on the finite span, not an actual dynamics. For u in span,

 P_t u=E_t u−∫_0^t P_{t-s} C E_s u ds.

For arbitrary actual odd F,G write F_L=ΠF,F_Q=QF, similarly G. Applying Duhamel on both sides with actual selfadjointness gives **exact** signed transfer decomposition

 〈F,P_t G〉 = 〈F_L,E_t G_L〉 + 〈F_Q,P_t G_Q〉
 −∫_0^t 〈F_Q,P_{t-s} C E_s G_L〉 ds
 −∫_0^t 〈C E_s F_L,P_{t-s} G_Q〉 ds
 +∫_{s,v≥0,s+v≤t} 〈C E_s F_L,P_{t-s-v} C E_v G_L〉 ds dv.

Proof expand F_L,G_L block by one Duhamel on G first; term 〈F_L,P_{t-v}CE_v G_L〉 apply adjoint Duhamel to F_L; leading Ritz component orthogonal to C; sign of double-integral positive. Cross blocks use one expansion. This retains actual low→hidden→low with sign; nothing is silently set to zero. All residual terms involve true full semigroup, not clamped approximate Q evolution. Insert at t=b into parent's exact finite h odd-memory simplex with reached F_a=A_e P_a f, G_c=T P_c g and antisymmetric swap; integrate both signs. Signed low probe contribution is now directly finite-dimensional, not a variational lower norm. Calculate with Gmat=(〈H_i,H_j〉), Emat=(〈H_i,A H_j〉), ℓ(F)=〈H,F〉. Ritz contribution

 **〈F_L,E_t G_L〉=ℓ(F)^T Gmat^-1/2 exp[−t Gmat^-1/2 Emat Gmat^-1/2] Gmat^-1/2 ℓ(G)**

(where Gmat^-1/2 is symmetric inverse square root). This is actual weighted spectral response of the projected source rows, not bare static force. Independent low calibration could measure these rows, not choose them after sign.

For true residuals, Cauchy with P contraction bounds absolute error by

 ||F_Q|| ||G_Q|| + ||F_Q||∫_0^t||C E_s G_L|| ds
 +||G_Q||∫_0^t||C E_s F_L|| ds
 +∫_{s+v≤t}||C E_s F_L||||C E_v G_L|| ds dv.

If K_C normalized operator norm known =κ_H, this ≤||F_Q||||G_Q||+tκ_H(||F_Q||||G_L||+||G_Q||||F_L||)+(t²κ_H²/2)||F_L||||G_L||. For sharper genuine spectral fees use previous actual directional H_t(A) and same signed pairs before abs; no inequality requires a Q gap. κ_H determined exactly by static Kmat=(〈A H_i,A H_j〉):

 C* C coordinate Gram = Kmat−Emat Gmat^-1 Emat,
 κ_H²=||Gmat^-1/2 (Kmat−Emat Gmat^-1 Emat) Gmat^-1/2||op.

All exact static moments up to degree10: H0 degree1, AH0 degree3; triangle H degree3, AH degree5. Gmat moments up to 6 (incl cross triangles and zero); Emat via gradients up to 4; Kmat moments up to 10 incl degree8 zero/triangle cross, degree10 triangle/triangle. Powers and triangle charges narrow which monomials survive actual translation, but quartic drift produces hidden charge pairs, not only camera moments. Need actual passive moment certificate for these, plus reached ℓ(F_a),ℓ(G_c) and complement source norms; static covariance alone not enough. Existing actual passive W_i radial calibration could pay reached power L² residual if independently known, but transferring through T,A_e additionally needs corresponding directional products. No newly purchased measurements, no claim that these expensive residuals are small.

Gate D and fixed-drive/critical-family relative J² suppression remain unproved. This proof distinguishes true finite-R passive channel Rayleigh obstructions, exact signed low Ritz extraction, and unpaid complement/observable amplitudes.

## 3. 更强的 integrated Ritz product-residual identity（独立核验 root 推导）

For F(t),G(t) actual reached odd forcings, define x_F(t)=∫_0^t P_{t-a} F_a da and x^L_F(t)=∫_0^t E_{t-a} ΠF_a da. Then r_F=QF−C x^L_F and x_F=x^L_F+x_{r_F}. For M(F,G)=∫_{a+b+c=h}〈F_a,P_b G_c〉 da db =∫_0^h〈F_a,x_G(h−a)〉 da, the stronger root identity is exactly

 **M(F,G)=M_L(ΠF,ΠG)+M(r_F,r_G)**.

Indeed first Ritz term by orthogonality; in remaining term write F_a=(x_F^L)' + A x_F^L+r_F. The derivative in a of 〈x_F^L(a), x_{r_G}(h−a)〉 equals 〈(x^L_F)' + A x^L_F,x_{r_G}〉−〈x_F^L,r_G〉; final term identically zero, boundaries both zero (initial x=0). Form/mild justification by approximation on finite domain (actual polynomial probes in Dom A). This eliminates all *linear residual mixed terms after time integration*, unlike pointwise Ritz. Then apply prior H_t metric to product residual, not full source; preserves antisymmetric subtraction. For endpoint E, similarly exact

 〈E,x_G(h)〉=〈Π E,x_G^L(h)〉+〈Q E,x_{r_G}(h)〉−M(t↦C E_t Π E,r_G).

Proof use adjoint Duhamel P_t ΠE=E_t ΠE−∫_0^t P_{t-s} C E_s ΠE ds; r_G⊥L cancels Ritz part. No dynamics purchased. Required static Gram Kmat unchanged, but payoff is product of actual directional residuals, typically substantially sharper than linear operator norm fees. Independent physical reached-source rows/complement and relative normalization still unpaid.
