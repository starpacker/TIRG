# Original fixed-drive KL tail: exact Hodge-row current martingales and observed tangent gain

Companion root tirg_actual_KL_tail_current_increment_route/REPORT_ZH.md §5. Original actual stationary M1 sign/playback arms, detector-whitened fixed camera D_C and original five exposures h=.004 (engineering generator D=1). Goal only subpower orbit-distance p-moment sufficient for KL tail conversion, not full H_A/H_B or pJ. No new physical acquisitions.

## 1. Exact stationary divergence additive functional

For any smooth vector F(x), forward Stratonovich integral over [s,t] equals ∫F·b+√2 M^++∫div F. Same physical path in reverse gives negative Stratonovich integral, with b†=2score−b, own reverse Brownian M^− integrand F on reversed state. Add:
  0=2∫ div_ρ F +√2(M^++M^−),
  **∫ δ_ρ F dt=(M^++M^−)/√2**,
where δ_ρ=−div_ρ, no independence of noises asserted. Smooth polynomial fields allowed at finite R by localization and actual stationary integrability. Weak weighted divergence domain extends by approximation if Lp martingale bounds and drift integrability. For true 2form N with v=δ_ρ N, camera component v_i=δ_ρ N_{·i} under physical real convention. Thus stationary BDG and Minkowski give
  ||∫_s^t D_C v(X_u) du||_p≤C_p√(t−s)||D_C N||_{L^p(ρ;HS)}
for p≥2. This is a selected Hodge-row norm, no global symmetric Poisson gap or full v/EPR needed. Conditional projection onto actual noisy film contracts this norm; reversal playback sign changes v and corresponding primitive sign, preserving bounds. Does not assert true N has such moments uniformly.

## 2. Reference Hodge row genuinely paid at actual critical physical scale

Can use explicit analytic trial M (not true N), with v=δ_ρ M+R_cur, residual truly solenoidal. For physical beta source gβ=−g(V_J+Vλ), gradient Vλ no exterior curl. Choose positive Gaussian reference precision a_k=K_k+m_R>0 with m_R≥0. Linear Gaussian Hodge primitive for physical curl:
  M_{ki}=−2g_R (K_i−K_k) X_{−k−i}/(a_k+a_i+a_{−k−i})
with original retained mask, sign follows definition of V_J. Absolute coefficient≤2|g_R|. Consequently fixed camera row
  ||M_{·i}(X)||²≤4 g_R² Z(X), Z=Σ|X_k|².
True actual stationary physical Z moment ||Z||_{p/2}≤C_p R and g_R²=.0012/R give ||M_{·i}||_p=O_p(1) for every fixed p, no Gaussian measure substitution. For finite fixed number camera quadratures, ||D_C M||_{L^p HS}≤C_p ||D_C||_HS. Thus exact divergence martingale proves reference component projected integrated current ≤C_p sqrt(T)||D_C||_HS. Only R_cur needs separate actual smoothed current gain. Reference M is just algebraic trial, no physical covariance model assumed.

More explicitly δγM=gβ−∇sγ with Gaussian score sγ; v=Π_sol^ρ(gβ), so
  R_cur=v−δρM=Π_sol^ρ(δγM−δρM)=Π_sol^ρ[(∇log(ρ/γ))⌟ M]
(up to contraction orientation as δ adjoint convention; δρM=δγM−ι_{∇logρ/γ}M). Actual projection can involve low-high feedback; global Hodge residual norms are not known uniformly and are not needed if only reached observed integrated projection priced. Sufficient criterion: for intervals [0,4h],[h,3h] under true playback mixture, ||E[ε∫ D_C R_cur|original Y]||_p =ξ^{o(1)}, plus sqrt(h)||D_C||_HS=ξ^{o(1)}. This directly pays root §5 tail target (and full reference row). Actual forward low-history estimate alone cannot replace smoothing on future noisy frames; must use true conditional joint or projection.

Whitening/time caveat: D_C actual detector inverse-noise units. If matched SNR gives σ_k² comparable to P_k but P_k could scale R^-η, engineering h fixed, sqrt(h)||D_C|| grows power R^{η/2}; neither reference row nor Brownian crude bound then meets subpower. This does not imply true orbit distance grows; correlated forward/reverse innovation paths can cancel. Need verified normalized static fixed p moments, or sharper observed tangent/paired-innovation bound below. No time rescaling silently changed.

## 3. Exact observed martingale projection through actual tangent and Gaussian noise

Further improvement avoids unconditionally bounding martingale. In fixed oriented arm and forward path, M_i=∫_s^t F_i(X_u)·dW_u where F_i is Hodge row or camera-weighted row, any adapted state-dependent vector with actual integrability. For original noisy film Y_j=D_C X_{t_j}+N_j, unit independent Gaussian N_j. Let J_{t_j,u} actual fixed-arm physical tangent, no replacement by reference. Malliavin duality conditional initial state and Gaussian readout noise gives for smooth bounded Ftest(Y):
  E[M_i Ftest(Y)]=E Σ_j ∇_j Ftest(Y)·K_{ji},
  K_{ji}=√2∫_s^{min(t,t_j)} D_C J_{t_j,u} F_i(X_u)du,
zero if t_j<s. Gaussian detector IBP independent of latent path then exact
  **E[M_i|Y]=E[Σ_j N_j·K_{ji}|Y].**
Thus ||E[M_i|Y]||_p≤C_p||K_{·i}||_{L^p(physical path;HS)}, using independent Gaussian N conditional latent K. Localized actual smooth tangent formula; global Lp/tangent integrability must be proved before using. Reverse martingale analog uses original true adjoint dynamics tangent and reversed exposure ordering, not same forward J. Conditional each playback arm then mixture Jensen; actual ε signs retained. For original Brownian innovation terms in Lyons–Zheng, simply F_i=constant D_C row, and same projected cost involves T-integrated D_C J D_C^T. This may remain bounded even if unconditional sqrtT||D|| grows, owing to physical relaxation/coupling, but not guaranteed by previous high scalar contraction (reverse score tangent separate).

This isolates concrete actual gain to price: selected camera rows of time-integrated physical tangent applied to high-column Hodge row M (and residual), and constant noise rows. High→low suppression could pay these directly. No product pJ requested here and no need full EPR. Exact observer posterior identity also E[N_j|Y]=−∇_j log m(Y), whose Lp fixed by Gaussian Jensen, but this alone cannot bound Y increments. All required derivative/gain moments in original measured coordinates and h must be verified. No new data, no critical tail closure claimed.

## 4. Exact actual high→low tangent source, safe forward shell only

Analytic index split L/H of physical field, camera D_C P_H=0. Along actual forward path, J full variational flow obeys ∂_t J=Db(X_t)J. Write A_LH=P_L Db P_H, and Φ_H(t,u) high-only variational propagator for P_H Db P_H on same actual path, with true safe-shell bound ||Φ_H||≤e^-cR²(t-u) only where already proven (requires appropriate bare mass and shell). Variation of constants:
  J_{t,u}P_H=Φ_H(t,u)P_H+∫_u^t J_{t,s}P_L A_LH(X_s) Φ_H(s,u)P_H ds.
This identity retains full low/high feedback in left J; no Markov low assumption. Project D_C, first term exactly zero. Thus for H part of Hodge/noise adapted row F_i,
  K^H_{ji}=√2∫_{s0}^{t_j} D_C J_{t_j,s}P_L A_LH(X_s) H_i(s) ds,
  H_i(s)=∫_{s0}^{min(s,t1)} Φ_H(s,u)F_{H,i}(X_u)du
(with interval [s0,t1], integrals empty appropriately). Actual F_i=M_{·i} camera-scaled if desired, unwhitened row O_p(1); then ||H_i(s)||_p≤C_p R^-2. H_i adapted genuine forcing. If F_i carries D_i scaling, add the corresponding deterministic factor; do not count whitening only once when both input and output whitened.

For one output direction set w_s=P_L J_{t_j,s}^* D_C^* e_j (reached real/complex low tangent vector), exact offdiag physical drift derivative contains only quartic and active terms:
  <w,A_LH H_i>=−(u_R/2)∫bar w φ² H_i +2g_R∫bar w ∇φ·∇H_i.
Spatial IBP bounds absolute by
  ||H_i||₂[(u_R/2)||φ² w||₂+2|g_R| ||∇w·∇φ+w Δφ||₂].
Consequently an actual sufficient high-input-output gain condition is bracket L^{2p}(true path)≤R^{2+o(1)} (with additional input whitening appropriately included), yielding subpower K^H by Hölder and h fixed. For fixed Fourier output row alone, crude actual field moments/Bernstein give bracket ≤CR² times detector factor, no positive power; true reached w may have low-mode amplification for negative critical mass, not controlled by high contraction. This makes explicit the remaining source-specific weighted tangent rather than generic op norm of whole current. Reverse true adjoint high tangent not automatically contracting; would need analogous proof or genuine path reversal of coupled messages. No physical simulations.
