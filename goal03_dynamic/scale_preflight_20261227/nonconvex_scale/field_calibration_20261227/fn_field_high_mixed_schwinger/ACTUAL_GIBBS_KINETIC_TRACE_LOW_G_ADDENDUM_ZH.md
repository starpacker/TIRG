# 高混合核 kinetic trace：低 G 外边界计数与 weighted divergence residual

Supplement to ACTUAL_GIBBS_CHARGED_HIGH_DERIVATIVE_PRICE_ZH.md and root's high kinetic trace. No physical acquisition. Actual passive finite Fourier Gibbs, real orthonormal conjugate sine/cos low/high partition, M multiplication by φ between retained spaces, G=∇U=KX+rX+uC/6. Use root convention for C_{T,a}, high derivative P_T M e_a; any overall C normalization multiplies all identities equally. W_a real low spectator polynomial (combination f_j X-axis a, a in ±i, j other power). Summation in real basis then Fourier equivalent.

## 1. Combine high+low potential-gradient kinetic term (one piece)

V_J=−2 P M KX. In .5E W_a V_T·∇_T C_{T,a}, replace KX=G−rX−uC/6. G contribution

 −E[W_a G_T·P_T M P_T M e_a]−E[W_a G_L·P_L M P_T M e_a].

Apply full Gibbs IBP to both, W low. In high derivative trace, div_T(P_T M P_T M e_a)=n_T(a)X_a, n_T(a)=#{t∈T: t−a∈T}; first product derivative contains Σ real e_t² constant multiplying P_T(M e_a), integral zero (T excludes 0). Second trace diagonal contraction yields Fourier count. In low derivative trace of P_L M P_T M e_a exactly analogous: first ∑ real e_l² constant multiplying P_T(M e_a) gives zero; second mixed projector trace n_LT(a)X_a, n_LT(a)=#{t∈T:t−a∈L}. Thus combined trace is
    −[n_T(a)+n_LT(a)] E W_a X_a,
where n_T+n_LT=#{t∈T:t−a retained}. Only the **outer cutoff** now changes with a; inner boundary T/L exactly cancels. For fixed a and radius R large with fixed fractional threshold, n_T+n_LT=|T|−O(R²) (integer lattice shell of width |a|), so antisymmetric difference of centered f_b/f_c spectator traces is a boundary count difference O(R²), not volume O(R³). Root separately prices count. This is an exact identity for the one G piece, not full k.

Also remaining low derivative −E[∇_L W_a·P_L M P_T M e_a]. Its Fourier products are shifted high pair Σ_{t∈T}X_{t−a} X_{l−t}, with l supported by fixed low derivative W. True low weight derivative vanishes in both high-ish legs |t±a|≥ηR−O(1), even if a shifted index crosses the inner T boundary. Hence UNCONDITIONAL two-step SD (not conditional) now avoids the prior boundary penalty. For cross term charge l−a nonzero: previous exact formula E[F_L X_p X_q]=−u/(2κ_pκ_q)E[F_L(φ²)_{p+q}]+u²/(36κ_pκ_q)E[F_L C_p C_q], with derivative F_L absent. Summing and applying full true positive-r BL fixed charged φ² norm O(1), E||C||⁴=O(R⁶), low F_L moments O(1) gives O((u+u²)/R). For same-slot neutral charge, derivative of W_a in the X_a factor receives centered spectator f_j. Double SD now yields exact
    E[f_j |X_p|²]=−u/(2κ_p²) Cov(f_j,Z)+u²/(36κ_p²)E[f_j|C_p|²]
(the δ term E f_j=0; Z=∫φ²). True BL Var Z≤4Σκ^-2=O(1) and uniform f_j moments. Thus O((u+u²)/R) after summing high shifted masks also for this piece. Products (degree fixed in low coords) have finite uniform moments at r>0,u fixed; this is not an inference for critical negative r. No claim on the uncentered trace term.

## 2. Weighted low divergence is NOT zero

The mixed kernel also contains −.5 E[W_a Cbar_{T,a} div_{μ,L} V_L], not merely ordinary divergence. In this notation div_{μ,L} V_L=div_L V_L−G_L·V_L. Ordinary divergence minutely:
    div_L V_{J,L}=−2Σ_{l∈L}〈e_l,e_l KX+X K e_l〉=−2(Σ_{l∈L} K_l) X_0,
using conjugate-symmetric L, ∑e_l² and ∑ K_l e_l² constant, and zero mean KX. Since X_0 low and E_H Cbar=0, ordinary divergence conditional term vanishes. But weighted residual
    +.5 E[W_a Cbar G_L·V_L]
   =.5 E[Cbar ∇_L W_a·V_L]+.5 E[W_a V_L·∇_L Cbar]
by genuine low IBP; ordinary div term vanishes again. Crucially
    ∇_L Cbar = Q ∇_L C_T + Cov_H(C_T,G_L)
where Cov_H(C_T,G_L)=(u/6)Cov_H(C_T,C_L) because linear (K+r)X_L fixed; Q∇_L C_T is the appropriate projected mixed high-low derivative, not assumed zero. Thus weighted residual includes low V times both explicit mixed C derivative and actual quartic conditional covariance. This term may overlap kinetic trace and low derivative, but no algebraic cancellation proven. The coefficientwise ordinary divergence does not establish weighted divergence zero. For spectator derivative ∂_j C_T absent if charge masks exclude ±i±j, only actual conditional covariance remains in that coordinate; other low derivatives persist. Must retain all pieces.

## 3. u/r pieces and remaining signed debt

From same high V decomposition, non-G term = r E[W_a (P_T M X)·(P_T M e_a)] + (u/6) E[W_a (P_T M C)·(P_T M e_a)]. These are actual charged quartic/sextic weighted sources, not ordinary Gaussian free sources. The first is high-tail energy φ² paired with a mixed high-low quadratic; the second contains projected φ·φ³ and high-row gradient. Neither sign fixed; high projection and translation charge alone don't constrain product with centered W_a (overall neutral). Must combine with the weighted residual in §2, not assume both negligible. At fixed positive r,u, rough global moment fees are not enough to show order Jp; at nonconvex critical fixed drive full BL doesn't apply. Stronger signed conditional Wick-connected/mass renormalized source estimate needed. Thus only the ordinary trace cancellation + remainder low G derivative O(R^-1) are paid, not whole mixed kernel nor Gate D.
