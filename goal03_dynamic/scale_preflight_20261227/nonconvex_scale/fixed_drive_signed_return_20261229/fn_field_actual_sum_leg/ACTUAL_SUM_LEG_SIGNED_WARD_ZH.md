# 原 M1 固定驱动：隐藏 b+c 腿与真实低模反馈的联合 Ward

Pure mathematical identity; original sharp Fourier ball, real field, fixed physical drive, no sampling. Choose representative b=(1,1,0), c=(1,2,0), s=b+c=(2,3,0), retained R≥4. The camera charge convention can be conjugated without changing powers. Engineering K_p=9|p|², D=1; use drift +g Pβ, β=9|∇φ|² (reverse sign if original parameter is −β). C_p=(Pφ³)_p, X_p Fourier coefficient, S_p=|X_p|², Z=Re(X_b X_c conjugate(X_s)).

The distinct retained triad contributes precisely 36g Z (8,5,−3) to (L S_b,L S_c,L S_s). This follows from two ordered convolution terms: β_b contains 18(s·c) X_s conjugate(X_c), β_c contains 18(s·b) X_s conjugate(X_b), β_s contains −18(b·c) X_b X_c. Thus the signed contribution against arbitrary actual reached power derivatives (D_b,D_c,D_s) is 36g Z(8D_b+5D_c−3D_s); it is not separate absolute leg costs. For d=c−b=(0,1,0), the same calculation gives the visible difference-triad coefficients for (b,c,d) as (d·c,−b·d,b·c)=(2,−1,3) times 36g and Re(X_b X_d conjugate(X_c)). The two (b,c) directions (8,5),(2,−1) have determinant −18, so eliminating the visible difference leg does not algebraically eliminate hidden sum. At a camera power endpoint D_s=0, but propagated observables are not guaranteed to retain that property.

## True finite-drive low feedback equation

Let a_p=K_p+r. All three complex modes distinct, with no opposite pair, so the diffusion cross terms in LZ vanish exactly. Define

F_4=Re(C_b X_c conjugate(X_s)+X_b C_c conjugate(X_s)+X_b X_c conjugate(C_s));
R_4=Re(β_b^rest X_c conjugate(X_s)+X_b β_c^rest conjugate(X_s)+X_b X_c conjugate(β_s^rest)), where each β^rest subtracts precisely the two displayed ordered triad terms.

Actual full generator identity:

LZ=−(a_b+a_c+a_s)Z−(u/6)F_4+18g[8 S_c S_s+5 S_b S_s−3 S_b S_c]+g R_4.

No approximation in u,g or closure of other legs. For any smooth full-state scalar W in generator domain with polynomial integrability, actual stationary law ρ yields signed adjoint identity

(a_b+a_c+a_s) Eρ[W Z] = − Eρ[Z L^† W] − (u/6) Eρ[W F_4] +18g Eρ[W(8 S_c S_s+5 S_b S_s−3 S_b S_c)] + g Eρ[W R_4].

This uses true stationary adjoint, not passive high-mode transfer. W may be a reached full-state conditional test when its derivative/domain are justified; a path posterior weight is NOT automatically a state test and needs the corresponding path martingale/endpoint terms. For constant W=1 this is a true exact stationary triad balance. The explicitly signed quartic source survives, and the physical feedback terms F_4,R_4 cannot be estimated by a thin high-shell energy alone: s is a fixed low charge for all large R. The sum a_b+a_c+a_s=180+3r may even fail a positive cutoff-uniform lower under critical bare mass renormalization (K_b+K_c+K_s=18+45+117=180).

Hence a meaningful sufficient next target is a signed joint bound of actual projected F_4,R_4 and the true propagated adjoint term in precisely the same W, not a bound separately on all hidden modes or a Gaussian substitution. The neutral Z is invariant under spatial translations; conditioning on visible phases/powers does not force its conditional expectation zero. Field-inversion symmetry flips Z and drive together, permitting, rather than excluding, the mixed even response. No critical Jp relative rate or Gate D claim.

## Exact contraction in the conditional curl and revelation covariance

For the actual B camera e=c−b,b,c, hidden sum leg s=b+c, the supplied real-linear curl block is T_s z=X_s conjugate(z). In real pair inner product Re(conjugate(u) v), its antisymmetric bilinear contraction between actual gradients u,v is exactly

Re[X_s (conjugate(u_b) conjugate(v_c)−conjugate(v_b) conjugate(u_c))],

up to the common known g(K_c−K_b) factor and fixed real/complex coordinate normalization. At radial endpoints set u_b=κ_b X_b,u_c=κ_c X_c,v_b=ℓ_b X_b,v_c=ℓ_c X_c with real scalar factors. The contraction equals Z(κ_bℓ_c−ℓ_bκ_c), so the preceding true generator Ward prices the correct phase-neutral composite only when the weight includes the actual retained prediction derivatives. At reached gradients write each u_i=e^{iθ_i}(r_i+i t_i), v_i=e^{iθ_i}(r'_i+i t'_i). The contraction contains the hidden complex x_s e^{-i(θ_b+θ_c)} times [(r_b−it_b)(r'_c−it'_c)−(r'_b−it'_b)(r_c−it_c)]. It includes tangential derivative terms in addition to real radial Z. Reflection flips imaginary hidden composite and tangential gradients jointly; their product is even, not forbidden. Hence radial endpoint symmetry is not a license to discard tangential actual low feedback.

In a standard continuous Gaussian revelation parametrization dY_t=X dt+dW_t of the full frozen noiseless movie X, with independent sign labels s_label and ε, define U_t=E_t s_label,V_t=E_t(s_label ε), W_t=E_t ε, K_t=E_t[(s_label−U_t)(s_label ε−V_t)(X−E_tX)]. Conditional covariance C_t=W_t−U_t V_t then has exact innovation evolution dC_t=K_t·dI_t−Cov_t(s_label,X)·Cov_t(s_label ε,X)dt. This t is revelation parameter, not physical movie time. The identity explains why the third conditional central moment cannot be replaced by a single physical generator score without the physical path insertion and true conditional low feedback. In particular applying physical LZ directly to this revelation process is unjustified. The independently established weighted path identity I=E[α k(QO) L M] removes the stationary endpoint difference but does not force the hidden sum curl contraction above to vanish. A new bound must apply to the full signed conditional contraction, including tangential propagation and path-martingale terms, at the actual original h=.004.
