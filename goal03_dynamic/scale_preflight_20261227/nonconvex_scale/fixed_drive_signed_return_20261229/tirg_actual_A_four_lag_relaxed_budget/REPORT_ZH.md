# Actual four-lag A weak test: rigorously relaxed residual budgets using explicit first/second stationary density trials

Original R3 true interacting .004, original physical +β, Agent3 FixedGap gap/curvature.md Eq(8) proves f''(0)∈(−3.8500,−.9749), and four lags all vanish requires R=f''(0), in particular R<−.9749. This page gives a strict new sufficient budget for excluding the four-lag simultaneous zero, NOT an actual residual evaluation or gate pass.

For shifted physical score s (zero-mode mathematical translation42g) and second stationary density coeff ν, actual dynamic residual formulation:
    R=μ(r2+B u)−μ(s M)+μ(ν N),
    M=A u−r1−Bv, N=r0−Av.
The true e=s−s_T centered, s_T explicit rational polynomial in tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json, ||e||₂<2.256. Use best explicit second density trial from fn_tail_actual_second_density_hodge:
    ν_hat=centered_μ(s_T²/2+η_C), η_C=−Aγ^-1 δγ C, C=(ds_T)⌟M_J (see exact ETA_C Wick polynomial).
Actual independent bounds:
    ||A^-1 δμ(C+grad η_C)||₂ <46.685377,
    ||A^-1 δμ[s_T(R+αe0)]||₂ <270.124612,
    ||A^-1 δμ[(s−s_T)V]||₂ <352.011
(last uses independently refined actual L6/Wick error in fn_field_score_weighted_density_audit). Weighted projected vector norm and exact product/Hodge divergence cancellation, no approximation of actual dynamics. Thus true **||ν−ν_hat||₂<668.822**, compared to prior total ν cap2246. Another explicit degree-four correction (tirg_actual_second_density_gaussian_trial) is an independent weaker source check; do not combine coefficients of mismatched trials.

Crucial: INCLUDE known first and second trials in signed leading scalar:
    J_c = r2+B u−s_T M+ν_hat N.
Then exact R=μ J_c−μ(e M)+μ((ν−ν_hat) N). M,N paired with centered actual errors so may be centered at γ means in Gaussian comparator. Actual density bound9.665 and χ² radius.6181 imply
    R ≥ γ J_c − sqrt(.6181) sdγ J_c
                   − sqrt(9.665)[2.256 sdγ M+668.822 sdγ N].
No discarding explicit trial contributions or confusing error bound and total score. Actual centering of ν_hat required for identity; since μ N=0 in the true original Poisson residual, its constant does not affect μ J_c. If computing γ J_c/variance, include a rigorously chosen representation of that centering or absorb the constant difference into explicit J_c bounds; raw ν_hat uncentered can be used in μ J_c because μN=0, but then μ(ν−ν_hat) N still equals centered-error pairing. sdγ M,N suffice due centered e and centered ν error.

Exact check.py verifies a new rectangular sufficient signed test:
    **γ J_c≥−.10, sdγ J_c≤.25, sdγ M≤.015, sdγ N≤.00027.**
The resulting worst loss <.964, strictly less than .9749. Previously required γ J≥−.10, sdγ J≤.25, sdγ M≤.005, sdγ N≤.00005 with total score caps. The new actual trial gives 3× M and 5.4× N tolerance, BUT must recompute signed center and variance with real polynomial J_c, not plug new error price into the old J. If bound achieved, four positive lags .004,.008,.012,.016 cannot all vanish, giving an actual A weak coefficient nonzero for original physical direction. This still would not certify uniform two-field rank or critical exponent.

All these are exact sufficient budgets, **none yet claims the true propagated r0/r1/r2 trials meet them**. Current agent tensor N1 actual higher-order price unresolved, explicit symmetric D time propagation also unresolved. No simulation, no confirmation, Gate D remains open.
