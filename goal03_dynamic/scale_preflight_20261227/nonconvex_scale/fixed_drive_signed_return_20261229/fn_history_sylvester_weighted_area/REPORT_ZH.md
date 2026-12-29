# Actual Sylvester normal form: scalar mass removed in a signed weighted two-arm ODE, remaining precise observed/hidden fee

Original fixed-drive M1, R≥4, original h=.004, no physical sampling. This audits tirg_actual_sylvester_normal_form and integrates the collaborator's exact kinetic intertwiner with actual path weighting. All constants deterministic at each R, no critical normalization assumption.

## 1. Independent normal-coordinate audit
With X=(D,W), Z=(ZΣ,ZΔ), map A_map=−e_W e_Σᵀ, C=4σg(A_map A_z−A_x A_map), Y=X−4σg A_mapZ=(D,U). LZ has bare product −108σg e_Δ S_bS_c. A_map e_Δ=0. In LY, kinetic terms give A_x Y and the mass terms −μX+6σg μ A_map Z=−μY+2σg μ A_map Z; so root LU coefficient −2σg μ ZΣ correct. Put R1=R_D, R2=R_W+4σg RΣ−2σg μ ZΣ. Thus LY=(A_x−μ)Y+R. Original signed measured observable F_bc=F_Y−2σg C_{D,ZΣ}. Root F_Y derivative obtained by averaging right L and left L† has exactly the displayed factors and signs. μ endpoint weight is symmetric under playback; no mass sign used. Note R2 itself contains μZΣ and is retained, so removing common scalar mass does not remove the physical relative-degree mass source.

## 2. Exact signed constant-coefficient ODE using time-symmetric true mass weight
Choose any deterministic m (e.g. true stationary mean if known), ν=μ−m, a=63+m. Define actual Feynman–Kac
    Q_t f(x)=E_x[exp(∫₀ᵗν(X_s)ds) f(X_t)].
This is NOT assumed contractive (ν may be positive). At fixed R its polynomial pairings below finite: μ degree2 plus constant, true stationary quartic tail supplies all fixed exponential quadratic moments; Jensen on time integral and Hölder with endpoint polynomial moments pay any fixed finite t. One may localize both endpoints and potential before differentiating, then use these bounds and finite-R generator/current moment domain. Adjoint Q† is same path weight with actual time-reversed law because ν scalar, independent of playback. Hence generator L+ν takes Y to (A_x−m)Y+R, and (L†+ν)Y=(A_x−m)Y+R−2TY.

Let C^Q_{f,g}(t)=〈f,Q_tg〉−〈g,Q_tf〉, F_Q=C^Q_{D,U}/2. Differentiate one time and average left/right; symmetric kinetic offdiagonal mixing cancels exactly. Then
  **F_Q' = −a F_Q + (C^Q_{D,R2}−C^Q_{U,R1})/4
      − [〈TD,Q_t U〉−〈TU,Q_t D〉]/2.**
This is a true weighted finite-time identity: no common μ endpoint forcing. Variation of constants from F_Q(0)=0 yields the signed integral with kernel exp[−a(h−t)], preserving residual-current cross signs before norms. The explicit μ in R2 remains. No replacement of true low/hidden generators by clamped operator.

Exact original unweighted recovery:
    F_Y(h)=F_Q(h)−(1/2) E[(w_h−1)(D_0 U_h−U_0 D_h)],
    w_h=exp(∫₀ʰ(μ−m)dt).
Then F_bc=F_Y−2σg C_{D,ZΣ}. Thus weighting is an exact mathematical reorganization, not a modified physical experiment. It cannot be used to drop the terminal weighted-area correction.

## 3. Exact measured vs hidden part of this correction
Split D0 Uh−U0 Dh=A_DW+4σg A_DZ with A_DZ=D0 ZΣ,h−ZΣ,0 Dh, retained true hidden source. A_DW is observable in latent common powers and can be replaced in any expectation with path weight independent of detector noise by an unbiased detector polynomial test O_DW(Y). For each independent circular Gaussian complex readout use normalized |Y_i|²−noise variance for S_i after undoing gain, and different frames independent. Then the polynomial area estimator is playback odd, E[O_DW|path]=A_DW in forward playback.

Introduce actual sign-arm random playback ε, true original B movie Y. Since w_h time-even,
    E_forward[(w_h−1) A_DW] = E_mix[ε (w_h−1) O_DW(Y)]
       = E_mix[ O_DW(Y) ( W(Y) E[ε|Y] + Cov(ε,w_h|Y) ) ],
      W(Y)=E[w_h−1|Y].
The same holds using full actual sign-mixture if also averaging σ and keeping sign marks consistently; do not equate J_B odd×odd with the ordinary direction posterior in this formula without parity projection. This identifies a concrete measured multiplier (same arrow, not independent drive) and a hidden **scalar mass/time-direction conditional covariance**. The former can be treated self-consistently if W small in a weighted actual camera relative norm; the latter needs signed conditional propagation. Always |Cov(ε,w_h|Y)|²≤(1−E[ε|Y]²)Var(w_h|Y), no assumption of independent endpoints. True hidden A_DZ weighted correction cannot be replaced by observed polynomial unless independently proved; exact preceding hidden-mark source identities apply.

A deterministic m can remove only the mean of integrated μ, not fluctuations nor conditional sign/time covariance. Positive exponential weighting can be severe on true paths when μ grows physically with R; subtracting m does not prove w_h≈1. Existing high conditioned relaxation and centered mass increment covariance control only specific initial-layer source terms, not this full interacting conditional scalar time integral or μZΣ reached residual. No actual relative p_B J_B bound paid; this route is worthwhile only if a signed weight or path conditional variance ledger gives the remaining fee. Unlike naive bare C_z norm, this exact ODE has no direct bare triangle drive and no scalar common mass forcing inside the signed integral. All unresolved weight/cross-terms explicit. No data, no Gate D pass.
