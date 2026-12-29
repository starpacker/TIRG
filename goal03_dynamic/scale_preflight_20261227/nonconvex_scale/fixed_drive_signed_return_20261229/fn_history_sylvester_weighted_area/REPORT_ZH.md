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

## 4. Positive typical normal-form weight: exact Doob cancellation of quotient diffusion
Independent audit tirg_actual_normal_form_ratio_typical: active radial inequality follows 2∫φ|∇φ|²=−∫φ²Δφ and ||Δφ||≤3R||√Kφ||; loss ratio .0243 and z tail exponent 29/240 correct. Γ(D,ZΣ)=0, Γ(W,ZΣ)=2ZΣ give stated ratio quotient coefficient. The root event z=Ztot/R≤50 has even stronger comparability than needed, z≤52 lies strictly below exact 625/12 threshold.

Use smooth cutoff χ(z)=1 for z≤50, 0 for z≥52, 0≤χ≤1, and **globally positive** analytic weight
    Ũ=χ U+(1−χ)W+δ, δ>0, ã=D/Ũ.
Then Ũ≥W/2+δ; |ã|≤2. Original signed F(D,Ũ) differs from F(D,U) only actual exponential tail: additive δ has exactly zero signed correlation since stationary E D0=E Dh. For endpoint cutoff write R_cut=(1−χ)(W−U); |C_{D,Rcut}|≤2 ||D||₄||W−U||₄ Pr(z>50)^1/2 by generalized Hölder (stationary marginal endpoint probability), which is exponentially small provided polynomial moment growth. This is a real signed area fee from actual tail; no inverse W needed for defining endpoint observable. Keep δ positive throughout local domain manipulations.

For actual forward/reverse positive messages p_t=P_{h−t} Ũ and q_t=P_t† Ũ, set B(t)=〈q_t,ã p_t〉. Then B(0)=〈D,P_h Ũ〉, B(h)=〈Ũ,P_h D〉, and exact
    B'(t)=Eρ[q_t p_t (L ã+2 Γ(log p_t,ã))].
This is the true time-dependent Doob angular generator, not frozen local weight. Algebraic quotient identity:
    **L ã+2Γ(log p_t,ã)=(LD−ã LŨ)/Ũ +2Γ(ã,log(p_t/Ũ)).**
Indeed Γ(log Ũ,ã)= [Γ(D,Ũ)−ãΓ(Ũ,Ũ)]/Ũ² exactly cancels the full quotient diffusion correction. In the region χ=1, δ=0 formally, the first term is 27(1−a²)+(RD−a RU)/U with exact common μ removed, and no extra explicit g-dependent diffusion correction. For δ>0 retain LD−ã LŨ and small-denominator tails; do not claim these limits are paid. Integrating gives F(D,Ũ)=−½∫B'. Also using true stationary IBP and T:
    B'=Eρ[q_t p_t T ã−p_t Γ(q_t,ã)+q_t Γ(p_t,ã)].
Both joined actual message forms hold; no future-independent weight assumption.

The remaining reached gradient has exact potential commutator representation. For a fixed positive Ũ, put w_t=(P_t Ũ)/Ũ, L^U=L+2Γ(log Ũ,·), V=LŨ/Ũ. Then ∂_t w=(L^U+V)w, w0=1. A=Γ(ã,·) is actual first-order angular derivation. On its smooth domain,
    A w_t=∫₀ᵗ exp[(t−s)(L^U+V)] ([A,L^U]w_s+(A V)w_s) ds.
This follows differentiating w; semigroup here exactly Ũ^-1 P_t Ũ (multiplication), no independently assumed invariant law. On the uncut region with δ→0 and high mass shell disjoint b,c and both triangle hidden legs, A μ=0 identically since A differentiates only modes of D,U. Thus direct common scalar mass is absent from A V (V=27a−63−μ+RU/U). But [A,L^U] and A(RU/U) retain true reached effects, and cutoff/δ origin terms must still be handled. These exact identities improve placement of mass/quotient terms, not a bound on uniform critical relative p_BJ_B.
