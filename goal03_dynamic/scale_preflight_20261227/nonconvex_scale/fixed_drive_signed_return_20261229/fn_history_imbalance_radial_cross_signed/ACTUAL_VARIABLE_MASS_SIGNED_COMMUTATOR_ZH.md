# True finite-gap variable common mass: exact stationary signed commutator without Lμ derivative

Original actual fixed-drive M1, h=.004. This is supplement to IMBALANCE_DOUBLE_OPERATOR_CORRELATOR. Use μ=2r+V common actual mass from chosen high shell disjoint b,c,d,k, even in field sign; D=S_b−S_c. Prior W-eliminated F contains signed C_{D,μD}(h). **For any constant m0, C_{D,μD}=C_{D,(μ−m0)D}; in particular all bare r cancels from explicit scalar F expression.** Other dependence of r in actual full generator/ρ is not removed. This does not replace actual mass with a positive independent high killing.

## 1. Audit root actual direct finite-gap signed mass insertion

Root tirg_actual_imbalance_finite_gap_signed_mass follows from product differentiation:
 d/dt P_{h−t}(e^{tAx}G_t x)
 =−P_{h−t}(e^{tAx}[G_t(Cz+R_x)+2Γ(G_t,x)]), G_t=e^{t(L−Mμ)}1.
Nested derivative for G_t z with e^{sAz}G_{s,t}, G_{s,t}=e^{s(L−1.5Mμ)}G_t, is similarly exact; μ noncommuting not dropped. Since μ bounded below finite box, weighted Feynman-Kac finite h permitted, derivative weak/localized as required. For fixed τ,
 d/ds G_{s,τ−s}=e^{s(L−1.5Mμ)}[−.5 μ G_{τ−s}],
 since derivative of left generator may act on its own semigroup; derivative of right factor is minus L−Mμ. No exchange of differing kernels. K_τ primitive of bare transfer k has both endpoints zero. Thus ∫ k G=.5∫ K e^{s(L−1.5Mμ)} μ G_{τ−s}; root isolated I_D coefficient −54g correct. This is **one actual mass insertion** in explicit naked-product return, not bound by centered μ because different-degree kinetic time weighting genuinely distinguishes constant μ; full observed scalar correlator below eliminates constant μ separately through stationary antisymmetry. Do not conflate the two algebraic terms.

## 2. Actual stationary commutator and exact cross-sign mismatch

Write Tσ=vσ·∇, Sσ=(Lσ+Lσ†)/2=Δ+∇logρσ∇; define same real stationary sign partners. Then

 C^σ_{D,μD}(h)=〈D,[Pσ_h,Mμ]D〉ρσ
 =∫₀ʰ〈a_t,[Lσ,Mμ] b_t〉ρσ dt,

 a_t=Pσ†_{h−t}D,b_t=Pσ_t D, by exact commutator Duhamel. [L,Mμ]b=(Lμ)b+2Γ(μ,b). Integrating Sσ μ against a b by actual weighted IBP gives

 **C^σ_{D,μD} = ∫ Eρσ[a_t b_t Tσ μ + a_t Γ(μ,b_t)−b_t Γ(μ,a_t)] dt.** (1)

This already removes Lμ and all constant μ; true actual nonreversible current and reached gradients remain. In particular Γ(μ,D)=0 for high shell disjoint b,c; Γ(μ,b_t) only high gradient response of D at times t>0. At reversible stationarity, a=P_{h−t}D,b=P_t D, integrated gradient terms cancel by t↔h−t.

Average σ (C equal by physical inversion). Set C_t=P_{−σ,h−t} D and Δ_t=a_t−C_t. Under swap (σ,t)→(−σ,h−t), no-Δ σ Va term and no-Δ unweighted gradient bracket cancel exactly. Define Q_t=(1/2)Σσ C_t b_t ∇μ. Remaining baseline terms

 ∫〈V_s,Q_t〉ρ_s dt
 +(1/2)Σσ∫〈σ d_par,C_t Γ(μ,b_t)−b_t Γ(μ,C_t)〉ρ_s dt.

Here ρ_s,d_par,G,V_s,V_a actual prior definitions. Exact solenoidal projection of Q_t can instead use
 Π_sol(C_t b_t ∇μ)=−Π_sol((μ−m0)∇(C_t b_t)),
 since gradient Π_sol∇[(μ−m0) C_t b_t]=0. Thus V_s baseline involves centered variable mass coupled to reached imbalance derivatives, not raw μ or derivative ∇μ separately. High-gradient term can use actual directional shell bounds if their reached weights paid; no assumption a low operator Markov.

The remaining Δ part of (1), per actual ρσ, combines to

 E[Δ_t b_t Tσ μ + Δ_t Γ(μ,b_t)−b_t Γ(μ,Δ_t)]
 =〈Δ_t, b_t Lσ μ+2Γ(μ,b_t)〉ρσ
 =〈Δ_t,[Lσ,Mμ]b_t〉ρσ.

This removes the derivative of Δ but appears to require Lμ. Next exact time IBP removes that too.

## 3. Joint mismatch × mass-increment message, no Lμ norm

Actual ∂t Δ_t=−Lσ† Δ_t−2∇ℓσ·∇ C_t, ∂t b_t=Lσ b_t. Differentiate 〈Δ_t, μ b_t〉ρσ:

 ∂t〈Δ_t, μ b_t〉 = −〈Δ_t,[Lσ,Mμ]b_t〉 −2〈∇ℓσ·∇ C_t, μ b_t〉ρσ.

At endpoints Δ_h=0; b_0=D; Δ_0=(Pσ†_h−P−σ_h)D. Integrate, then exact parity mismatch Duhamel on Δ_0 and adjoint transfer. Use u=h−t. Obtain

 **∫₀ʰ〈Δ_t,[Lσ,Mμ]b_t〉ρσ dt
 =2∫₀ʰ〈∇ℓσ·∇P−σ,u D, [Pσ,h−u,Mμ] D〉ρσ du.** (2)

No Lμ, no derivative Δ, no conditional density denominator; μ commutator inside true forward low message is exact
 [Pσ,t,Mμ]D(x)=E_x^σ[(μ(X_t)−μ(x))D(X_t)].

Thus mismatch part of mass arrow requires actual mass increment correlated with propagated imbalance, not huge absolute radial mass. Constants m0 cancel exactly on both sides. By Jensen, for true stationary ρσ its Lp fee bounded by actual joint increment norm ||(μ_t−μ_0)D_t||_p (not necessarily small critical). This is minimally required physical high-shell radial feedback, still not known independently.

To make (2) an all-d_par pairing without dividing ρσ, take Z_{σ,u}=([Pσ,h−u,Mμ]D) ∇P−σ,u D. Exact
 〈∇ℓσ,Z〉ρσ=〈d_par,F·Π_grad[(1+σd_par)Z]−σ divρ_s Z〉ρ_s.
Together with V_s=P_sol(d_par F), equations (1)–(2) express complete original C_{D,μD} in three signed classes:
 - actual centered mass × solenoidal parity current on reached D-pair;
 - actual d_par weighted high-only mass gradient × reached imbalance angular/other derivatives;
 - actual parity-gradient mismatch × true finite-time mass increment commutator.
All vanish at constant μ (including bare r), and pure odd d_par=0 separately. This is stronger than generic radial norm and directly addresses user core signed b+c / low feedback path. However actual normalized high-shell mass increments, conditional angular regression and reached source pairing relative to physical p_B,J_B remain unpaid. No actual new observations, no assertion full five-frame bound or Gate D.

For term-by-term identities assume actual finite-R stationary moments and smooth form-domain for D,μ etc; polynomial source and known score tails justify weak/localized proof or retain equality of combined limits if individual weighted gradient norms not known. Do not convert to uniform upper from formal identities alone.
