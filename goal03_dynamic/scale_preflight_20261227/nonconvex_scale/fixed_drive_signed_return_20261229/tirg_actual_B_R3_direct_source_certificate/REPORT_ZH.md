# Original actual R3: a strict positive direct visible-triangle angular source, certified from existing true density and power bounds

**New actual finite-box result**, no new physical integration, no confirmation, no physical witness change. Scope is only the visible selected bare triangle component of stationary angular drive sign Ward; true hidden active/anisotropic corrections and detector inverse still needed for p_B lower magnitude. Existing qualitative p_B>0 at R3–6 is separate.

Recover previously verified original R3 positive-arm reference Gaussian γ with q_i=K_i+2.974, zero-mode shift .824, true density radius ||dρ_+/dγ−1||₂²≤.1807880010842570 from actual archive (see fn_history_original_typical/bc_actual_small_source/ACTUAL_BC_STATIC_SIGNED_SMALL_WICK_BOUND_ZH.md). The archived original actual power intervals from independently verified collaborator certificate (fn_history_ama_sources/ACTUAL_AMA_TRIAD_SOURCE_IDENTIFIABILITY_ZH.md) are
  P_e∈[.083712,.083830], P_b∈[.047734,.047763], P_c∈[.020851,.020855].
These are the original zero-field continuous active arm, not new conjugate-field calibration or discrete-MH endpoints. Under field inversion these powers and all following even direct sources are unchanged, so their actual ρ_s expectations equal their positive-arm expectations. γ is only an analytic comparator, not the actual stationary law.

## 1. Why the existing radius alone is provably insufficient
Visible direct triangle preserves I1=S_e+3S_c and I2=S_b+2S_c, and its real-coordinate drift divergence is zero. In γ, actual visible reference modes have independent exponential powers with rates λ=(11.974,20.974,47.974). Construct an abstract reference ν that agrees with γ elsewhere but replaces λ_c by λ'_c=3λ_e+2λ_b=77.87. Its visible density ∝exp(−λ_e I1−λ_b I2) is invariant under the isolated direct visible triad. Therefore Eν[β_triangle·∇f]=0 for all legal f. Yet
  χ²(ν||γ)=(λ'_c−λ_c)²/[λ_c(2λ'_c−λ_c)]
             =223442704/1292491521≈.1728775008343
  < .1807880010842570.
Thus original density radius alone cannot certify a strict positive direct-source sign for *any* visible test. ν is not a solution of actual M1 and violates the actual tight c-power bounds; it is purely an exact proof of insufficiency of this isolated norm certificate. This motivates use of actual moment constraints, rather than assuming Gaussian phase or powers.

## 2. Homogeneous odd test using actual triad invariants
Q=I1+I2=S_e+S_b+5S_c, Z=Re(X_e X_b barX_c), I=Im(X_e X_b barX_c). Direct triangle preserves Q,I1,I2 and I (direct derivative of complex Z+iI is real). Define ξ=I1/Q−1/2 and η=1000 I²/Q³, both even homogeneous angular invariants. Fix the rational polynomial
  w(ξ,η)=1−.119η+.009η²+1.377ξ+.033ξη−7.054ξ².
The analytic angular odd f=Z Q^−3/2 w(ξ,η) uses unchanged original visible x and has bounded values. Its radial common mass exactly cancels. **Direct source β_triangle·∇ f=18 G** with
  G=w(ξ,η) (2S_e S_c−S_b S_e+3S_b S_c)/Q^(3/2).
Coefficients were proposed by deterministic reference angular Gram optimization with existing power constraints, then rounded and frozen rationally; the following certificate proves exact inequalities for this one test. No fit to new physical data, hidden law or test outcome, and no alteration of the physical gate.

## 3. True mean lower by projecting the certified density radius away from actual power constraints
Let M=Eγ G, C_i=Covγ(G,S_i), a_i=λ_i² C_i, and V_perp=Varγ(G)−Σ λ_i² C_i², since independent exponential reference powers have variance 1/λ_i². Decompose G=M+Σ a_i(S_i−1/λ_i)+G_perp. The original actual density radius implies
  **E_{ρ_s} G ≥ M+Σ a_i (P_i−1/λ_i)−σ sqrt(V_perp)**
using conservative σ=.425192 with σ² above the archived true upper. Bound each actual P_i over its certified interval. This uses the complete original actual density ball only on the orthogonal residual, not repeated absolute norm of each power.

Exact certify.py: write S_i=T z_i/λ_i where T∼Gamma(3) and z uniform Dirichlet(1,1,1), independent; true reference phase factors sin^(2j) average exactly binomial(2j,j)/4^j. Radial moments E√T=15√π/16, E T=3 and E T^(3/2)=105√π/32. Q/T is a linear z form with max q_m=5/λ_c, write Q/T=q_m(1−Σ d_i z_i), 0≤d_i≤dmax<1 and d_c=0. Positive binomial series truncated at N=120 with explicit geometric upper tail. Every angular polynomial moment uses exact rational Dirichlet moments
 E z^m=2Π m_i!/(|m|+2)!.
Efficient exact recurrence for coefficients of (1−d_e t)^−(m_e+1)(1−d_b t)^−(m_b+1) computes each series; square roots bounded by integer sqrt with rational enclosure, π by exact Machin alternating arctan intervals. All inequalities computed rationally, final floats merely display, outward rational intervals included in JSON. No Monte Carlo or nominal quadrature in certifier.

Result (rounded displays):
 M≈.00934067106687,
 Eγ G²≈.001011420902703,
 orthogonal residual std upper≈.02090764267664,
 actual power moment correction lower≈−.00003404731515.
The exact lower bound exceeds **.0004**; therefore
  **E_{ρ_s}[β_triangle·∇f] > .0072**, and for physical g=.02 the weighted direct term >.000144 in original engineering units (not an observed arrow norm).

The ordinary test w=1 does not yield a positive sign from the same radius/power projection (nominal residual margin was negative); the chosen invariant angular weight makes a strict certified direct-source contribution. This is a real finite-R bound, not a Gaussian prediction. Because the hidden active R_act and static parity-coupled H_an source still enter the exact stationary angular Ward, they can cancel this contribution and must be priced. No p_B magnitude, finite-power critical family, Jp domination or Gate D PASS follows solely from this result. The useful next step is to pay the **specific** hidden residual for this mass-free invariant test with actual source/conditional bounds and detector inverse. No new physical data.
