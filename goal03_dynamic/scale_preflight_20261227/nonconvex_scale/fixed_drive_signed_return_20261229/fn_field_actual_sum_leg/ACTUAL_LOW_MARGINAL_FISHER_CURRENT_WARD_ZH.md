# Actual fixed-drive relative marginal Fisher: exact high thermal Ward with only true radial current flux

Original M1 stationary fixed drive, single nonzero camera Fourier mode k (b or c), actual real quadratures q1,q2, S=|X|²=(q1²+q2²)/2, P=ES, engineering D=1. All conditional laws true active; no static calibration assumptions silently imported. Companion root tirg_actual_triangle_ratio_static_criterion/REPORT_ZH.md needs relative one-dimensional marginal Fisher P I≤R^{o(1)}; here exact sharper physical identity and precise debt, no new acquisitions.

## 1. Exact relative Fisher from radial nonlinear conditional regression

Translation enforces uniform complex phase. Actual stationary radial density w(S), λ(S)=−(log w)'=−E[Re(Xbar b_k)|S]/S (no net radial current in 1D marginal). Joint two-quadrature density=(2π)^−1 w(S), score −λ q. Per-coordinate joint Fisher I_pair=E[Sλ²]; true one-dimensional quadrature Fisher ≤I_pair by conditional Jensen (fixed conventional normalization). With size-biased probability ν(dS)=S w(S)dS/P, stationary radial score IBP Eν λ=1/P, so
  **P I_pair=1+P² Var_ν(λ).**
Define N_k=−u (φ³)_k/6+g β_k, drift b_k=−(K_k+r)X+N_k. R_N(S)=E[Re(Xbar N_k)|S]/S. Exact mean stationary subtraction gives λ−1/P=−(R_N−Eν R_N). Thus no bare mass K+r in excess Fisher:
  **P I_pair−1=P² Var_ν(R_N).**
Sufficient target Var_ν(R_N)≤P^-2 R^{o(1)}. This is an actual conditional nonlinear radial regression variation, not full-score Fisher (which has high-hidden conditional variance). No Gaussian assumption; actual conditional mass plus phase/cubic/active high-high terms must be combined before squaring.

Choose any high subset H disjoint camera mode, complete real Fourier pairs. Exact C_k cubic includes 3X Z_H, Z_H=||Y_H||², so split N_k=−(u/2)X Z_H+N_rem, and λ=K+r+(u/2) Zbar_H+R_rem with R_rem=−E Re(Xbar N_rem)|S/S. The weighted centering removes exactly Eν Zbar_H=E[S Z_H]/P rather than EZ_H. This is not static Hartree replacement. Need signed conditional variation of Zbar_H plus remaining terms jointly.

## 2. Exact hidden conditional high-energy Ward from actual radial current

For nonzero high K, A=Y_Hᵀ K_H^-1 Y_H, C_H=〈K_H^-1 Y_H,P_H φ³〉, U_H=〈K_H^-1 Y_H,P_H β〉 in real basis. Actual L A=2Tr K_H^-1−2Z_H−2r A−(u/3) C_H+2g U_H (uniform external H=0 original; if independent field only zero mode not in high subset). Let bar A(S)=E[A|S], and true conditional radial projected drift b_S=2+2Re(Xbar b_k). Exact conditional marginal generator ℒ_S=2S∂²+(2−2Sλ)∂ (instantaneous, symmetric under w, not actual multitime projected diffusion). Since Γ(A,S)=0, true stationarity for A f(S) gives distributionally
  E[LA|S]=−ℒ_S bar A +w^-1 (w C_A)',
  C_A=Cov(A,2Re(Xbar b_k)|S).
At phase-fixed representation X=√S, A independent S and translation invariant (high energy), so conditional density differentiation yields
  bar A' = Cov(A, ∂_S logρ|S)
         = S^-1 Cov(A,Re(Xbar a_k)|S), a_k=true full score in complex convention. Here derivative factor verified: real q=(√(2S),0), ∂_S= q·∇_q/(2S), q·score=2Re(Xbar a).
Therefore with true physical stationary current v=b−a,
  C_A−2S bar A'=2 Cov(A,Re(Xbar v_k)|S)=2 C_v(S).
As ℒ_S bar A=w^-1(2Sw bar A')', cancellation exact:
  **E[LA|S]=2 w^-1 (w C_v)'.**
No conditional thermal variance, hidden passive score, or active projector approximation. Also E[Re(Xbar v)|S]=0 from 1D zero radial current, so C_v=E[A Re(Xbar v)|S] but can be nonzero. Equivalent direct proof via full stationary Sρ+v·∇: symmetry and Γ(A,f)=0 make symmetric part vanish when paired with f(S), leaving actual current derivative. In pure passive Gibbs v=0, conditional E[LA|S]=0 pointwise. Smooth finite cutoff and polynomial domain justify weak derivatives by cutoff; true conditional flux derivative can remain distributional until L² proof.

Thus **true conditional high mass**
  Zbar_H = Tr K_H^-1−r bar A−u bar C_H/6+g bar U_H−w^-1(w C_v)'.
Combining with exact λ above and w'/w=−λ:
  **[1−(u/2) C_v] λ =K+r+R_rem+(u/2)[Tr K_H^-1−r bar A−u bar C_H/6+g bar U_H−C_v'].**
This is a true signed scalar identity, not assumed pointwise invertible. All leading bare thermal conditional variance cancels in coefficient. For comparison, directly splitting C_A=−uS Cov(A,Z_H|S)+C_rem would appear to generate positive screening (u²/4)S Cov(A,Z_H); but actual bar A' includes −u/2 same covariance, canceling it. Conservative phase/other terms cancel too when moving all flux λ terms. Only true current C_v remains, not sign-definite; even exact eigenshell A∝Z_H cannot imply C_v sign. Hence no artificial conditional stiffness from bare high mass.

## 3. Explicit relative Fisher debt after weighted centering

Use ν size-biased as in §1. Center conditional Ward in ν (denote centered by tilde):
  tilde Zbar_H = −r tilde Abar−(u/6) tilde Cbar_H+g tilde Ubar_H−tilde D_v,
  D_v=w^-1(w C_v)'.
If needed weighted mean Eν D_v=−E_w C_v/P, by boundary integration under true tails (or cutoffs). The constant high kinetic trace cancels entirely. In particular exact relative Fisher excess is
  P² || (u/2)[−r tilde Abar−(u/6) tilde Cbar_H+g tilde Ubar_H−tilde D_v]+tilde R_rem ||²_{L²(ν)}.
This signed joint conditional source—not full-field mass variance—is new quantitative target. Could alternatively bound (right side of scalar coefficient equation minus coefficient/P) divided by coefficient in L²(ν), but requires true lower (or weighted inverse) of 1−u C_v/2 and conditional derivative C_v'. No such bounds follow from archived full-field radial concentration, static correlation length or mean calibration. Known full mode score O(R), powers lower cR^-2, and high total energy O(R) permit much larger conditional regression variance than P^-2 subpower. Actual stationary mean identities only constrain Eν λ, not its variance; low source phase terms and current flux can correlate with camera amplitude. The conditional high Ward removes leading mass constants but leaves signed renormalized thermal/quartic combination and actual current derivative. This is the minimal distinct physical directional price versus full conditional score variance; no proof subpower Fisher supplied.

Accordingly root triangle ratio condition3 remains unverified (as do other independent critical static assumptions where not proved). No new measurements or Gate D claim.
