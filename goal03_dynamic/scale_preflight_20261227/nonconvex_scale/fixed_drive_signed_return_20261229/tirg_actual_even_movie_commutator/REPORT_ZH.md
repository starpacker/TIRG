# Original complete camera movie: exact parity-even active insertion commutator (no transformed simulator)

Original sign σ, fixed physical active M1 and stationary law ρσ, fixed physical frames h=.004. Builds on actual global even-sector normal form. This extends the cancellation from coordinate drift to arbitrary smooth reached test and the complete original detector-multiplied path kernel. No new observation, no altered noise or global invertibility assumption.

E/O projections as before, ψ=P_Eφ, χ=P_Oφ, a=σg, A=P_E M_χ P_E, C=P_E M_ψ P_O. Let n=(a P_E(χψ),0) in E,O state coordinates, and X=n·∇ the analytic derivation (not physical simulator state X). Actual full drift b=b_K+b_r+T+a B with b_K=−Kφ, b_r=−rφ, T the exact full thermal drift and B the exact active vertex. Let B_E=2P_E∇χ·∇ψ, and define ℒ_E=a B_E·∇_E, the bare even active insertion.

## 1. Exact actual generator commutator

For smooth f, [L,X] f = (Dn b−Db n)·∇f+2 Σ_{i∈E,j} ∂_j n_i ∂_ji f because Δn=0 (independent even-odd quadratic product). The kinetic coefficient is
  Dn b_K−Db_K n=−a B_E in E, zero in O,
by K(χψ)=(Kχ)ψ+χ Kψ−2∇χ·∇ψ and commuting original K,P_E. Mass coefficient is −r n. Define exact residual operator
  ℛ = [−r n + Dn T−DT n + a(Dn B−DB n)]·∇
       +2a A:Hess_EE +2a C:Hess_EO.
Here Dn T O part is zero, while −DT n can have O component; all retained.
  **[L,X]=−ℒ_E+ℛ.**
This is a differential identity on original physical variables, including the second-order state-dependent diffusion commutator. In particular the first-order drift cancellation alone is not a signed physical generator identity. The actual reverse generator L†=L−2v·∇ obeys [L†,X]=−ℒ_E+ℛ−2[(v·∇),X], or write its true stationary-score version: same kinetic term, opposite aB commutator and +2[(∇log(ρσ/μ)·∇),X]. No independent assumption on reversal.

For actual full semigroup P_h, differentiate P_{h−t} X P_t:
  **∫₀ʰ P_{h−t}ℒ_E P_t dt
      =−[P_h,X]+∫₀ʰ P_{h−t}ℛ P_t dt.**
This exact operator Duhamel uses the original active propagator on both sides, not a passive or changed-coordinate dynamics. Valid first for smooth localized tests and then actual Gaussian frame messages by finite-R moment/smoothing regularization; keep the actual sign arm and stationary derivative.

## 2. All original detector exposures retained

Let M_j multiplication by actual original detector likelihood m_j(y_j|φ) (or smooth bounded cylinder messages) and K_y=M_0 P_h M_1⋯P_h M_4. For the four-gap linear insertion sum I_E replacing one P_h by ∫P_{h−t}ℒ_E P_t,
  I_E=−[K_y,X]+Σ_{j=0}^4 K_y([M_j,X])+Σ_{gaps}K_y(∫P_{h−t}ℛ P_t).
Here K_y(replacement) means exactly the original surrounding multiplication and propagators, no reordering. Since [M_j,X]=−M_{X m_j} and X1=0, take physical stationary expectation on 1:
  **Eρσ I_E 1
     =−Eρσ[(div_ρσ n) K_y1]
      −Σ_j Eρσ K_y(M_{X m_j})1
      +Σ_gaps Eρσ K_y(∫Pℛ P)1.**
The first term is actual stationary score, not zero. Explicit div_ρ n=a N_E X0+n·∇_E logρσ since Σ_{i∈E} e_i²=N_E. The second is the derivative of the actual original detector response, not a reading of the new normal coordinate. For a linear Gaussian frame mean D_E ψ, derivative X m_j=(D_E n)·Σ^−1(y_j−D_Eψ)m_j (sign fixed by actual likelihood). The third contains real noise Hessian and nonlinear/active drift residuals. This is exact even at finite drive; no need truncate a perturbation series. It treats a **single inserted bare-generator term** in each actual reached gap, not the entire directional density as merely the insertion; multiple interactions and other physical responses remain.

The passive coordinate terms and their induced density change have the exact cancellation in collaborator ACTUAL_EVEN_NORMAL_FORM_CURRENT_METRIC_ZH.md. In actual active law the genuine sign-odd/even score and projected current remain. A fixed detector movie is generally not invariant under X, so endpoint terms cannot be dropped. To advance Gate D, combine true forward/reverse signed sums of this formula before bounding, retaining common R parity, actual U/W posterior product and hidden-label innovations. The ℒ_E alone is now removed from the *reached* insertion ledger by exact endpoints plus residuals; it is not proof that all original C_o+D_o or the g² competitor vanish. No data, confirmation, Phase04.
