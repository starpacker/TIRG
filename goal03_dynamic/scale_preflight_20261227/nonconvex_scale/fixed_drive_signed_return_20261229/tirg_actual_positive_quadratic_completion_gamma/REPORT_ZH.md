# Collaborator's global positive two-triangle completion: exact quotient diffusion ledger and no linear active noise loss

Integrates TIRG_Phase03_angular.md (collaborator 2026-12-29 07:35 UTC) into the actual original fixed-drive R≥4 signed angular return. Previous root linear completion used a rare cutoff for positivity; collaborator's second-order completion is globally positive. No new observation or physical acquisition.

Use collaborator real x=(x_b,x_c), W=||x||²/2, D=xᵀJ_0 x/2, odd triangle matrix M=M_d+M_e symmetric, M J_0=−J_0 M, y=Mx, 4Z=xᵀy, G=||y||², J_y=yᵀJ_0 y. Let z(t) deterministic interpolation, |z|≤|σg_R|, B=V_z+ℓ, α=D/B, ℓ>0. Collaborator
  V_z=W+4zZ+z²G=W/2+|| (I+2zM)x||²/4≥W/2.
Let ℳ_x denote derivative of y with respect to the true four real hidden quadratures of d,e, holding x fixed. It is a linear map from hidden noise coordinates, whose norm ≤C√W by the explicit complex multiplication matrices. These hidden and visible noises are exactly orthogonal in original physical model.

## 1. Exact complete carré-du-champ

The actual visible gradient of V_z is P_z x, P_z=I+2zM+2z²M². Hidden gradient is z ℳ_xᵀ(x+2z y). Expand without discarding terms:
  **Γ(V_z)=2W+16zZ+8z²G+8z³〈x,M³x〉+4z⁴||M²x||²
                    +z²||ℳ_xᵀ(x+2z y)||².**
The first line is exact x-gradient norm; final term is true hidden derivative, not fake independent triangle amplitudes. Using J_0 M anti-commutation and J_y=−xᵀJ_0 M²x,
  Γ(D,D)=2W, Γ(D,V_z)=2D−2z²J_y.
Consequently the exact quotient diffusion energy is
  **B² Γ(α)=2W(1−α²)−4ℓ α²
       +4z²(α² G+α J_y)+8z³ α²〈x,M³x〉
       +4z⁴α²||M²x||²+z²α²||ℳ_xᵀ(x+2z y)||².**
All terms *linear in z cancel identically*, even with positive endpoint regularizer ℓ. This strengthens the earlier linear-completion cancellation without needing any hidden rare positivity cutoff. Terms displayed as signed may not be independently nonnegative; the whole is a gradient norm. Since G≤4 H W and ||M||²≤2H (H=S_d+S_e), the hidden quadratic gradient term is ≤C z² W V_z, exactly compatible with the collaborator bound. For small z²H, the new corrections preserve their explicit active order; physical growth of H remains to control.

## 2. Exact angular quotient drift and actual bridge

The actual generator product rule gives Lα=(LD−α LB)/B−2Γ(α,B)/B. If q_t=P_t†U, p_t=P_{T−t}U with U=W+ℓ or other chosen genuine endpoint, differentiation of μ[q_t α_t p_t] yields the exact bridge identity of collaborator:
  d/dt μ[q_t α_t p_t]=μ[p_tq_t(∂tα_t+(LD−α LB)/B)+2q_t Γ(α,p_t)−2p_tq_t Γ(α,B)/B].
There is no independent quotient Itô noise cost if the last two terms are kept as 2p_tq_t Γ(α,log(p_t/B)). If both arms differentiating / time reversal, combine true q,p before absolute bounds (as collaborator eq.15). This normal form is only an analytic internal interpolation, not actual camera weighting. At z=0 endpoints same original power (ℓ chosen original readout positivity); actual U,p,q unchanged. No hidden measurement invented.

## 3. Specific remaining scale question

The collaborator positive square T_z=V_z G+D J_y=(zG+2Z)²+4Z²+A_b²+A_c²≥0 and cubic Young bound preserve the correct explicit vertex order. Root's global energy/path tails pay absolute H/R only. For **g² Q1/Q0** with Q0=E[WG+D J_y], Q1=E[H W G], a sufficient true physical condition is weighted hidden power and imbalance control, not merely radial concentration. Since y_b=(T_d+T_e)x_c, y_c=(T_d+T_e)^T x_b,
  T0=2S_b|y_b|²+2S_c|y_c|².
On event H≤R^(1−β1) and min(S_b,S_c)≥W R^−β2, we have g_R² H W G ≤ C R^(−β1+β2) T0. Need the **Q1-weighted complement** small relative Q0, e.g. true conditional normalized score and moment bounds. No proof from total energy alone, and designated local positive square cannot be declared full F(T) lower because the internal parameter z(t) leaves complete F invariant with compensating terms. This exact collaborator integration removes only explicit linear quotient gradient terms; true signed feedback and source ratio are still the remaining physical questions.

Gate D not passed, no new data, confirmation or Phase04.
