# B06 — actual low→high→low tangent memory of a movable outer shell is small
2026-12-30. Original fixed-drive zero-field true stationary M1. Follow-up to actual time-window low-block restoring theorem 1ec70383db4e2ce0711bb8f9483716f1e2d8095c. This is an exact elimination of the linearized dynamics on the actual physical path, not frozen-high conditional stationarity. It bounds a movable-shell return, **not the sum of all hidden feedback** or P(H_m).

## 1. Exact time-dependent Schur memory on original path
Let B(t)=b'(ψ_t) be the full actual Jacobian,
 Bv=9D_sp²v−τ v−Π(ψ_t²v)/6+2a Π(D_spψ_t·D_spv).
Fix finite low block E_K of integer modes |k|≤K independent of R; Π_K projector. Choose deterministic symmetric shell P in original outer contracting annulus, as in B10/Agent3 movable-shell scope. The true B(t) obeys
 ⟨x,P B(t) P x⟩≤−κ||x||² for x∈P,
 uniformly along the entire original path (κ>0 in that scope; no low-field speed assumption). Let U_P(t,s) solve ∂t U=P B(t)P U, U(s,s)=I. Then ||U_P(t,s)||≤e^(−κ(t−s)) exactly by quadratic derivative, even though actual B changes in time and is nonsymmetric.

In the full tangent equation, solve the P component by variation of constants and return it to its complement Q=I−P:
 \.z_Q=Q B(t)Q z_Q+Q B(t)P U_P(t,0) z_P(0)
       +∫₀ᵗ Q B(t)P U_P(t,s) P B(s)Q z_Q(s)ds .
No replacement of Q history by only E_K. The direct E_K→P→E_K block kernel is
 M_P(t,s)=Π_K B(t)P U_P(t,s) P B(s)Π_K .
This is precisely one true hidden return; its norm can be dominated independently of the sign or phase of the matrix.

## 2. Actual uniform row/column energy bound across disjoint shells
For each fixed low unit basis vector e_i of E_K define
 C_P(t)=||P B(t)Π_K||_HS², R_P(t)=||P B(t)^* Π_K||_HS².
The star here is the real spatial transpose of the Jacobian, not stationary adjoint. Since P has no low modes, kinetic and τ terms drop. Explicitly
 P B e_i=P[−ψ² e_i/6+2a Dψ·D e_i],
 P B^* e_i=P[−ψ² e_i/6−2a div_sp(e_i Dψ)].
Because ||e_i||∞ bounded, ||D e_i||∞=O_K(R^-1), and ||D_sp²ψ||₂≤||ψ||₂ on original ball, each full unprojected row/column norm squared ≤C_K(Q+Z), where Q=∫ψ⁴ and Z=∫ψ². No Lp norm of sharp projector used. Therefore for any disjoint shells P_j disjoint from E_K,
 **Σ_j E C_Pj + Σ_j E R_Pj ≤ C_K**
 by Parseval and actual stationary fourth moment. For any finite nonnegative path weight W_* measurable at any time, the pointwise sum obeys the same bound with Q+Z inside the expectation; no independence.

Now take the collaborator's annulus composed of N_s≍R/w disjoint width w shells, each with the same deterministic contraction (w may be fixed or in their smaller proven growth range). At least half the shells have E C+E R≤2 C_K/N_s. Select one predetermined shell depending on stationary norms and R, not on a realized trajectory. Then for t≥s,
 E||M_P(t,s)||_op ≤ e^(−κ(t−s)) sqrt(E R_P(t) E C_P(s))
 ≤C_K (w/R) e^(−κ(t−s)),
 by stationary Cauchy and exact actual U_P bound. Thus
 **∫₀∞ E||M_P(t,t−u)||_op du ≤ C_K w/(κ R).**
This is a true average memory return integrated over lag, not an assumed high-band static relaxation. It proves the dynamic *direct return* through at least half movable shells is negligible for fixed low directions. It does not declare any specific fixed sharp boundary has this bound.

## 3. Actual critical weight retained, finite windows
Suppose a candidate with standardized EW⁴=O(S²), W=q−Eq,S=Var q, and true uniform high radial moments, on a fixed finite physical window [0,T]. For each disjoint P_j use nonnegative weighted energy
 E_j(T)=∫₀ᵀ E[W(0)² (C_Pj(t)+R_Pj(t))]dt .
Pointwise Parseval and Cauchy with E W⁴ and actual radial powers give Σ E_j≤C_K T S, irrespective of dependence of W(0) on the evolving field. A deterministic shell among at least half satisfies E_j≤C_K T S w/R. The memory kernel inequality, now with exactly the same W(0)² in both factors, yields
 ∫₀ᵀ∫₀ᵗ E[W(0)² ||M_P(t,s)||] ds dt
 ≤∫∫ e^(−κ(t−s)) sqrt(E W(0)² R_P(t) E W(0)² C_P(s)) ds dt
 ≤κ⁻¹ sqrt(∫ E W(0)² R_P(t)dt ·∫ E W(0)² C_P(s)ds)
 ≤C_K T S w/(κ R).
The middle bound is Young convolution L² operator bound; no independent weight division, no replacement by its unweighted average. One shell can satisfy simultaneously §2 and §3 by adding the appropriately normalized nonnegative budgets before selecting. Hence the direct weighted shell memory is genuinely o(S) on fixed windows for w/R→0. This may be used in the quadratic/linear feedback ledger when a term is identified with this actual tangent return; **a covariance of an arbitrary nonlinear observable is not automatically the tangent kernel**.

## 4. Explicit fixed-annulus whole-block criterion
If P is the entire fixed-proportion outer annulus on which B10 proves the same contraction for all vectors, the exact U_P and memory formulas hold with no narrow-shell rank cost; no posterior conditioning was used here. Then the actual upper is
 ∫₀∞ E||M_P(t,t−u)||du ≤κ⁻¹ sqrt(E||P B^*Π_K||_HS² · E||P BΠ_K||_HS²).
Both energies express genuine one-time mode projections ψ² e_i and div(e_i Dψ), not a global full Jacobian norm. This provides a concrete signed-memory debt for fixed physical shell if directional spectral mass can be proved small. Our Parseval only bounds their sums, not smallness in the entire annulus; it cannot remove the fixed cutoff surface by selecting a movable shell.

## Scope and next
Together with 1ec7038, the fixed finite low block has genuine negative-mass projected restoring and one contracted shell's actual direct return can be paid even in a critical weight. But multiple shell interactions, cross-block memories through Q\E_K, and low-momentum modes just outside K (no uniform gap) remain. Cannot sum individual elimination kernels as if mutually independent: U_P would change upon simultaneous elimination. No full tangent gap, no H_m growth bound, no conclusion about original critical existence. The stronger next step is a simultaneous Schur return of a band with actual spectral energy bounds, rather than treating a moving shell as the whole hidden space. Gate D remains OPEN.
