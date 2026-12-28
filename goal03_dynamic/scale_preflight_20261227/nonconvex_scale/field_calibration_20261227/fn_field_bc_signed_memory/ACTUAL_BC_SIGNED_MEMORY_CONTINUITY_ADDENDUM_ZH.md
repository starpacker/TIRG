# b,c 固定 lag 的无高阶 L² remainder 与精确曲率消元

接 ACTUAL_BC_FINITE_GAP_SIGNED_MEMORY_ZH.md。原 actual orthogonal Q semigroup U_t, C_i=Q L e_i, signed memory k(t). No new physical path, no global gap. This is a conditional price, not paid numerical finite-gap sign.

For actual Q energy E_Q(u)=E||∇u||², centered Q dual ||·||_{-1,Q}. Let b_i=||Q L Q C_i||_{-1,Q}, finite if actual C_i∈H¹, concrete bound b_i≤sqrt(E C_i)+||T C_i||_-1 (true joint stationary symmetric/skew, no gap). For u(t)=U_t C_i−C_i, solve ∂u=QLQ u+Q L Q C_i, u(0)=0. Dirichlet energy and dual Young give
 d||u||²/dt+E_Q(u)≤b_i², so **||U_t C_i−C_i||₂≤sqrt(t)b_i**.
This avoids derivative ||L C_i||₂ (higher degree), permits actual directional H^-1 source estimate. Physical total-current bound b_i≤sqrt(E C_i)+||C_i v||₂ is a finite fallback not assumed small.

From exact forward-only memory formula (M), signed k(0)=−〈J D e_b,C_c〉+〈J C_b,D e_c〉, so
 |k(t)−k(0)| ≤ sqrt(t)[||D e_b||₂ b_c+||D e_c||₂ b_b]
     +∫_0^t |〈J U_{t−s}C_b,D U_s C_c〉| ds.
Here D e_i is actual finite-R parity-defect vector in joint Hilbert: even 2V_s∇e_i, odd 2∇d/s∇e_i; weighted parity score Fisher ensures its finite energy for polynomial e_i under actual tail domain, no uniform d-away-one assumed. More conservative interpretation can keep endpoint pairings in weak form if a particular moment unpriced. Inner signed form explicitly nonsingular in main report (P); no ||D|| operator norm.

With q(t) true scalar 2×2 transfer, H_q(t)=∫_0^t q, |q|≤t, exact
 F(t)/sqrt(detΣ)=a q(t)+k(0) H_q(t)+E(t),
 |E(h)|≤∫_0^h(h−t)|k(t)−k(0)|dt
 ≤ (4/15) h^(5/2)[||D e_b|| b_c+||D e_c|| b_b]
   +∫_0^h(h−t)∫_0^t |〈J U_{t−s} C_b,D U_s C_c〉|ds dt.
At h=.004 retained original detector. Since k(0)=F″(0)/sqrt(detΣ)−tr(A)a, define
 T_q(t)=q(t)−tr(A) H_q(t).
Then **F(t)=sqrt(detΣ) a T_q(t)+F″(0) H_q(t)+sqrt(detΣ) E(t)**.
If T_q(h)≠0, using two original allowed lags combination with coefficient T_q(2h)/T_q(h) cancels unknown F′ exactly, retaining certified actual curvature source; no linear or third derivative Taylor approximation. q built from determinant convolution of actual resolved R, invariant under R→Rᵀ, so it is a time-reversal-even transport coefficient (not a new orientation fit). Actual q values and source remainder not currently paid, hence no sign claim at .004.

This is a sharper concrete alternative to prior absolute F''' product and highest-degree source graph: all remaining fees are true low-current/Dirichlet residual and parity-defect transport, not L² of explicit degree-six derivatives. Still need independent Jp scaling of these signed actual source terms and readout normalization; no numerical high-order sweep, no new experiment, Gate D remains open.

Finite-R endpoint detail: ∇d/s=(s/2)(∇logρ_+−∇logρ_−), directly from d=(ρ+−ρ−)/(ρ++ρ−). Both actual log gradients have polynomial growth by restored Lipschitz logtail; s≤1. Thus D e_i odd polynomial-weighted norm finite, even V_s actual polynomial (expression d b1−∇h_s) likewise finite. No claim this bound uniform in R.
