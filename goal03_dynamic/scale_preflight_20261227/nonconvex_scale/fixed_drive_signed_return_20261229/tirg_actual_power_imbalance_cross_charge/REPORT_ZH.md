# Actual L of low power imbalance: cross-charge thermal feedback cancels, active source selects exactly the jointly canceled triads

Original M1 fixed g (sign changes consistently), common b=(1,1,0), c=(1,2,0), d=c−b and k=b+c; k retained R≥4. All dynamics outside b,c retained; no new detector or experimental change. Write φ=φ_L+φ_H with φ_L=X_b e^{ibx}+barX_b e^{-ibx}+X_c e^{icx}+barX_c e^{-icx}, S_b=|X_b|²,S_c=|X_c|², W=S_b+S_c,D=S_b−S_c. Normalized torus, real quadratures x_i=(√2 Re X_i,±√2 Im X_i), E_i=x_i·∇_{x_i}, Γ=∇·∇. True potential H=½〈φ,(K+r)φ〉+(u/24)∫φ⁴; all φ_H may include low outside and high modes. Let h_q=∫φ_H² e^{-iqx}, Z_H=h_0.

## 1. Exact original mixed quartic tensor, resolved into its four nonzero charge pairs
Define A_b=Re(h_{−2b} X_b²), A_c=Re(h_{−2c} X_c²), A_+=Re(h_{−k} X_b X_c), A_−=Re(h_{−d} X_c barX_b). Direct Fourier product (all other frequencies integrate to corresponding h_q) gives
  H_2=(u/4)∫φ_H² φ_L²
      =(u/2) W Z_H +(u/2)(A_b+A_c)+u(A_++A_−).
Passive gradient contribution to L S_i is −E_i H. Since E_b and E_c both give coefficient 1 on **both** cross terms A_±, they cancel exactly from the power imbalance:
  **(L D)_H2=−u Z_H D−u(A_b−A_c).**
  (L W)_H2=−u Z_H W−u[A_b+A_c+2A_++2A_−].
This is not an expectation, closure, weak approximation or Gaussian estimate. It holds at each actual full state, even if low outside modes correlate arbitrarily with b,c. In particular the dangerous thermal quadratic terms at precisely the visible difference d and hidden sum k do NOT enter instantaneous imbalance forcing. They still enter radial W, and external-coordinate propagation, so this does not pay all feedback.

The pure two-mode quartic has no nontrivial length-four resonance since b,c are linearly independent: ∫φ_L⁴=6S_b²+6S_c²+24S_b S_c.
  H_4=(u/4)(S_b²+S_c²)+u S_b S_c,
  **(L D)_H4=−u W D**,  (L W)_H4=−u(W²+2S_b S_c).
Thus direct pure-low cross quartic also cancels in imbalance, leaving only common homogeneous damping.

## 2. True kinetic terms and exactly paired active legs
K_b=18,K_c=45. Difference of kinetic terms is −63D+27W, and difference of diffusion constants vanishes. Previously checked actual direct active bare contributions:
  (L S_b)_direct=288g Z_+ +72g Z_−,
  (L S_c)_direct=180g Z_+ −36g Z_−,
  Z_+=Re(X_k barX_b barX_c), Z_−=Re(X_d X_b barX_c).
Therefore the active imbalance source is **108g(Z_++Z_−)=108g ZΣ**, whereas the radial source is 252g ZΣ+216g ZΔ (ZΔ=Z_+−Z_−). This is exactly the joint sum coordinate in the earlier physical identity for LZΣ: naked direct S_b S_c cancels between sum and difference triads. It is NOT necessary to separate them into unsigned high leg norms when estimating the imbalance.

Let H_1=(u/6)∫φ_H³ φ_L, H_3=(u/6)∫φ_H φ_L³ and B_other^D,B_other^W be actual remaining active drift contributions from all triangles not the displayed two. Then the original full generator satisfies:
  **L D = −[63+2r+u Z_H+u W] D+27 W
             −u(A_b−A_c)−(E_b−E_c)(H_1+H_3)
             +108g ZΣ+B_other^D.**
  L W = −[63+2r+u Z_H+u W] W+27 D+4
             −2u S_b S_c−u[A_b+A_c+2A_++2A_−]
             −(E_b+E_c)(H_1+H_3)
             +252g ZΣ+216g ZΔ+B_other^W.
All terms exact at original physical parameters, including potentially negative or compensated common mass. The remaining cubic-in-field H_1,H_3 and all other active triangles are not assumed small. For R3 omit k if absent, so joint ZΣ=Z_− and its prior paired cancellation is not claimed.

## 3. Consequence for real measured two-power arrow and next bound
Actual antisymmetric common power response
  F_bc(h)=½ E[D_0 W_h−W_0 D_h]
         =E[W_0 W_h(R_b(0)−R_b(h))], R_b=S_b/W.
Thus the **same measured antisymmetric observable** has one imbalance source that simultaneously (i) removes the cross-charge quadratic *passive* feedback exactly, and (ii) selects the summed *active* triangle coordinate in which the common observed direct product cancels. This is stronger than a separate trace-free tensor norm and makes a specific joint signed cancellation for true original physical low feedback. But the cross-charge passive forcing in W and its conditional covariance with D, and true H_1,H_3/other active terms, still feed back across time. Uniform critical signed propagation of these residuals with actual detector p_B J_B remains open; dividing by W removes the common instantaneous mass but introduces angular/radial coupling. No inference from bare D damping (r can cancel high mass) and no replacement by a Markov two-power process. Gate D not passed, no physical acquisition.
