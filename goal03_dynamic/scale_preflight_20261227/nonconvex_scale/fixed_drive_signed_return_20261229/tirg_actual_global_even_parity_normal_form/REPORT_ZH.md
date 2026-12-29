# Original M1 global parity-even normal form: cancels all bare quadratic active kinetic vertices, not just the two visible triads

Original physical Fourier hard cutoff P, σ fixed drive, same A/B cameras and frame spacing. Define the actual internal involution Rφ(r)=−φ(r+π e_x) (half period in x). Let P_E and P_O be the orthogonal projections to R-even and R-odd physical modes, i.e. odd and even k_x respectively. A and common b,c are E; B third e=c−b is O, and hidden sum d=b+c is O. Write ψ=P_Eφ, χ=P_Oφ. These are actual analytic projections, not new observations. Physical K=−Δ=9|k|², ∇ scaled consistently. R exchanges drive signs, and cubic potential respects the parity. The true real Brownian noises of E and O are independent.

## 1. Exact parity block and commutator of the original vertex

The actual field drift equations are
  Lψ=−Kψ−rψ+T_E+σg B_E,
  Lχ=−Kχ−rχ+T_O+σg B_O,
  T_E=−(u/6)P_E(ψ³+3ψχ²), T_O=−(u/6)P_O(χ³+3χψ²),
  B_E=2P_E(∇χ·∇ψ), B_O=P_O(|∇ψ|²+|∇χ|²).
Let A=P_E M_χ P_E on E (selfadjoint). Fourier multiplication identity gives
  **B_E=[A,K]ψ+P_E M_{Kχ}ψ.**
The first operator is skew-adjoint, coefficient (K_p−K_k)χ_{k−p}; the second is selfadjoint, coefficient K_{k−p}χ_{k−p}. The instantaneous skew contribution to total even power ||ψ||² vanishes exactly; its exchange between any two even Fourier modes has opposite signs and is zero for equal K. No claim total active drift reversible: the symmetric term and true conditional odd modes remain.

For original b,c (K_b=18,K_c=45, K_e=9,K_d=117), coefficients to the two real triads are precisely 2(27+117)=288, 2(−27+117)=180 for d, and 2(27+9)=72, 2(−27+9)=−36 for e. Thus common power difference is the same bare skew coefficient for both hidden sum and visible difference, while common power sum carries K_q. This recovers the collaborator's exact reported triad matrix and its normal form as a sector of a global parity-even identity, not a special two-mode ansatz.

## 2. Global actual quadratic normal form

Define the actual even field observable
  **Y=ψ+σg P_E(χ ψ).**
The product noise cross Γ(χ(r),ψ(r)) vanishes pointwise because the physical E/O projections of Brownian motion are orthogonal. There is no stochastic derivative of an independent fake odd field. Since P_E commutes with K and K(χψ)=(Kχ)ψ+χKψ−2∇χ·∇ψ on the ambient torus, the exact generator identity is
  **(L+K+r)Y=T_E−σg r P_E(χψ)
       +σg P_E(T_O ψ+χ T_E)
       +g² P_E(B_O ψ+χ B_E).**
In other words EVERY bare quadratic active E vertex, for all allowed pairs and original cutoff, cancels via the actual kinetic product identity. This does not require small g, Gaussian reference, a weak-drive truncation or any assumption about χ. The nonlinear thermal and mass corrections and both true g² terms are kept. No projector difference was discarded: all products are projected at the exact indicated level, and the cancellation is between the same P_E(∇χ·∇ψ).

## 3. Exact noise and endpoint debts

Y is an observable, not a new physical simulator. The original derivative matrices are
  D_E Y=I_E+σg A,  D_O Y=σg C, C=P_E M_ψ P_O.
Consequently the actual carré-du-champ matrix of Y is
  **Γ(Y)=(I_E+σg A)²+g² C C^T.**
The linear σgχ noise term, g² quadratic terms, and the original camera endpoint ψ=Y−σgP_E(χψ) remain. They cannot be replaced by identity noise or a camera reading Y. No global invertibility of the polynomial map assumed.

The new actual full quartic-energy tail does control the correction: P_E,P_O are (I±R)/2, L⁴ contractions (R is sign and spatial translation). Thus ||Y−ψ||₂≤|g| ||χ||₄||ψ||₄≤|g| Q4^1/2, and is O(√R) on an overwhelmingly likely actual path. This is physical normalized O(1) with fixed small drive coefficient, not a proved relative negative power for a critically normalized low mode. It licenses a physical small-coefficient comparison only with all residuals and noise retained.

The new target is the true parity-even signed movie covariance of the remaining mass/thermal and g² cross terms plus the state-dependent noise and endpoint correction, rather than repeating the bare kinetic triad loop. The hidden sign-saturation and posterior-product H¹ proofs still need actual r_s,r_t and between-history residual; this global identity does not by itself bound them by p_B J_B. Gate D not passed, no new physical acquisition, confirmation or Phase04.

## 4. Full parity extension and the true zero-mode Itô source (not independent field calibration)

The same algebra extends to the odd block if its actual Itô trace is retained. For the physical field observable V=φ+(σg/2)P φ², Γ(φ(r))=N (complete real Fourier modes), and
  (L+K+r)V=−(u/6)Pφ³−(σg r/2)Pφ²−(σg u/6)P[φ Pφ³]
                      +g² P[φ β]+σg N e_0.
Its E projection is exactly Y above because P_E φ²=2P_E(χψ), and P_E e_0=0. The O projection contains the genuine σgN constant Itô source. In particular V_0=X0+(σg/2)Z and
  **L V_0=−r V_0−(σg r/2)Z−(u/6)∫φ³−(σg u/6)Q4+g²〈φ,β〉+σgN.**
This gives an explicit physical volume-scale zero-mode source σgN=O(R^(5/2)) in engineering units, whose stationary balance still includes mass, quartic and active cross terms. It is consistent with the separate hidden thermal sign-classifier result but is not a proof of original magnetization scaling or a field calibration. An external field H in the original X0 drift would add H(1+σg X0) to this transformed equation, not merely replace σgN by σgN+H as a constant. Original zero-field and separately approved conjugate-field/mass branches remain strictly distinct.
