# Integrate collaborator's Sylvester kinetic identity: full-state normal form removes both explicit bare triangle drives and yields signed feedback equation

This uses the collaborator's exact identity in TIRG_Phase03_hidden_return.md (Appendix 1, A_map=−e_W e_Σᵀ, C=4σg(A_map A_z−A_x A_map)), together with our actual double-operator and variable mass proof. Original real fixed-drive M1, R≥4, original observed power D,W, actual common μ=2r+V (possibly negative, random), all true residuals retained. No extra measurement or approach substitution.

Actual block
 LX=A_x X−μ X+C Z+R_x,
 LZ=A_z Z−3μZ/2−108σg e_Δ B0+R_z,
 X=(D,W), Z=(ZΣ,ZΔ), B0=SbSc,
 A_x=[[-63,27],[27,-63]], A_z=[[-126,-54],[-54,-126]],
 C=σg[[108,0],[252,216]].

## 1. Exact analytic normal coordinate from collaborator's intertwiners
Define Y=X−4σg A_map Z=(D,U) with U=W+4σg ZΣ. This is a full-state analytic coordinate, NOT a new detector or measured total power. Using L on actual polynomial components, constant matrices commute, and A_map e_Δ=0, obtain
  LY=(A_x−μ)Y+2σg μ A_map Z+R_x−4σg A_map R_z.
Explicitly
  **LD=−(63+μ)D+27 U+R_D,**
  **LU=27D−(63+μ)U−2σg μ ZΣ+R_W+4σg R_Σ.**
Both direct triad driving coefficients vanish, not merely pathwise short-time cancellation; no direct ZΔ / B0. The remaining mass mismatch acts only in U row and hidden true residuals remain. Works for random μ and any actual common mass decomposition; unlike high-positive killed expansion, no sign required. U need not be nonnegative, do not use as path weight.

Original measured F_bc=½ C_{D,W}(h), and exact
  **F_bc=½ C_{D,U}(h)−2σg C_{D,ZΣ}(h).**
Thus the normal form does not remove the original observation return: the explicit ZΣ correction must be paid with actual detector. This combines directly with earlier same physical source where C_{D,ZΣ} bare SbSc cancels; no hidden term reconstructed from visible powers.

## 2. True signed feedback equation: symmetric kinetic mixing disappears before norms
Let R_1=R_D and R_2=R_W+4σg R_Σ−2σg μ ZΣ, true actual state variables. Write F_Y(h)=½[〈D,P_h U〉−〈U,P_h D〉] in actual stationary law of same arm; T=current v·∇, L†=L−2T. Differentiate once using right L and once using left L†, then average. The symmetric kinetic mixing 27(A diagonal cross) terms exactly cancel. The result:
  **F_Y' = −63 F_Y
     −¼ E[(μ_0+μ_h)(D_0 U_h−U_0 D_h)]
     +¼[〈D,P_h R_2〉−〈U,P_h R_1〉+〈R_1,P_h U〉−〈R_2,P_h D〉]
     −½[〈T D,P_h U〉−〈T U,P_h D〉].**
Here no closure of (D,U), actual full semigroup; all terms exact. If μ constant, the mass term is −μ F_Y; for random μ its variable component is a **time-symmetric endpoint mass weight multiplying the same antisymmetric area**, not an independent radial forcing. A constant mean may be split exactly. The residual bracket is [C_{D,R2}−C_{U,R1}]/4, a true pair of signed correlations, not two independent large radial norms. Current term remains actual and couples to the normal-form hidden U.

Thus direct radial K_W contribution emphasized by collaborator is not estimated in isolation. Symmetric kinetic coupling, actual scalar mass and residual currents now organized in an exact measured-arrow relation. The physical bare mass may cancel through nominal compensation but not assumed small; signed area-mass covariance and actual low/phase feedback still unpaid. This routes the original issue of future total-power response weighted by initial angular D/W into a true signed normal-form covariance equation plus explicit C_{D,ZΣ} term. No R-uniform upper, p_BJ_B or Gate D claim. No new physical data.
