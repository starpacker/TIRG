# Actual B-camera parity inverse price, and a precise criterion for the full signed movie source

Fix the original physical critical arm, fixed h=.004 and the original two cameras. This is a source-only inequality, not a change of estimator or a new calibration. In the preceding exact four-gap parity telescope r−f=E_s[d Ψ_y], put S_O(x)=−½∫ O(y) Ψ_y(x)dy for any bounded common-leg movie test O: E[ε O]=〈d,S_O〉_{ρ_s}. The same applies to a normalized test on camera A, with its exact camera-specific Ψ (not replacing A by B). We require the relevant L² source domain, or the corresponding localized weak limit; no uniform tail conclusion follows without proving this domain.

## 1. Actual detector contraction on hidden parity
At an original frame (say time 0), X_0 in mixed steady state ρ_s, the stationary drive posterior given full X_0 is d(X_0). Let Y^B_0 be the **actual original B-camera readout**, Gaussian or otherwise as frozen, and define the fixed physical Markov operator
  T_B : L²(P_{Y^B_0}) → L²(ρ_s),   T_B v(x)=E[v(Y^B_0)|X_0=x].
Then T_B* d(Y^B_0)=E[d(X_0)|Y^B_0]=E[s|Y^B_0]. This is exact because frame detector noise is label-independent; stationarity gives the same state density in either playback direction. By full-history conditional expectation contraction,
  **||T_B* d||₂ ≤ p_B := ||E[s|Y^B_{0:4}]||₂.**
This is a detector range property, not an assertion ||d||≤p_B (the inequality generally goes the other way).

Let Q_B=T_BT_B* on the actual hidden stationary mixture. It is positive contraction, possibly huge kernel. For λ>0 and legal S:
  **|〈d,S〉|² ≤ (p_B²+λ||d||₂²) · 〈S,(Q_B+λ I)^−1 S〉.**
Proof apply Cauchy–Schwarz in the positive operator metric; first factor actual 〈d,Q_Bd〉+λ||d||². Since |d|≤1, λ=p_B²>0 gives |〈d,S〉|≤√2 p_B ||(Q_B+p_B² I)^−1/2 S||. If p_B=0, use λ↓0 and separately account for kernel: a hidden parity pairing need not vanish for sources in ker(T_B*).

## 2. Variational fee and exact detector-polynomial construction
The inverse price is exactly
  **〈S,(Q_B+λ I)^−1 S〉 = inf_{v∈L²(P_B0)} [||v||₂²+λ^−1||S−T_Bv||₂²].**
This follows by the normal equation (T_B*T_B+λ I)v=T_B*S, or spectral calculus. Thus the true source can be approximated in the actual detector range, with its prediction test norm and hidden residual accounted for together. Equivalently any explicit v gives |〈d,S〉|≤p_B||v||+||d||·||S−T_Bv||; no need to invert an ill-conditioned matrix if an explicit low-order representation exists.

In the original independent Gaussian detector coordinates whiten by its known noise standard deviations: Y_w=Z+N, N∼N(0,I), Z the true frozen linear B readout. For finite polynomial P(Z)=Σα pα Z^α, take v(Y_w)=Σα pα He_α(Y_w) with probabilists' product Hermite polynomials. Exact Gaussian generating-function identity gives T_Bv=P, no reconstruction of hidden X_k. The v cost is its **actual** detector L² norm, not the standard-normal reference; the actual state Z moments enter. This provides a constructive payment for polynomial terms solely in visible components (e.g. the directly visible difference triangle), after their complete signed coefficient is known. The b+c hidden sum leg and nonzero-charge neutral conditional correlations are not automatically in this range.

Every function in Ran(T_B) is measurable with respect to true noise-free B camera coordinates Z. Hence E[S|Z] is the best hidden-space projection onto the entire larger measurable subspace, and ||(Q_B+λ I)^−1/2 S||≥λ^−1/2||S−E[S|Z]||. This lower bound shows precisely why a bound on either only direct mass or only the visible triangle cannot pay the complete actual source. A particular d can cancel hidden residual with sign; the norm criterion is sufficient, not necessary for that actual d.

## 3. Direct connection to desired Jp scaling
If for every normalized O on the relevant original A/common-leg movie (or frozen target test class), one proves
  inf_v [||v||²+p_B^−2||S_O−T_Bv||²] ≤ C² J_B²
with constants/subpower factors uniform over the actual critical family, then |E[ε O]| ≤ √2 C p_B J_B. By duality this gives the upper L² arrow scale on that test class, and on all tests gives the actual movie arrow norm. One still needs an independent lower bound on a true attained signed test, KL conversion with real detector tails, and the corresponding critical exponent. The one-frame B range can be too restrictive; the complete four-gap telescope gives a stronger full B-movie source quotient sharing the same actual d, treated separately. In either case the concrete unresolved task is the actual directional inverse price, not another unweighted ||d|| estimate. No numerical price certified; Gate D not passed, no new physical acquisition.
