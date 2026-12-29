# Actual active M1: uniform physical quartic-energy exponential tail, including the fast path

Original real finite Fourier Galerkin M1, true fixed-drive sign stationary diffusion, original hard cutoff. Engineering X, φ(r)=Σ X_i e_i(r), Z=∫φ², Q4=∫φ⁴ (unit-periodic normalized volume), K=9|k|², u=R/3, g²=.0012/R, |r_R|≤C_r R². Potential and drift
  U=½〈X,(K+r)X〉+u Q4/24,  b=−∇U+σg β,
where β=P_R(|physical-gradient φ|²) is the original fixed quadratic active vertex (fixed gradient normalization absorbed in constants). Diffusion coefficient in the generator is 1. This strengthens the existing **radial** concentration by true quartic-energy concentration; it applies to the full field, not automatically to each critically normalized low detector mode.

## 1. Actual potential and active estimates, no conditional Gibbs

By Z²≤Q4, |r|≤C_r R² and K≤9R², fixed constants c,C>0 give
  c R Q4−C R³ ≤ U ≤ C R Q4+C R³.
Thus V=U+C_0 R³≥0 and Q4≤C V/R (enlarge C_0). Also ΔU=tr(K+r)+(u/2) Σ_i∫ e_i² φ²≤C R⁵+C R⁴ Z since N=O(R³) and complete sine/cos pairs give Σ e_i²=N pointwise.

The derivative Bernstein inequality on finite Fourier support gives ||∇φ||_4≤C R ||φ||_4. For clarity, no sharp ball L⁴ multiplier theorem is needed: extend the derivative multiplier to a fixed smooth compact radial frequency cutoff identically one on the ball; its scaled torus convolution kernel has L¹≤CR by Poisson summation or periodized Schwartz kernel bound. Since P_R is an orthogonal L² projection,
  **g²||β||²≤C R³ Q4.**
This holds pointwise for the full active model, even resonant fields. Furthermore
  〈X,∇U〉=〈X,KX〉+r Z+u Q4/6
               ≥(R/18)Q4−C_r R²√Q4.
When x=Q4/R² exceeds a fixed threshold, this is ≥c R Q4. Cauchy and Z≤√Q4 yield the true radial lower force
  **||∇U||²≥c R² Q4^(3/2)=c R⁵ x^(3/2)** on x sufficiently large.
This directly prices the active vertex and trace relative to the actual full potential force for large energy.

## 2. Stationary exponential Lyapunov and exact optional path tail

For fixed a>0 sufficiently small (e.g. a≤1/4 in this engineering generator), F=e^(a V). Chain rule:
  LF/(aF)=ΔU−(1−a)||∇U||²+σg〈β,∇U〉
         ≤ C R⁵[1+√x+x]−c ||∇U||².
The lower force dominates the x terms for x large. In fact choose a fixed x_* large enough to retain a fraction of ||∇U||² while absorbing the positive terms, obtaining globally
  **LU≤C R⁵−c||∇U||²**
and
  **LF≤−c_a R⁵ F+C_a R⁵ exp(a C_* R³)**,
where C_* fixed since on x≤x_* we have V≤C_* R³. For the second inequality use the direct LF estimate on the complement x≥x_*; all constants independent R and sign.

At actual stationary law EF≤C exp(a C_* R³). One rigorous localization is smooth increasing concave truncation χ_n(F), derivative vanishing at large F so generator of its nonconstant part compactly supported (V coercive). Stationarity, Lχ_n(F)≤χ_n'(F)LF, and χ_n'→1 give the expectation bound by Fatou. Thus
  **P(V/R³≥v)≤C exp[−aR³(v−C_*)]** and true Q4/R² has an exponential upper tail with the same volume speed (rescale fixed constants).
No active high conditional equilibrium, score substitution, or Gaussian replacement has been made.

For any finite interval of length T, optional stopping F at V≥vR³, using LF≤C_a R⁵ exp(a C_*R³) everywhere and the stationary EF bound, gives
  **P(sup_interval V/R³≥v)≤C(1+TR⁵) exp[−aR³(v−C_*)].**
This is true actual stationary-path concentration; in particular for T=O(logR/R²) the physical quartic norm is uniformly O(R²) except exponentially rare true paths. Stopping localization and nonnegative F justify the inequality. The previous full radial tail can also be used for Z.

## 3. Conditional fast-block force and drift energy, not a fixed-charge variance theorem

At a true low-history stopping time τ∈[−T,0], take conditional expectation of the global LU inequality and use lower U≥−C R³:
  **E_τ∫_τ^0 ||∇U||²dt ≤ C[π_τ V+R⁵ T].**
Moreover the potential lower force above implies globally g²||β||²≤δ||∇U||²+C_δ R⁵ (for any fixed δ>0 by large-x comparison and fixed threshold). Hence the actual full drift conditional integral obeys the same bound
  E_τ∫_τ^0 ||b||²dt ≤ C[π_τ V+R⁵T].
The true path exponential tail of V makes π_τ V=O(R³) outside exponentially rare low-history events uniformly on the block: dominate V by the path supremum S, write S≤V_*R³+(S−V_*R³)_+, use conditional positive martingale E[(S−V_*R³)_+|low past], and Doob weak-L1 over stopping times. Its expectation is exponentially small for fixed V_*>C_*, with the polynomial fast-window prefactor; the same argument handles fixed powers of S. No replacing conditional random means by unconditional moments.

Thus conditional full force energy on a safe fast low-history stopped window is at most O(R³ logR), with explicit rare stops; direct low-mode drift or fixed-charge conditional covariance requires further directional estimates. In particular this global result alone does not make the shifted high gain O(1) in BMO (the h endpoint conditional variance could still be O(R²)), or prove that critically normalized detector exponentials are uniform. It is, however, a true physically stronger weighted L⁴/force envelope for the remaining quartic, mark and boundary terms. Gate D remains open, no new data, no confirmation/Phase04.
