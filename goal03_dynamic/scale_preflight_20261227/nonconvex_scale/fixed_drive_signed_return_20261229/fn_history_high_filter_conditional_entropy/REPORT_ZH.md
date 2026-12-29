# Actual same-sign high filtering: conditional entropy concentration of a fixed high-pair direction, and exact innovation cost

Original M1 sharp Galerkin, actual fixed physical sign σ, actual stationary continuous path, full L plus safe thin outer H mathematical split. No new detector exposures, no physical simulation. Assume previously proven pointwise high-coordinate drift contraction at fixed low state, 〈y−y',b_H(x,y)−b_H(x,y')〉≤−Λ||y−y'||², Λ≥cR² under stated physical bare envelope r≥−R². This is high-only strong monotonicity, not full active Gibbs/log-concavity. Actual radial Ztot=||X||² has known true exponential scaled concentration and E Ztot^m≤C_m R^m.

## 1. Conditional noise entropy via actual low innovation: no fake conditional clamped SDE
Fix the full true low past ℒ_0 through block start 0 (not observed by camera). For interval [0,T], set A=H_0, B=W_H|_[0,T], C=L|_[0,T]. Write conditional actual law of (A,B,C) given ℒ_0. Future physical high/low noises independent Brownian and independent of full initial state/past. Given A, B and C, full high path is the unique additive-noise high equation at that fixed continuous low forcing, because high drift smooth and globally monotone. This is a pathwise representation, not a statement that B stays Brownian conditional on C.

Use as comparison P_A|ℒ_0 ⊗ Wiener_H ⊗ (low Brownian start at actual L0, diffusion sqrt2); conditional product measure. Actual canonical low drift b_L(X_t) is adapted when A is known and both B,C histories available; high Brownian coordinate has zero drift. Finite-energy canonical Brownian relative entropy identity gives
   D(P_{A,B,C|ℒ_0} || P_{A|ℒ_0}⊗W_H⊗W_L)
      = (1/4) E[∫₀ᵀ ||b_L(X_t)||² dt | ℒ_0].
Here factors sqrt2 fixed. Justification: finite drift energy gives absolute continuity and entropy ≤energy via stopped Girsanov / entropy lower semicontinuity; canonical Föllmer drift of resulting finite-entropy law equals its unique predictable semimartingale drift, giving equality. Conditional identity applies for a.e. initial low past; can first localize and integrate. Independence of A and future physical high B given ℒ_0 retained. No Novikov global assumption or independent low path feedback under true law.

Marginal C has predictable drift bar b_L(t)=E[b_L(X_t)|ℒ_t] in its own low filtration, where ℒ_t includes true full low past and C through t; this is the actual innovation drift. Same finite-energy identity:
   D(P_{C|ℒ_0}||W_L)=(1/4)E[∫₀ᵀ ||bar b_L(t)||²dt|ℒ_0].
Subtract by entropy chain rule (orthogonality of conditional mean), giving exact
   D(P_{A,B,C|ℒ_0} || P_{A|ℒ_0}⊗W_H⊗P_{C|ℒ_0})
     = (1/4) E[∫₀ᵀ ||b_L−bar b_L||² dt | ℒ_0].
Marginalize A to get
   **E_{ℒ_T} D(P_{B|ℒ_T}||W_H) ≤ ℐ_T := (1/4)∫₀ᵀ E Tr Var_{π_t} b_L dt.**
This is true conditional high-noise entropy. Reference now *samples* actual low path marginal, then independent high Wiener; not same as running actual high conditional path law, and not weak physical approximation. α finite-energy identity may also be read directly as conditional directed information; chain-rule proof avoids having to solve a possibly irregular non-Markov low innovation SDE in the product comparison.

## 2. Actual low path as frozen external input, high reference concentration
For each fixed low path C and zero initial high state, let H^0_T=Φ_C(B), solution of high equation. The same high noise B in actual path gives
    ||H_T−H^0_T||≤ e^−ΛT ||A||.
For arbitrary deterministic continuous low C, the reference high equation is wellposed: smooth local coefficients, strong monotonicity, bounded time-dependent b_H(C(t),0) on compact time interval and additive noise. No statement about physical source independence; only Q with B standard Wiener independent of frozen C.

If B changed by Cameron–Martin shift k, same high contraction gives
    ||Φ_C(B+k)−Φ_C(B)||≤√2∫₀ᵀ e^−Λ(T−t)||dot k_t||dt
              ≤ sqrt((1−e^−2ΛT)/Λ) ||k||_CM.
Dimension free, uniform in deterministic low path C and high forcing amplitude. For real or imaginary h_q of fixed nonzero charge q, h_q(y)=〈y,M_q y〉 where symmetric real matrix M_q operator norm≤constant (Fourier multiplication/shift with orthogonal projection). Clip via metric projection Π_B into ball ||y||≤√(C0R), define f_q(y)=h_q(Π_B y). Global Lipschitz ≤2||M_q|| sqrt(C0R). Thus under reference W_H independent of C, g_C(B)=f_q(Φ_C(B)) is Gaussian Lipschitz functional with concentration proxy
    σ_R² ≤4||M_q||² C0 R (1−e^−2ΛT)/Λ ≤C/R.
More precisely E_Q exp(t(g_C−m_C))≤exp(t²σ_R²/2), m_C=E_Q g_C. Standard Gaussian Cameron–Martin concentration; additive-noise solution map measurable and pathwise shift inequality above verifies hypotheses.

For arbitrary actual conditional law of B given ℒ_T, entropy variational and subGaussian squared mgf give
    E_P[(g_C−m_C)²|ℒ_T] ≤4σ_R²(D(P_{B|ℒ_T}||W_H)+log√2)
(using Gaussian auxiliary integration E exp((g−m)²/(4σ²))≤√2). By data processing may replace KL by **actual scalar source entropy**
    D(Law_P(g_C|ℒ_T)||Law_Q(g_C)),
which can be much smaller than full high noise KL but not yet bounded by known score results.

## 3. Actual conditional pair variance inequality (initial high and clipping paid)
Variance is ≤mean squared deviation from any ℒ_T-measurable anchor, here m_C. Triangle (square≤3 sum):
  E Var_{π_T} h_q
   ≤3 E|h_q(H_T)−f_q(H_T)|²
       +3 E|f_q(H_T)−f_q(H_T^0)|²
       +3 E|g_C(B)−m_C|².
First term ≤C E Ztot² 1_{Ztot>C0R}≤C R² e^−cR³ from actual stationary radial tail plus true polynomial moments, if C0 large fixed. Second ≤C R e^−2ΛT E||A||²≤C R² e^−2ΛT. Thus actual same-sign infinite-low-history filter at block endpoint satisfies
    **E Var_{π_T} h_q ≤ C R^−1(1+ℐ_T)
                  +C R² e^−2ΛT + C R² e^−cR³.**
True π_T conditioned full low path through T, not noisy B. Choose T=C1 logR/R² (eventually < fixed h=.004); C1≥3/(2c) pays forgotten initial high at O(R^-1). This is a *nontrivial exact sufficient conditional source theorem* for the ordinary high pair, valid at actual finite drive with true high contraction; not just passive Gibbs. If ℐ_T=O(1), gives intended O(R^-1), and if ℐ_T=R^{o(1)} gives near same power. We can likewise use scalar entropy above in place of full ℐ_T, with initial/clip identical. No added physical exposure, no changing protocol.

## 4. Does actual low innovation energy pay this?
At a stationary filter, ℐ_T = (T/4) E Tr Var_π b_L. To get O(1) from full information requires E Tr Var_π b_L=O(R²/logR), or direct source-specific scalar KL O(1). Actual global bound E||b||²=O(R⁵) gives only ℐ_T≤CR³logR, hence first term O(R²logR), not even improvement over crude E h²=O(R²). Actual high-state trace Riccati estimate controls E||Cov_π(H,b_L)||_HS², NOT E Var_π b_L. A nonlinear b_L quadratic in a hidden scalar can have zero linear covariance and nonzero conditional variance. Root kinetic gain-square completion for h_q likewise controls one covariance, not full entropy. Full low complement of thin safe outer shell has O(R³) components, not camera size; cannot replace by 6 observed real coordinates while preserving high Λ for complement. Small physical shell fraction at fixed thickness does not alone give R-power entropy gain. No existing actual conditional innovation variance or actual scalar entropy bound pays required scale. Moreover even a paid pair variance conditioned entire true low history leaves between-history covariance before the actual noisy B camera, as in prior C_o+D_o.

This separates a rigorous actual concentration mechanism and its specific independent information cost. No circular assumption that actual high conditional law is reference Gaussian or conditional Gibbs. No actual physical acquisitions. Gate D unchanged.
