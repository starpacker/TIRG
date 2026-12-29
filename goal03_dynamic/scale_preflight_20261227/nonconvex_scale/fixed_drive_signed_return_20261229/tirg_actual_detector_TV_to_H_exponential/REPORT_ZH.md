# Actual detector TV-to-H conversion with precise all-order normalized exponential-tail hypothesis

This upgrades the fixed-moment limitation in tirg_actual_detector_quartic_tail_requirement to a sufficient rigorous conversion. Original actual finite-dimensional whitened movie X, y=X+N with original independent unit Gaussian noise. Latent mixture μ_R, signed directional measure ν_R with |ν|≤μ; p=φ*ν,m=φ*μ, posterior w=p/m, H=∫p²/m. Let target t_R (for Jp, actual p_BJ_B), assume t_R≥R^−K for fixed K and ||p||_1≤t_R R^{o(1)}. The additional essential physical assumption is:

  **for every fixed a>0, E_{actual μ_R} exp(a ||X||²) ≤ R^{o(1)}.**

This is in original detector whitening/physical matching, not global total energy after artificial rescale. Strong true full-field Z/R quartic concentration or all fixed polynomial moments do NOT automatically imply it for the observed fixed modes at matched SNR. Under this assumption we prove H≤t_R² R^{o(1)}. The assumption remains unverified on original full critical family; this is a mathematically sufficient tail criterion, not a gate.

## 1. Actual latent truncation and observed core
Fix desired arbitrarily small exponent loss η>0, and a large constant A>4K+10. Choose fixed B large (depending on A, d) and observed core L=√(B log R). Actual assumption and Gaussian noise imply Pr(||Y||>L)≤R^−A (up to subpower): for example E e^{c||Y||²}≤R^{o(1)} for fixed sufficiently small c by ||Y||²≤2||X||²+2||N||², then choose B.

Choose tiny fixed a0>0 and latent cutoff M=√(a0 log R). By all-order assumption with exponential coefficient ≥A/a0, Pr(||X||>M)≤R^−A+o(1). Write ν_M restricted ball, p_M=φ*ν_M. True detector conditional Jensen yields
  ||(p−p_M)/sqrt(m)||₂ ≤ Pr(||X||>M)^1/2,
and ||p_M||_1≤t_R R^{o(1)}+R^−A+o(1).
Actual μ(B_M)≥1/2 for R large. On ||y||≤L,
  m(y)≥½ φ(y) exp(−ML−M²/2)
       =½ φ(y) R^{−sqrt(a0 B)−a0/2}.
By choosing a0 small enough this true density price can be made ≤R^η. Outside core, original true |w|≤1 gives ||w 1_tail||_{L²(m)}²≤R^−A+o(1); no claim individual residual pieces bounded by1.

## 2. Pay the compact-source Hermite coefficients with actual TV, not latent score
Exact expansion (standard Gaussian probabilists' multivariate He):
  p_M(y)/φ(y)=Σ_α He_α(y) m_α/α!, m_α=∫x^α ν_M(dx)=∫He_α(y)p_M(y)dy.
Orthogonality: ||p_M/sqrt φ||₂²=Σ |m_α|²/α!.
Let n=|α|. On real y, Hermite generating function and complex Cauchy at component radii √α_j (ignore α_j=0) give
  |He_α(y)|/sqrt(α!) ≤ exp(√n ||y||+n/2).
Indeed √(α_j!)≤α_j^(α_j/2) cancels radius powers, and Σ√α_j |y_j|≤√n||y||. Hence on core, for n≤N=⌊δ log R⌋,
  |m_α^{core}|/sqrt(α!) ≤ ||p_M||₁ exp(√(N) L+N/2)
                      ≤ t_R R^{sqrt(δ B)+δ/2+o(1)}.
Pick δ>0 small enough to make this exponent loss as small as desired (B already fixed).

The remaining coefficient from outside core is controlled without reference density lower. Under shifted unit Gaussian N+x,
 E[He_α(N+x)^2]/α! = Π_j Σ_{k≤α_j} binom(α_j,k) x_j^(2k)/k!
 ≤ exp(2 sqrt(n)||x||),
using binomial≤α_j^k/k! and Bessel-series bound Σ z^(2k)/(k!)²≤e^(2|z|). For ||x||≤M, normalized second moment ≤e^(2√n M). Since |p_M| dominated by actual truncated mixture, tail Cauchy gives
  |m_α^{tail}|/sqrt(α!)≤Pr_{μ restricted+N}(||Y||>L)^1/2 e^(√n M)
                      ≤R^−A/2+sqrt(δ a0)+o(1).
With A large this negligible relative t_R and desired accuracy. Number of multiindices of degree≤N is O((N+1)^d)=R^{o(1)}, dimension fixed. Thus sum of low coefficients squared ≤t_R² R^{2sqrt(δB)+δ+o(1)}.

## 3. Pay high Hermite tail with compact radius and tune parameters
For n>N, by |ν_M| mass≤1 and multinomial,
  Σ_{|α|>N}|m_α|²/α! ≤ Σ_{n>N} M^{2n}/n!.
If a0/δ small (below 1/2), this ≤2 (e M²/(N+1))^(N+1)=R^{−δ log(δ/(e a0))+o(1)}. After choosing δ as above choose a0 tiny enough that δ log(δ/(e a0))>A; simultaneously keep core inverse-density loss sqrt(a0B)+a0/2 small. All parameters are fixed independently of R; all-order actual exponential moments are precisely what allows the arbitrary small latent cutoff coefficient without losing polynomially negligible latent tail.

Together
 ∫_{core} p_M²/m ≤ 2 R^{sqrt(a0 B)+a0/2} ||p_M/sqrt φ||₂²
                   ≤ t_R² R^{η+o(1)}
after selecting δ,a0 according to η. Original latent-tail correction measured in true m and observed tail both negligible by step1. Minkowski gives H≤t_R² R^η times subpower for every η>0, hence
  **H ≤ t_R² R^{o(1)}.**
With t_R=p_BJ_B this pays the otherwise unproved TV→posterior quadratic conversion, conditional on true detector normalization and lower. The proof is scalar signed density; can apply to total physical movie arrow once actual TV bound established, not to claim residual cancellations separately.

## 4. Scope and physical debt
The general TV-only counterexample in companion report has rare latent mean shift √(C log R), probability R^-K; it violates the all-order exponential hypothesis for sufficiently large a, so no contradiction. True M1 fixed-R quartic tails imply all a moments finite at each box, but constants may grow rapidly with R after whitening. Need uniform/subpower actual low camera exponential moments, not references or total field alone; this is the specific independent tail theorem left. Also need separate fixed-physical critical relationship R↔ξ, actual finite-power p_BJ_B and actual complete signed TV bound (hidden C+D remains unpaid). No acquisition, no altered gate.

## 5. Same hypothesis pays H→actual KL, not only posterior square
For true forward and reverse observed movie densities f,r, m=(f+r)/2, w=(f−r)/(f+r). Each physical arm is Gaussian convolution of its latent movie law; their average is μ. Under all-order normalized exponential hypothesis each direction has latent ball probability ≥1/2 for M=√(a0 log R) at large R (even jointly mixed signs, since each component nonnegative and average tail small). Thus
 f(y),r(y)≥½ φ(y) exp(−M||y||−M²/2),
 while each ≤peak of standard Gaussian. Hence globally
  |log(f/r)|≤log2+||y||²/2+M||y||+M²/2.
On observed core ||y||≤L=√(B log R), this is O(log R). Because forward and reverse distributions are related by the actual playback permutation, KL I=D(f||r)=D(r||f) and
  I=∫ m w log[(1+w)/(1−w)].
Pointwise w log[(1+w)/(1−w)]≥2w² for |w|<1; and on the core ≤C(1+log R)w² (use bounded atanh(w)/w for |w|≤1/2, and |w|≤2w² for |w|>1/2). Outside core the above log bound times m with actual observed exponential moments is O(R^−A) for arbitrarily large fixed A by choice of B; all fixed low polynomial factors harmless. Therefore under finite-power t lower,
  **2H ≤ I ≤ C(1+log R)H+o(t²)**,
and H≤t²R^{o(1)} implies actual KL I≤t²R^{o(1)}. If proving actual lower, H lower transfers immediately. The assertion uses actual forward/reverse symmetry, not a KL triangle inequality. The still-unproved uniform normalized latent exponential moment is exactly the common hypothesis in both conversions.
