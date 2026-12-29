# Rank-free marked Gaussian covariance: direct p_B times logarithmic derivative loss in TV

Strengthens the fixed-order interpolation bound in original five-frame finite visible polynomial covariance. At a real B cut, let latent x be actual whitened visible coordinates; z=x+N with original unit Gaussian noise. True time-even sign-mark state kernel m_a(x,dx_pre) (can depend on entire analytically hidden block) has TV≤1 and excludes cut detector noise; M(z,dx_pre)=m_Z(z)E[m_a|Z=z] is Gaussian convolution in z of signed latent measure μ dominated in cut coordinate by true latent law. Observed ||E[m_a|Z=z]||_TV≤E[|U_B||Z=z], p=||U_B||₂. Thus not only ||M||_TV≤p but every fixed weighted TV moment
  ∫(1+|z|)^r ||M(z)||_TV dz ≤ p ||(1+|Z|)^r||₂,
by actual observed conditional Jensen/Cauchy. Raw μ weighted moment ≤E(1+|x|)^r. No scalar rank decomposition, no lower bound on m_Z.

## 1. Exact general logarithmic marked derivative bound
For multiindex α, k=|α| fixed, r nonnegative integer, choose smooth frequency cutoff χ=1 on ||ξ||≤1, 0 outside ||ξ||≤2, and T≥1. Fourier multiplication identity, in distribution/finite measure sense,
  ∂^α M = K_T*M + H_T*μ,
  K_T=F^-1[(iξ)^α χ(ξ/T)],
  H_T=F^-1[(iξ)^α (1−χ(ξ/T)) e^(−||ξ||²/2)].
The convolution acts only on z, leaving measure-valued window variable unchanged.

Weighted L¹ bounds for scalar kernels:
  ∫(1+|z|)^r |K_T(z)| dz ≤ C_{α,r} T^k by scaling of smooth compact multiplier (Schwartz kernel);
  ∫(1+|z|)^r |H_T(z)| dz ≤ C T^M e^(−c T²), for fixed M,C,c>0 depending only on α,r,detector dim and chosen cutoff.
Second proof use Cauchy with inverse polynomial (1+|z|)^−s, s>dim/2; via Plancherel the remaining weighted L² norm is controlled by finitely many ξ derivatives of the multiplier. Each derivative is polynomial in ξ/T or ξ times the same Gaussian, supported ||ξ||≥T; tail polynomial factors absorbed in T^M e^(−cT²). This proof is standard scalar Fourier estimate with no state density assumption.

Weighted Young in TV follows from (1+|z|)≤(1+|z−x|)(1+|x|) and measure total variation:
  ||(1+|z|)^r ∂^α M||_TV
  ≤ C T^k p ||(1+|Z|)^r||₂ + C T^M e^(−cT²) E(1+|x|)^r.
Take T=C0 sqrt(1+log(1/p)) for p∈(0,1], C0 sufficiently large depending on fixed α,r (absorb T^M), so high term ≤C p. Thus
  **||(1+|z|)^r ∂^α M||_TV ≤ C_{α,r} p (1+log(1/p))^{k/2}
      [1+||(1+|Z|)^r||₂+E(1+|x|)^r].**
When p=0 then M=0 exactly, all derivatives zero. No need measured density inverse, hypothetical state parity norm or finite-power p lower to state this inequality. Applies to signed measure-valued mark via triangle; constants independent of window outcome dimension and rank. Cut Gaussian noise independence required: take kernels excluding central reading, or treat its shared component as fixed in the final bounded test.

## 2. Consequence for the actual whole movie covariance piece
For fixed visible polynomial ψ(x), conditional marked covariance density is
  ψ(z+∂_z) M(z)−M(z) E[ψ(x)|Z=z].
First term finite sums of weighted derivatives as above (coordinate operators commute with each other), second integrated TV≤p ||ψ(x)||₂ by observed true conditional bounds. Thus its weighted polynomial fee is explicitly p times a logarithmic loss and true fixed-order normalized moments. Coefficients of latent polynomial projection of time-odd prediction n_b are actual signed measure moments via the original Hermite detector inverse, TV≤J_B × polynomial Gram inverse × observed inverse norm (prior report). Multiply, sum finite basis and both terms:
  **||visible-polynomial part of C_o+D_o||_var ≤ p_B J_B × C_deg × [1+log(1/p_B)]^{deg/2} × actual moment/Gram fees.**
This is for all bounded common movie tests, not merely separable products. If actual normalized fixed moments/Gram inverse subpower and measured p_B finite-power nondegenerate then the explicit log factor is subpower; without that lower, bound still valid but no critical exponent conclusion. Higher-degree/hidden innovations, same-sign conditional feedback and relative readout L²/KL remain unpaid. No physical data, no change of detector or gate.
