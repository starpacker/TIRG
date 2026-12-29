# Alternative detector conversion: actual signed latent flux in H⁻¹ gives both H and KL without low-mode exponential tail

This is a conditional mathematical route for the original finite-dimensional latent movie in actual whitened detector units. It is useful only if the true physical signed source admits the stated flux at the measured p_B J_B scale; no such complete source estimate is asserted. It avoids needing all normalized exponential moments or a density lower bound when that stronger structural source estimate is available.

Let P,Q be true forward/reverse latent movie probability laws with finite second moments, m=(P+Q)/2, ν=(P−Q)/2=d m, |d|≤1. Same original independent Gaussian detector convolution Γ with whitened unit covariance in all film coordinates. Assume an actual vector flux w∈L²(m) with
  **ν=−div(m w)** in weak Euclidean movie-coordinate sense, i.e. ∫ f dν=∫∇f·w dm for smooth compact f.
No independence of latent frames and no Gaussian latent assumption. This is equivalently an H^-1(m) source norm bound: choose the minimal L² flux or any physical witness of it. If the latent movie is rescaled, the flux is measured in original detector-noise units, not raw engineering units.

## 1. Direct observed H via exact Gaussian integration

The actual observed density difference ν*Γ has
  d_obs(y)=(ν*Γ)/(m*Γ)(y)=E[w(X)·(Y−X)|Y=y],
where X∼m, Y=X+N original standard Gaussian N independent. Sign convention follows by derivative of the Gaussian kernel. Jensen and conditional Gaussian covariance give
  **H_obs=∫ d_obs² d(m*Γ)≤E_m||w||².**
No bound on latent amplitude, Gaussian small-ball denominator or signed-tail truncation used. More generally if a true source is a fixed-order derivative of a tensor flux, ν= (−1)^k div^k(m A), Gaussian Hermite projection gives H_obs≤k! E||sym A||², in the same actual whitening. For KL the first-order flux additionally yields a transport bound below.

## 2. Unweighted H^-1 flux pays the full detector KL by a slowed interpolation

Consider the true latent interpolation m_θ=m+θν=(1+θd)m, θ∈[−1,1], endpoints Q,P. Choose η(t)=−cos(πt), 0≤t≤1. Its actual continuity equation
  ∂_t m_{η(t)}=−div(η'(t) m w)
has velocity field b_t=η'(t) w/(1+η(t)d) where denominator positive, arbitrary on zero-mass set. The Benamou–Brenier dynamic transport cost bound (weak continuity eq and finite quadratic action, obtainable also by smoothing) gives
  W_2²(P,Q)≤∫₀¹∫ η'(t)² |w|²/(1+η(t)d) dm dt.
No density ratio near d=±1 needs to be bounded: η'(t)²=π²(1−η²) and denominator ≥1−|η|, so the integrand multiplier ≤π²(1+|η|)≤2π². Endpoints measure-zero and continuity in finite second moment hold by the linear mixture. Hence
  **W_2²(P,Q)≤2π² E_m||w||².**
For arbitrary latent coupling π(dx,dx'), compare joint detector laws with the same π and conditional unit Gaussians centered x and x'. Gaussian KL is ||x−x'||²/2. Data processing to detector output and minimization over couplings give
  **KL(P*Γ||Q*Γ)≤½ W_2²(P,Q)≤π² E_m||w||²**, 
and similarly reverse KL. Thus if actual physical source ν has minimal flux norm ≤p_B J_B R^{o(1)}, both observed H and KL are ≤(p_BJ_B)² R^{o(1)}, without normalized detector exponential tails. This is a genuinely stronger source norm target than TV; TV alone never implies it.

## 3. Physical use and exact missing step

Original M1 forward/reverse gap Duhamel and true current give a derivative-in-observation representation for smooth latent movie tests. One may try to integrate the actual current and reached tangent flux into w on the fixed finite movie coordinates, conditioning on the actual latent movie. But an artificial interpolated drift or switched forward/reverse path generally has its own latent film law m_θ not equal to (P+Q)/2, so its flux cannot be treated as L²(m) without the actual density-ratio or signed-projection estimate. Likewise visible posterior-product TV by itself does not prove this negative norm. A valid sufficient target is the true joint dual bound
  |∫ f dν| ≤ p_B J_B R^{o(1)} [∫||∇f||² dm]^1/2
for all smooth tests, retaining physical endpoints, neutral and resonant measurements; Riesz representation on the gradient closure then constructs the required flux. The previous direct Gaussian derivative identities and physical current Ward are natural places to use this rather than a separate TV-to-KL tail theorem.

This is only an alternative sufficient implication. It neither proves the actual H^-1 source bound nor relaxes the original KL/Gate D requirement. Critical p_B,J_B nondegeneracy, actual C_o+D_o signed hidden feedback, third A mode and physical ξ,z matching still required. No new data or protocol change; Gate D remains open.
