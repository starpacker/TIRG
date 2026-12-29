# Endpoint signed-centering gain for the true Gaussian movie

This strengthens the pathwise marked transport criterion in the preceding commits. A *single* signed conditional mean at the reference endpoint suffices to pay the first-order term. The rest is second order in the actual whitened latent readout displacement. There is no need to prove the signed velocity bound at every intermediate interpolation. No product baseline, no new physical observations, no Gate D pass.

## Proposition

Couple the reference latent movie X and the actual latent movie X+D on a common space. The same independent standard Gaussian detector N is added on either side; all coordinates may include the five frames and both real and imaginary channels. Mark |g|<=1 is common to both. Let m_i and n_i be the positive and signed Gaussian convolution densities for the respective endpoints; p_i = ||n_i/m_i||_{L²(m_i)}. Assume |D|<=L a.s. (we remove this below). Define U(X)=E[gD|X]. For any q>1,

p_1 <= p_0^(1-1/q) exp((q+1)L²/4)
       + exp(L²/2) sqrt(1+L²) ||U||_2
       + (1/2) exp(L²/2) sqrt(2+4L²+L⁴) ||g |D|²||_2.      (E)

All norms on the RHS use the actual common latent probability space. Constants are dimension-free.

## Proof

The same joint auxiliary law (X,D) may be appended to either detector. By the Gaussian shift Renyi calculation and data processing,

integral m_0^(q+1)/m_1^q <= E exp(q(q+1)|D|²/2) <= exp(q(q+1)L²/2).

Writing q0=n0/m0, |q0|<=1, Holder gives

||n0/m1||²_{m1} = integral m0 q0²(m0/m1)
 <= p0^{2(1-1/q)} exp((q+1)L²/2).

Expand the signed density along X+tD:
n1 = n0 + F + integral_0^1 (1-t) R_t dt,
F = E[U(X) dot (y-X) phi(y-X)],
R_t = E[g((D dot(y-X-tD))²-|D|²)phi(y-X-tD)].

The first derivative can use U rather than gD because at t=0 the kernel depends only on X. For each shifted expression, divide by m1 and view as conditional expectation over (X,D) given Y1=X+D+N. The shifted component ratio is exp(-a dot N-|a|²/2) with a=(1-t)D. Jensen contracts L². For F the squared component expectation over N (with a=D) is exactly

exp(|D|²)(|U|²+(U dot D)²),

by completing the Gaussian square (the tilted N is Z-2D where Z is standard Gaussian), hence ||F/m1||_{m1}<=exp(L²/2)sqrt(1+L²)||U||₂.

For R_t, the Gaussian square is exactly

g² exp(|a|²) [2|D|⁴ + 4|D|²(D dot a)² + (D dot a)^4].

Indeed D dot(Z-a) is a Gaussian with variance |D|² and mean -D dot a; the variance of its square is 2|D|⁴+4|D|²(D dot a)². Its centered-by-|D|² mean is (D dot a)². Thus ||R_t/m1||_{m1}<=exp(L²/2)sqrt(2+4L²+L⁴)||g |D|²||₂. Minkowski with integral weight 1/2 completes (E) for the actual final density. These estimates use only the true coupling; no independence of X and D assumed.

## Unbounded displacement and critical scaling

Let D_L=D 1_{|D|<=L} and form the clipped endpoint; reference X is unchanged. Since |g|<=1, genuine endpoint tagged-law TV differences obey ||m1-m1L||_1<=2 P(|D|>L), ||n1-n1L||_1<=2 P(|D|>L). The variational formula p²=sup_|f|<=1 integral(2fn-f²m) implies |p1²-p1L²|<=6 P(|D|>L), so p1<=p1L+sqrt(6 P(|D|>L)). Also ||E[gD_L|X]||₂<=||U||₂+||D 1_{|D|>L}||₂, and the quadratic term for D_L does not exceed the original. Apply (E) to D_L, preserving actual untruncated endpoint after paying both tail terms.

Example sufficient critical condition: s=p_B J_B >= xi^{-M}; true reference p0<=s xi^{o(1)}, signed U norm <=s xi^{o(1)}, true weighted quadratic displacement ||g|D|²||₂<=s xi^{o(1)}. If for a fixed alpha>0 every fixed k moment ||D||_k<=C_k xi^{-alpha}, take L=1 and k>2(M+1)/alpha to make the tail terms o(s). Choose q=sqrt(log xi) (for large xi) in (E), giving p1<=s xi^{o(1)} and squared norm H1<=p_B² J_B² xi^{o(1)}. The reference term also works if p0=0, since the power is positive. The quadratic displacement condition follows unweighted if 2alpha>=M, or from a sharper weighted estimate. In applications s itself can have a more precise exponent than the chosen M.

## Explicit scope and opportunity

This is strictly stronger than requiring signed conditional velocity along the whole interpolating path when the displacement is genuinely small. It reduces one genuine relative-L² obstacle to three quantities: reference observed mark, endpoint conditional signed displacement U, and weighted quadratic displacement. In particular, exact U=0 removes the whole linear term without assuming hidden independence. The endpoint mark is common; a change in the mark costs ||g_actual-g_reference||₂ at the actual endpoint or the corresponding true observed conditional mean norm.

For M1 the latent movie coupling must be constructed within the original fixed physical protocol and the original actual detector normalization. The true reference p0, U and weighted quadratic displacement still need proof at the critical scale, including signed J² competition. A hidden ±1 is not a measured p_B; the formula does not declare them interchangeable. A product of independently drawn histories is not an automatically admissible small displacement coupling. The theorem offers a separate mathematically precise route to B03 and can be used by collaborators, but does not certify it. No R3–R6 acquisitions, no confirmation exposure, no protocol or acceptance changes.
