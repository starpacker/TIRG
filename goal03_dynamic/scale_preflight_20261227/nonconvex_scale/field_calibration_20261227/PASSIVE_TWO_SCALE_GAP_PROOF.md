# Rigorous stronger passive spectral gap via conditional high-mode variance
R4 matched passive r0 negative, and R5 currently frozen passive candidate r0 negative (its independent qualification is still running). This resolves the weakness of the crude global convexification tail bound at R5 without any new simulations. Applies only to the finite-box gradient Gibbs generator, g=H=0; no active gap or critical exponent claim.

In orthonormal real Fourier coordinates split uniform mode z and nonzero modes y, φ=z+ψ. Write u=R/3, a=u/2, A=diag(K+r) on nonzero modes; A≥λ_y I with λ_y=9+r>0. Potential U= (r z²+<y,Ay>)/2 + u〈φ⁴〉/24. Conditional μ_z(y) is strongly log-concave in y because Hess_yy U≥A. Conditional translation invariance implies E_z y=0 and E_z φ(x)² independent of x.

## 1. Lower bound on conditional total variance
Let V=E_z〈φ²〉=z²+E_z||y||². Integration by parts in each real y_i gives E_z[y_i U_i]=1 and E_z U_i²=E_z U_ii. By Cauchy, E_z y_i²≥1/E_z U_ii =1/(K_i+r+a V); equality in the expression for average Hessian follows from spatial translation and basis normalization. Sum over real coordinates (same number as nonzero signed wavevectors):
 V≥z²+s(V), s(v)=Σ_{k≠0}(K_k+r+a v)^−1.
Choose rational v0 satisfying s(v0)≥v0. Since F(v)=v−s(v) increases, V≥v0. On v≥v0, F′≤1+L with L=aΣ(K_k+r+a v0)^−2. Hence V≥v0+z²/(1+L).

## 2. Uniform marginal W(z) curvature
The marginal potential W(z)=−log∫exp(−U(z,y))dy has
 W″=E_z U_zz−Var_z(U_z)=r+aV−Var_z(U_z).
Conditional Brascamp–Lieb bounds Var_z(U_z)≤E_z∇_y U_z^T A^−1∇_y U_z. For U_z=r z+u〈φ³〉/6, ∇_y U_z=a Π_perp φ². Every nonzero coefficient (φ²)_k has conditional mean zero by translation. Apply conditional Brascamp–Lieb to its real and imaginary parts. If V_k=(K_k+r)^−1, the squared gradient weighted by A^−1 equals 4Σ_{p≠0} V_p |φ_{k−p}|² (real sine/cosine pair contributions add; use Parseval). Conditional high-mode second moments are ≤V_q by the same inequality, while φ_0=z exactly. Therefore
 Var_z(U_z)≤C+Q z²,
 C=u² Σ_{k,p,k−p≠0 retained} V_k V_p V_{k−p},
 Q=u² Σ_{k≠0} V_k².
All sums are finite, exact rational; use integer counts of ordered momentum triples by shells.
Combining gives W″≥λ0+λ2 z², λ0=r+a v0−C, λ2=a/(1+L)−Q. Both positive at R4 and R5 candidate. No Gaussian approximation entered this proof.

## 3. Full gap by conditional variance decomposition
For a smooth real f, Var_μ f=E Var_z f + Var_{μ_z}(E_z f). Set X=E_z|∂_z f|² and Y=E_z ∇_y f^T A^−1∇_y f≤E_z||∇_y f||²/λ_y.
Conditional variance ≤Y, and the derivative of conditional expectation obeys |(E_z f)′|≤sqrt(X)+sqrt((C+Q z²)Y), by covariance Cauchy and the conditional BL bounds. Apply one-dimensional Brascamp–Lieb to z marginal W with positive curvature. With M=max(C/λ0,Q/λ2), Cauchy gives
 Var_{μ_z}(E_z f)≤E [sqrt(X/λ0)+sqrt(MY)]²
                   ≤(1/λ0+M/λ_y) E||∇f||².
Adding conditional variance yields
 gap(−L) ≥ [1/λ0+(1+M)/λ_y]^−1.
All steps extend by Dirichlet closure to the finite-confined gradient diffusion. This is an explicit physical Gibbs gap lower bound even though the bare mass r<0, not a Hessian lower bound of full U.

|scale|v0|λ0 lower|λ2 lower|full gap lower|
|---|---:|---:|---:|---:|
|R4|4.15|1.9607416|.31665368|1.36869680|
|R5 frozen passive candidate|5.55|1.0226084|.10199935|.49364072|
R4 prior bounded-perturbation gap .30782442 now improved >4.4×; R5 crude gap≈.00314 improved >150×. R5 candidate status does not prove static qualification; the bound is valid for that fixed mathematical r regardless of whether it meets the target.

Static response tail for centered source s remains ||s||₂ e^(−gap T)/gap (Dirichlet spectral estimate). Thus R4 replay horizon remains unchanged but can receive a much tighter analytical remainder. R5 now plausibly admits a genuine finite-time response pilot rather than prohibitively long weak-gap windows once its independent static mass validates. Numeric step and variance remain distinct. This does not open the active/movie confirmation set, change R6, or prove Gate D.
