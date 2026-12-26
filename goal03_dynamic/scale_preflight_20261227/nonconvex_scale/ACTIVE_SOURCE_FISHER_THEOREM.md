# Exact active uniform-source scaling and nonvanishing full-field sign asymmetry

Physical continuous stationary finite Galerkin model, no Gaussian/Hartree approximation, external uniform source h_ext=0, same fixed physical UV scaling. This is a new static physical statement, **not** a camera time-arrow KL or critical exponent.

## 1. The actual stationary Fisher trace

Let R≥3, retained wavevectors |n|≤R (integer), K_n=9|n|², N lattice count, orthonormal real Fourier basis e_i. Parameters u=R/3, g²=3/(2500 R), bare rescaled mass r. B(X)=−KX−rX−(u/6)Π X³+gΠ|∇X|², noise √2. Define V=||X||², G=E_μ〈X,KX〉, A=∫X⁴ with normalized spatial integral. Radial estimate (previous proof)
    <X,B(X)> ≤ −r V−G_X/2−c A,
    c=u/6−g² Kmax/8=R(1/18−27/20000)>0,
where G_X=〈X,KX〉 and A≥V². Nonexplosion, unique positive smooth stationary density p, all polynomial moments. Set a=max(0,−r). Stationary radial identity N=−E<X,B> implies
    E V ≤ v=(a+sqrt(a²+4cN))/(2c),  E A ≤(N+a v)/c.
Higher moments from L V^p similarly. 

Write s=∇log p. Because Σ_i e_i(x)^2=N identically, divergence of active derivative is zero:
    2g ∫ ∇X·Σ_i e_i∇e_i = g∫∇X·∇N=0.
Divergence of quartic is −(uN/2) V. Hence from stationary Fokker–Planck entropy identity
    J=E||s||²=−E div B=Tr K+N(r+(u/2)E V).
This equality is legitimate at any finite cutoff. For clarity, smooth positive stationary p solves Δp−B·∇p−(div B)p=0. Scale balls about x by radius proportional to (1+||x||)^−3; scaled drift and its derivatives and zeroth term are uniformly bounded (constants may depend on R). Local Harnack and interior derivative estimate imply |∇log p(x)|≤C_R(1+||x||)^3, and integrating gives polynomial growth of log p. All stationary moments then justify spatial cutoffs in entropy integration and integration by parts. No hidden entropy assumption.

Now E[X_i s_i]=−1. Cauchy applied to Σ_i sqrt(K_i) X_i s_i gives
    G ≥ (Σ_i sqrt(K_i))² / J
      ≥ (Σ_i sqrt(K_i))² / [Tr K+N(r+u v/2)].
Also E||X_perp||²≥(N−1)²/J. These are genuine model-independent stationary lower estimates for the actual projection, no fitted mass. The zero-mode generator identity is
    E F(X)=g G,   F(X)=r X_0+(u/6)∫X³.
F is odd under global field inversion. This exact mean is the induced uniform-source term, not the mean magnetization alone.

Exact directed rational numeric bounds at illustrative finite-cutoff masses (including original and development):
| R | N | r' | G lower | gG lower |
|---:|---:|---:|---:|---:|
|3|123|1|89.43638|1.7887277|
|4|257|−1.25|187.74418|3.2518245|
|5|515|−2.25|376.37893|5.8308373|
|6|925|−4.5|674.84398|9.5437351|

Actual gG may be larger. No external source introduced. R5/R6 are examples of mathematical bounds at stated masses, not matched physical states.

## 2. A sharper odd-observable moment bound, without N factor

LP Bernstein control is not needed here. For a one-coordinate real trigonometric polynomial of degree R and physical derivative factor 3, ||∂_j X||_4≤3R||X||_4. Self-contained argument: set n=R and θ_j=(2j−1)π/(2n), j=1..2n. Derivative of every exponential frequency k=−n+1,..,n is interpolated by
    T'(x)=Σ_j c_j T(x+θ_j), c_j=sin(nθ_j)/(4n sin²(θ_j/2)).
Indeed c_j=(1/(2n))Σ_{k=-n+1}^n ik e^{-ikθ_j}=−S'(θ_j)/(2n), S=e^{-iθ/2} sin(nθ)/sin(θ/2). The missing k=−n follows by e^{-inθ_j}=−e^{inθ_j}. Taking T=sin(nx) at x=0 gives Σ|c_j|=n, and Minkowski proves L4 bound. Thus ||Π|∇X|²||₂≤27R² A^1/2.

Apply actual generator to A=∫X⁴:
    L A=4[−3∫X²|∇X|²−r A−(u/6)||Π X³||²+g<ΠX³,Π|∇X|²>] +12 N V.
By Cauchy, ||ΠX³||² ≥ A²/V ≥ A^(3/2). Young with u/12 yields
    (u/12) E A^(3/2) ≤ [a+(3g²/u)(27R²)²] E A+3N E V.
Everything is continuous actual stationary, no surrogate. Therefore
    E F² ≤ (|r| sqrt(v)+(u/6)sqrt(E A^(3/2) upper))².
Let μ^- be globally inverted actual stationary law, m=(μ+μ^-)/2, d=(μ−μ^-)/(μ+μ^-). Since F odd and F² even, E_m d F=μF and E_m F²=μF². Cauchy gives
    E_m d² ≥ (g G_lower)²/F2_upper,
    TV(μ,μ^-) = E_m|d| ≥ E_m d²,
    D(μ||μ^-) = 2E_m d atanh(d) ≥2 E_m d².
(The sign KL may be infinite; inequality still valid.) Numerical TV lower at R=3,4,5,6 ≈1.4030e−4,1.0930e−4,1.0880e−4,1.0302e−4, respectively. Distinct from physical irreversible time-reversal KL of any camera.

## 3. Exact macroscopic scaling obstruction in full field

Assume |r'|≤R²/4 (bounded bare physical mass path, includes candidate values here). For R→∞ exact lattice Riemann limits N/R³→4π/3, Tr K/R⁵→36π/5, Σ sqrt(K)/R⁴→3π. With explicit rational directed sqrt and π bounds, the preceding estimates yield
    limsup E V/R ≤11.394151814,
    liminf G/R³ ≥2.80907131,
    liminf g G / R^(5/2) ≥0.09730908,
    limsup E A/R² ≤129.82669555,
    limsup E A^(3/2)/R³ ≤43120.48853,
    liminf TV(μ_R,μ_R^-) ≥6.17799×10^-5,
    liminf D(μ_R||μ_R^-) ≥1.23559×10^-4 nat.
Exact rational proof code contains directed bounds, numeric printed rounded here. Upper G=O(R³) from radial N bound; hence source scaling Θ(R^(5/2)), not a Hartree conjecture. E||X_perp||² is Θ(R) analogously. This is a nonvanishing full cutoff-resolved static asymmetry as the box grows at fixed physical UV, not merely proof that exact finite-cutoff inversion is broken.

Let b=E X0. If |b|=o(sqrt R), then |r b| and u|b|³ and u|b| E||X−b||² are all o(R^(5/2)); the exact zero-mode equation then implies E∫(X−b)³=Ω(R^(3/2)). Thus either uniform rescaled mean is not o(sqrt R), or centered local cubic skewness stays macroscopic in thermal UV normalization. A simple constant recentering cannot assume away the active field source. **This does not exclude emergent symmetry of a fixed infrared projection, does not determine z or θ, and does not prove the h=0 matched path impossible.** It does rigorously establish why critical-manifold/UV source calibration is a central physical question, not just Monte Carlo precision. Tuning conjugate external source may be a legitimate future protocol, but it is a different physical path; no such change is made here. 
