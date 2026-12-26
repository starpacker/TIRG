# Fixed-box physical mass tangent: sign-paired witness control and certified continuous burn error

This is a parameter-sensitivity preflight in the original 123-mode physical box, h=.004, nonzero bare g=.02, same cameras. The perturbation is B_ρ(X)=B(X)−ρX at ρ=0; it does NOT define the physical correlation length or a critical scale path. No confirmation was opened. The new witness estimators do not themselves upper-bound camera KL or certify the slope.

## 1. Stationary parameter derivative without density differentiation

The original exact drift contraction proved earlier gives ⟨h,DB_ρ(X)h⟩≤−(1+ρ)||h||²−.136⟨h,Kh⟩ at |g|=.02. The passive g=0 obeys the same bound. In any compact interval of ρ around zero with 1+ρ>0, the true additive diffusions have a stationary causal pullback from the same two-sided Brownian source, and uniformly finite polynomial moments (B_ρ(0)=0; Itô radial moment recursion). Difference quotients converge in every finite Lp to
    dZ/dt = DB_ρ(X) Z − X,
    Z_t = −∫_{−∞}^t J(t,s) X_s ds.
The derivative follows by subtracting the two drift equations, dividing by the parameter difference, using uniform contraction, the polynomial second derivative and moment bounds. Thus ||Z||_p≤||X||_p/(1+ρ). For polynomial camera witness Φ, differentiate its expectation by the chain rule along X,Z and independent sensor noise. No stationary log-density derivative has to be evaluated.

A camera's odd-kx sign Ward identity persists under the even mass perturbation. With shared driving noise and initial source, the even control [Φ'_(+g)+Φ'_(−g)]/2−Φ'_0 has exactly the desired true stationary mean: plus/minus means agree, and the passive reversible time-odd expectation and its derivative vanish. For B's original weighted triad, the polynomial is odd under global X↦−X, which maps ±g; the odd half-difference is exact for its stationary derivative. This use of the two sign-related systems does not change the observed original g. Numerical finite-burn passive means are not assumed zero.

The original A resonance uses Re(X_a X̄_d² early times X_c late−reverse), four edges averaged. The three powers use pair differences across the same edges; their independent Gaussian camera noise expectations are included analytically. B uses the original weights h w_i/I_i(h), w=(−.115,−.195,−.92), modes a=(1,0,0),d=(1,1,0),l=(−2,−1,0), as in density_tri_lag/REPORT.md. No new target observables.

## 2. Rigorous original continuous finite-burn bias

Couple stationary X and a forward diffusion Y starting from the same fixed mass-independent initial Gaussian γ_init=N(0,(K+2.974)^−1), using common noise. Use stationary tangent Z and finite-burn tangent H started at zero. At the nominal ρ=0 put M_p=||X||_p and D_p=M_p+||Y_0||_p, with stationary X0 and Y0 coupled arbitrarily. Contractivity gives
    ||X_t−Y_t||_p≤D_p e^(−t),
    ||H_t||_p≤M_p+D_p t e^(−t).
The exact Fourier projection and normalized spatial integration yield
    ||D²B(X)[u,v]||≤(123||X||+C_g)||u||||v||,
    C_g=2|g| sqrt(Kmax ΣK_i).
Indeed the passive derivative is −Π X u v, bound ||X||∞||u||∞||v||≤123||X||||u||||v||; the active derivative is 2gΠ∇u·∇v with the displayed Cauchy bound. At ρ=0, use Hölder in three L^{3p} factors and variation of constants in the exact difference ODE to obtain
    ||Z_t−H_t||_p ≤ e^(−t)(M_p+t[D_p+(123(M_{3p}+D_{3p}/2)+C_g)D_{3p}(M_{3p}+D_{3p}/e)]).
No discretization premise.

All required active M_p are bounded using original exact Gaussian density-radius certificate: ||r||²_(2,γ)≤1+(.4251917227372341)^2, γ=N(.824 e0,(K+2.974)^−1); use Gaussian even moments. Negative g has the same moments under sign symmetry. Passive invariant density is γ_0=N(0,(I+K)^−1) times exp(−∫X⁴/24)/Z, with Jensen Z≥exp(−(Σ(1+K)^−1)^2/8), hence its density ratio square norm is at most this inverse Z. Moments of the generalized noncentral Gaussian norm² from exact rational cumulants are evaluated by Bell recursion. Roots and exponential constants outward.

For any degree-d monomial with fixed coefficient, derivative difference at t≥S is bounded by d[δ_H ~M_d^{d−1}+(d−1)~H_d δ_X ~M_d^{d−2}], by telescoping and Hölder. Each mode has absolute value≤field norm and all moments refer to respective frames. Time reversal contributes the two monomials and edge averaging the normalized weight. B's fixed weight sum≤1.23 exp(.324) since I_i(h)/h≥exp(−81h). Pair-power sensor corrections are quadratic and also paid. For S≥1 use t exp(−t)≤S exp(−S).

The resulting continuous burn-only absolute bias upper at S=40 is A resonance 1.102e−9, A pair 1.102e−9, B weighted triad 8.579e−11; S=45 yields A 8.351e−12 and B 6.503e−13. At S=6 the conservative bounds are entirely inadequate: the development rows below cannot be promoted to a stationary derivative estimate. The preceding theorem holds for continuous dynamics only, not the explicit Euler integrator with its possible rare-field instability.

## 3. Exact conditional innovation control (numerical and continuous forms)

For f,g polynomial frame functions, one segment is g(X_0) f(X_h)−f(X_0)g(X_h). At one numerical step j with conditional Gaussian transition, replace f(X_{j+1})−f(X_j) by E[f(X_{j+1})|past]−f(X_j), and similarly for g. Summing the removed martingale differences multiplied by the initial segment factors has zero expectation, even before stationarity. The analytic mass tangent obeys the derivative of the numerical map, H_{j+1}=aH_j+b(DB(X_j)H_j+QH_j−X_j), deterministic at this step given the past; thus differentiate the conditional mean exactly as well. For f linear, g a product of non-opposite proper complex modes, conditional mean is product of conditional means (repeated b² has zero nonconjugate covariance). For |X_i|², add innovation variance c_i²; derivative is 2 Re(conj(mean_i) H_{j+1,i}) as q is fixed independent of ρ. This is precisely an unbiased conditional-innovation control for the numerical distribution, not a claim about convergence to the true continuous diffusion. The continuous equivalent is subtracting the Itô martingale (and its parameter tangent) so the remaining expression is a drift integral.

Further center each pair power by its OU comparison variance, in addition to paying fixed camera noise, since the differences of single-frame means have zero true stationary expectation for all ρ. For nonopposite eigenmonomials f,g, the OU semigroup has decay rates α,β, and fg is eigenmonomial of α+β (independent modes in centered powers). Put ψ=[(e^(−αh)−e^(−βh))/(1−e^(−(α+β)h))] fg. Adding P_h ψ−ψ is exactly zero at physical stationarity, and cancels the entire conditional OU baseline arrow fluctuation. Use the same conditional Gaussian increment calculation to remove its martingale, no fitting to held results. Derivatives of these zero-mean stationary controls are again zero for mass-independent ψ. For finite burn/explicit time step their bias must be separately priced; numerical development reports only variance and algebraic checks.

## 4. Why not claim numerical convergence: an implicit strong-error theorem

For a stable exact backward Euler alternative y_{n+1}−hB(y_{n+1})=y_n+√(2h)ξ_n, the resolvent is (1+h)^−1 Lipschitz by global contraction. Its mass tangent satisfies (I−h DB(y_{n+1}))H_{n+1}=H_n−h y_{n+1}. Start this theoretical comparison at the same exact stationary X,Z; a separate finite-burn/numerical initialization price is needed in practice.

For the exact state step relative to the same implicit equation, local defect r_x=−∫_0^h s LB(X_s)ds−√2∫_0^h s DB(X_s)dW_s, by Itô and integration interchange. The deterministic term has Lp norm≤C_d h², C_d=||LB||_p/2; the martingale term Lp≤C_m h^(3/2), C_m=√(2(p−1)/3)||DB||_(HS,p). The latter follows directly by Itô on |M|^p then Hölder, giving d||M||_p²/dt≤(p−1)||σ||_(HS,p)². For p≥3 use Taylor inequality
    E|e+m|^p ≤ E|e|^p + C_p (||e||_p^(p−2)||m||_p²+||m||_p^p),
    C_p=p(p−1)2^(p−4),
since the martingale is centered conditional on the initial filtration. For p=2 the exact variance is even simpler; C_p=1 is safe. If ||e||_p≤K h and h≤1, concavity of the p-th root gives ||e+m+d||_p≤Kh+h²[(C_p/p)(C_m²/K+C_m^p/K^(p−1))+C_d]. Pick K≥max(2C_d,C_m,2√(C_p/p) C_m) and divide by (1+h). Induction gives uniform strong order one, not an h^(1/2) accumulation of local Brownian defects.

For the tangent let F(X,Z)=DB(X)Z−X. The exact analogous defect uses joint generator ℒF=D²B[B,Z]−B+DB(DB Z−X)−123 Z and martingale matrix D_XF=D²B[·,Z]−I. The same recurrence applies, with extra force h[(DB(X_{n+1})−DB(y_{n+1}))Z_{n+1}−(X_{n+1}−y_{n+1})]. If state error in L^{3p}≤K_X h≤1, its Lp norm is at most h² K_X[(123(M_{3p}+.5)+C_g)M_{3p}+1], using the stationary ||Z||_{3p}≤M_{3p}. This supplies a rigorous stationary-start tangent order-one bound.

The explicit polynomial constants in implicit_bound.py use derivatives of the actual drift; ΔB=−123 X+2g(ΣK)e0, and Δ_XF=−123 Z. Norm bounds by Gaussian moments and the original density radius yield K_X,4≈5.62e5, K_X,12≈3.20e6, K_Z,4≈6.82e9, with h≤3.12e−7 in the latter bound. These are very loose and not useful precision guarantees for the Euler runs below. They show why replacing the original method by a stable implicit step without exploiting weighted spectral cancellation is not yet enough. No actual implicit trajectory is claimed.

## 5. Development results, independent numerical checks

Two independent 64-path finite Gaussian-past rows, burn 6, same original five frames: even±g minus passive A derivative variance reduction 9.29–21.02×; B odd half-difference 6.56–8.09×. For raw witness values (not derivatives) A gain 632–4674×, B 517–651×. These are variance estimates, not confidence bounds. The original analytic tangent map agrees with an independent mass central difference to 1.56e−11; exact 3-point Gaussian cubature of all 14 conditional polynomial channels agrees to 5.60e−17.

Two further independent 32-path rows with exact discrete innovation control: combined parity+martingale derivative variance gain A resonance 2265× / 233×, A three powers 10.7–275.8× across rows; B 71.3× / 123.5×. Telescoping residual ≤3.47e−18. Centered pair stationary OU control further reduces the pair derivative variance 4.31–7.73× on one row and 1.62–2.37× on another, but resonance worsened in one row (gain .684) and B changed negligibly. Keep those negative results. The initial implementation shape failure was at numerical code level and is preserved; repaired polynomial conditional expectation and tangent checked independently. Exact initial numerical X,H and RNG state saved for same-film replay, not new physical acquisitions.

Absolute stationary derivative precision remains unknown: development burn/time discretization errors are not certified and the weak A signal requires much smaller standard errors. The very conservative actual continuum burn price suggests ≥40 time units for sub-1.2e−9 burn-only bias, while the crude strong time-step price fails practical feasibility. This is a method-development gain, not proof of an original KL endpoint or the cross-scale ratio. Next exploit stationary Poisson controls with exact mass-differentiated generator and spectral implicit-explicit step pricing rather than increase trial counts blindly.
