# Physical actual safe high shell: pointwise mass susceptibility and two-point locality

Mathematics only, true nonGaussian Gibbs at low x=0, even and translation invariant. Scaled ψ=y/√R, V=R³, N=dim high shell, n=N/V, U=V[<ψ,H0 ψ>/2+ũ∫ψ⁴/24], H0=K/R²+r/R²≥c I>0. Physical ũ=u/R=1/3 allowed. Assume on chosen shell and mass neighborhood

    β = 2c − ũ(2+√5)n/(2c) ≥ β0>0.

This holds for sufficiently thin outer safe shell if outer stiffness uniformly positive, but not asserted for full high band. Gap and coefficient bounds actual. No sampling, no active transfer or critical proof.

## 1. Symmetric quadratic Poisson Hessian (stronger p4 condition)

For even quadratic normalized observable F=<ψ,Bψ>/2, B real symmetric uniformly bounded, let Φ solve −L_ψ Φ=V(F−EF), w=∇Φ=D^-1∇F, W=∇w symmetric; D=(−L_ψ+Hess U)/V. w odd, thus mean0 pointwise. Differentiating Witten commutation gives

    D2 W = B − ũ P M_{ψ w} P,
    D2 W=−L_ψ W/V + H W + W H,
    H=H0+(ũ/2)P M_{ψ²}P.

Finite R strong convex drift with polynomial coefficients: Φ=∫_0∞ P_t V(F−EF) dt, derivative flow J≤e^{-cVt}; higher flow derivatives up to needed order satisfy exponential times polynomial moments via variation of constants (D²b linear, D³b constant). Thus w,W and one derivative have finite polynomial moments at finite R, test below justified by smooth truncation and Gibbs tails. No uniform high derivative constant assumed to prove the final estimate.

Test tensor equation against W³; diffusion part nonnegative by convexity Tr W⁴, two H terms yield ≥2c Tr W⁴+ũ∫ψ²ρ_{W⁴}, where ρ_A(x)=e(x)^T A e(x), ||e(x)||²=N. Use |ρ_{W³}|≤sqrt(ρ_{W²}ρ_{W⁴}), then absorb half quartic weight:

    2c E Tr W⁴ ≤ ||B|| N^{1/4}(E Tr W⁴)^{3/4}
                    +(ũ/2) E∫w² ρ_{W²}.

For scalar w(x) odd, Poincare applied to w² and w gives

    (E w(x)^4)^1/2 ≤ (2+√5)/(cV) (E||∇_ψ w(x)||⁴)^1/2.

Proof A² ≤ (B0/(cV))²+4 A B0/(cV), solve quadratic. Since ||∇ w(x)||⁴=(e W²e)²≤N e W⁴e, integrate to get

    E∫w⁴ ≤ (2+√5)² N/(c² V²) E Tr W⁴.

Also ρ_{W²}≤sqrt(Nρ_{W⁴}); Cauchy gives E∫w²ρ_{W²}≤(2+√5) N/(cV) E Tr W⁴. Hence

    (E Tr W⁴)/V ≤ n (||B||/β)^4,
    E∫w⁴ ≤ (2+√5)² n² ||B||⁴/(c² β⁴).

These are actual physical-scale uniform bounds; no Gaussian Wick used.

## 2. Exact mass third cumulant and pressure stability

Z=||ψ||² has B=2I. HS mass derivative (potential U+V t Z) and tensor identity give exactly

    V² cum(Z,Z,Z)=6 E||w||²−ũ E∫ψ w³+(2/V)E Tr W³.

Derivation: differentiate V Cov(F,G)=E∇F·D^-1∇G (D'_Z=∇Z·∇+2I) to obtain 4E||w||²+2E[∇Z·Ww]. Contract D2 W=2I−ũ Mψw with w⊗w, move tensor operator by Gibbs integration by parts, use product rule −L(w⊗w)/V=(−Lw/V)⊗w+w⊗(−Lw/V)−2WW^T/V. This gives 2E[∇Z·Ww]=2E||w||²−ũ E∫ψ w³+2E Tr W³/V. No Gaussian approximation. Uniform HS gap bounds first term; strong convexity gives E∫ψ⁴≤C, and previous L4 and normalized Schatten4 bound the latter terms by Hölder. Hence |V² cum3 Z|≤C uniformly on the safe mass interval.

Normalized pressure P(r̃)=V^-1 log partition has P''=V VarZ/4, P'''=−V²cum3 Z/8 (r̃ enters U as V r̃ Z/2). Given true shell pressure comparison sup|P_full−P_reduced|≤ε=O(b/V) (root existing report), and both shells satisfy uniform β,c on a fixed interval, central second differences on any interior mass give

    |P''_full−P''_reduced| ≤ C t +4ε/t².

Choose t=ε^(1/3) within interval: pointwise actual V VarZ stability O((b/V)^(1/3)); for b=O(R²), O(R^-1/3). This is no longer only averaged stability; no claims outside safe shell.

## 3. Actual HS two-point locality under same condition

For any lost-shift boundary subset B0 rank b, pointwise P_B0 w is odd. Applying the same Poincare squared inequality to its evaluation vector e_B0 with norm²=b, and (e_B0 W²e_B0)²≤b e_B0 (P_B0 W²P_B0)^2e_B0, yields

    E∫|P_B0 w|⁴ ≤ C b/(c² V²) E Tr W⁴=O(b/V).

For complex subset split real/imag or symmetric union, only fixed constants change. Thus E∫ψ²|Q M_a w|²≤C sqrt(b/V) (leaked shift equals phase times exact boundary projection). This pays earlier weighted boundary trace directly from actual Poisson derivative, not dimension alone. Use gradient z'=D^-1∇O_a, real/imag separately, where O_a quadratic Hess bounded uniformly. Although S_a∇O0 is not exactly a gradient, ∇O_a=S_a∇O0+O(R^-1) source. Exact identity

    <f_a,D^-1 Sg>−<f,w>=<z',(S D−D S)w>+<f_a,Sw>−<f,w>.

The latter source term O(R^-1/2) and kinetic commutator O(R^-1) as previous report; quartic commutator now O((b/V)^(1/4)) by paid weighted trace square roots and global HS weighted norm. Therefore actual normalized V Cov(O_a,Z_-a)−V Cov(O0,Z0)=O(R^-1/4) for any fixed charge, safe shell. Same for quadratic-quadratic other bounded linear multipliers. This is actual physical nonGaussian 2pt locality, not full three-point/active camera.

Independently checked root alternative general Schatten-p bootstrap: integration by parts test ℓ|ℓ|^{p−2}|f|^p with ℓ=ψ(x) gives X²≤(p−1)n/c||f||p²+p√n/(c√V) X||∇f||p; solve X≤sqrt((p−1)n/c)||f||p+p√n/(c√V)||∇f||p. LSI + centered Poincare gives ||f||p²≤(p−1)/(cV)||∇f||p², and evaluation vector trace Jensen supplies claimed coefficient (2p−1)n/(2c²). That more general nonsymmetric linear-source proof compatible with this stronger symmetric p4 closure.

No new physical simulations, no original model or gate altered. Safe thin-shell control alone does not propagate to full effective low measure, actual active state, or critical Jp.
