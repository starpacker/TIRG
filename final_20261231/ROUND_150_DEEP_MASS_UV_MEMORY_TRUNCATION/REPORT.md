# R150 — Deep-mass M1: the true UV field forgets its own remote state at a uniform physical rate, even along arbitrary low histories

31 December 2026. An analytical result for the **original** zero-external-field active M1, full fixed mass range 0≤β≤.234, not just the already certified small noncritical window. Use the actual sharp physical sphere, fixed a=.18√3 and D=1/V. No new physical integrations or confirmation access. This isolates a genuine part of the difficult deep-shifted-criticality bottleneck, but does not settle the residual low-mode nonlinear dynamics or Gate D.

## 1. Exact splitting and true high-block contraction

Write K=−Δ, G=I−.15K, M=G^−1, and P_L,P_H the orthogonal Fourier projections within the original |k|≤1 sphere onto |k|<1/4 and |k|≥1/4 respectively. They commute with G,M,K. For any full field X, the true Jacobian obeys the already verified R106 common-metric inequality

    −<Gu,(Db(X))ᵀ u>
      ≥ −β||u||_G²+5.112 <Gu,Ku>
        +(1/15)||Xu||²+(.15/6)||u∇X−c_a∇Gu||²,
    c_a=6a/.15.

For any prescribed continuous physical low path y_t in P_L, define the *mathematical* high block evolution

    dz_t=P_H b(y_t+z_t)dt+√(2D) P_H dW_t,

which is not an independent physical experiment; its low path is an input. Compare any two solutions z, z' driven by the **same** high Brownian path and same y_t (possibly state-dependent chosen from the true full trajectory). Write Δ=z−z'∈H and u=MΔ∈H. Along the straight segment X_r=y+z'+rΔ, r∈[0,1], apply the preceding inequality since

    <MΔ,Db(X_r)Δ>=<Gu,Db(X_r)ᵀu>.

Because <Gu,Ku>≥(1/16)||u||_G², the common low-free spectral gap is

    λ_* = 5.112/16−.234 = .0855 > 0.

The noise cancels exactly. Pathwise for E=||Δ||_M²=||u||_G²,

    (1/2) E' ≤ −λ_* E
                  −∫_0^1[(1/15)||X_r u||²+(.15/6)||u∇X_r−c_a∇Gu||²]dr.

Therefore

    ||z_t−z'_t||_M ≤ e^(−λ_*(t−s)) ||z_s−z'_s||_M.       (1)

No thermal moment, Gibbs law, near-critical hypothesis or independence of y and W_H is used. It is a deterministic difference inequality for the same forcing paths, including the true low history. It remains valid at β=.15625 and β=.234 and at all original volumes with the projection defined as above. The high band has asymptotically 1−(1/4)^3=63/64 of the retained Fourier degrees of freedom, so most physical modes have this unconditional *conditional-input* contraction even if the full field is not proven to have a uniform gap.

This does not mean the true marginal high field has short unconditional correlation, because its low input y_t can carry long memory. It also does not make the high noise independent under conditioning on the true low history. Both distinctions are essential.

## 2. Integrated weighted difference cost from the full signed energy

Denote the real interval [s+L,s+L+T] by J, with T finite fixed. Integrating the difference inequality gives

    ∫_J∫_0^1 ||X_r u||² dr dt ≤ (15/2) E(s) e^(−2λ_*L),
    ∫_J∫_0^1 ||u∇X_r−c_a∇Gu||² dr dt ≤ (3/.15) E(s) e^(−2λ_*L).

Because ||∇G u||²=||∇Δ||²≤||Δ||²≤E(t), (1) bounds its integral from s+L to infinity by E(s)e^(−2λ_*L)/(2λ_*). Therefore

    ∫_J∫_0^1 ||u∇X_r||² dr dt ≤ C E(s) e^(−2λ_* L),
    ∫_J ||Δ||² dt ≤ C E(s) e^(−2λ_* L).                 (2)

This actual weighted product control avoids a pointwise upper bound on X or dimension-growing Bernstein bound on Δ.

## 3. A true low-mode drift history truncation theorem

Take the exact stationary original trajectory X_t=y_t+z_t, with y=P_L X, z=P_H X. Starting at time s, let z'_s=0 and evolve the above auxiliary high block with **the actual low history and the actual high driver** on [s,s+L+T]. Existence follows for finite dimensions by local polynomial drift and the difference contraction relative to the existing true solution (the latter prevents explosion); all statements concern this mathematical comparison. Not a sample from the conditional stationary high law. Original radial moment proof R122 gives E||X_t||²≤13, independent of volume, for the boxes with N/V≤5 (in particular all sufficiently large boxes) throughout β≤.234, and G eigenvalues≥.85. Thus E E(s)=E||z_s||_M²≤13/.85. Also for any r∈[0,1],

    ||X_r(t)|| ≤ ||X_t|| + ||Δ(t)||,

so E∫_J∫_0^1 ||X_r(t)||² dr dt≤ C(T+1) uniformly in s,R,L. The same bound holds with one or two spatial derivatives because each X_r lies in the original |k|≤1 band (||∇X_r||,||Δ_sp X_r||≤||X_r||).

Consider a deterministic smooth low test f∈P_L with ||f||∞+||∇f||∞+||Δ_sp f||∞≤K_f independent of volume; a normalized real Fourier coordinate or the Haar uniform spatial average is an example. The low-projected linear drift difference is exactly zero because Δ∈H. The nonlinear difference is

    <f,b(X)−b(X')>
       = ∫_0^1 [−(1/6)<f X_r²,Δ> + 2a<f,∇X_r·∇Δ>] dr.

The active term satisfies |<f,∇X_r·∇Δ>|≤K_f ||X_r||·||Δ|| by band limitation. The cubic term demands more care: Δ=G u=(I+.15Δ_sp)u and periodic self-adjointness give

    <f X_r²,Δ>=<G(f X_r²),u>.

This identity is on smooth periodic functions: no assertion that f X_r² itself is retained; pairing with retained u makes unprojected integration by parts legitimate. The product rule gives

    G(f X_r²)
      = f X_r² + .15[(Δ_sp f) X_r²
                    +4∇f·(X_r∇X_r)
                    +2 f|∇X_r|² +2 f X_r Δ_sp X_r].

Every term paired with u is bounded by

    C K_f ||X_r|| [||X_r u|| + ||u∇X_r||].

For example the ∇f term uses ||X_r u||·||∇X_r||, the |∇X_r|² term uses ||u∇X_r||·||∇X_r||, and the Laplacian term uses ||X_r u||·||Δ_sp X_r||. No L∞ of X_r or weighted quartic moment is introduced.

Cauchy in space/segment/time and probability, with (2) and the uniform Haar second moment, proves

    E ∫_(s+L)^(s+L+T) |<f,b(X_t)−b(y_t+z'_t)>| dt
       ≤ C K_f sqrt(T+1) exp(−λ_* L).                    (3)

All constants independent of R and β across the original deep fixed-mass interval. In particular (3) is an actual low-average drift result, not a finite-R diagnostic or a sufficient condition requiring unknown conditional high moments.

## 4. Meaning for the unresolved critical gate

The true high band of the original model can be represented for purposes of integrated low drift by a causal functional of a finite recent low history and recent high driving noise, with uniform exponentially small error in discarded high initialization, even at the deep candidates. For the physical *unnormalized* low average (3) has a uniform fixed physical memory cutoff for any fixed absolute target error. For the normalized fluctuation √V<f,X>, the error is at most C√V e^(−λ_*L); choose L≥(q+1/2)log(V)/λ_* for a polynomially small V^-q accuracy (this is a sufficient, not necessary, horizon).

This removes an explanation in which the UV block sustains an independent slow memory **with identical low path and high noise**. It does not rule out UV feedback depending on the recent low history, delayed conditional forces, or giant collective low-mode fluctuations. In particular a uniform contraction for prescribed y cannot be transferred to the full evolving pair with *different* y paths; this is precisely where original criticality could reside. The true low dynamics remain a history-coupled stochastic system, and the residual signed low susceptibility/critical clock is not closed. The actual high driver is not conditionally independent of y, so replacing it by fresh conditionally independent noise or using a frozen Gibbs conditional distribution would be incorrect. No common critical family or Jp dominance follows.

This is a genuinely deep-mass analytic reduction rather than another optimization of the thermal point-probe constants, but **Gate D remains INCONCLUSIVE / NOT PASSED**.
