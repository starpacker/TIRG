# R156 — Deep low-form diagnostic: unadapted restoring margin and a fresh score bound under genuine adaptive state weighting

31 December 2026. Original zero-field fixed-drive M1, β≤.234. No new physical acquisition or confirmation. Two distinct results: a retrospective original static archive calculation (not a stationary certificate), and a genuine volume-uniform positive lower form for delocalized low profiles (not sufficient numerically to pay the deep mass). This identifies the remaining gap more precisely without declaring Gate D passed.

## 1. Retrospective unadapted-profile diagnostic from already authorized raw moments

Use R153 sign-controlled form with a single common analytical parameter choice

    s=.095, k_c=.8, b=.1, reserve ρ=.05, ε_0=.5.

These are **retrospective proof parameters**, not prespecified before the archive and not changes to any model/protocol. Exact definitions give α_s=.103333..., d_s=2.861052..., γ=.000253782..., d_L=2.762655...>0 and A_0=.905 [(d_s−.1)·.64−β−.05] >0 for the whole tested interval. Drop the nonnegative |∇X|² in W_eff. For any probability distribution with nonnegative Y=X² and moments z=E Y,Q=E Y², Cauchy or Jensen under Y-size bias gives

    E[A_0 α_s Y/(A_0+α_s Y)]
      ≥ A_0 α_s z²/(A_0 z+α_s Q) = B(z,Q).

This identity holds also for a spatial-time empirical distribution. For the uniform spatial profile l=1, its scalar restoring form in the empirical measure is bounded by B−β. For other deterministic fixed spatial profiles, population translation invariance gives the same B(z,Q) lower if the actual true stationary moments are known; empirical spatial averages alone do not guarantee deterministic nonuniform profiles have identical lower bounds.

Read the already reconstructed raw z,Q and leave-one chain moments in immutable R122 RESULT.json (original F=0 R4/R5, no separate conjugate-field data, no new sampling). Use raw Q and raw z; both are finite-burn moment estimates only, not certified population data. For fine-step pooled samples:

| R | β | B pooled | pooled margin B−β | smallest leave-one margin |
|---:|---:|---:|---:|---:|
|4|.234|.244106|.010106|.008752|
|4|.200|.218926|.018926|.017474|
|4|.175|.201091|.026091|.024614|
|4|.15625|.188406|.032156|.030701|
|5|.234|.247567|.013567|.011166|
|5|.15625|.192799|.036549|.033881|

All six coarse pooled rows and every coarse/fine leave-one case also have positive arithmetic margin; minimum across both discretizations and all leaves is .00847. Full values in STATIC_GUARD.json. This is **not a new physical PASS or independent blind check**: finite-burn, actual invariant-law and thermodynamic errors, and parameters chosen retrospectively, are unclosed. It does show that the sign-controlled deterministic/uniform profile bound is not hopelessly below the observed scale of mass/field statistics, even at the deeper β. In contrast to simply estimating an instantaneous scalar restoring coefficient, B is the saturated form after allowing the high adaptive component to minimize the quadratic cost.

The actual long-wavelength tangent can depend on the full microstate and preferentially occupy low-field regions. Substituting unweighted moments z,Q for its weighted moments is invalid. The crucial missing part is precisely the field-dependent profile weighting, not these nominal unadapted averages.

## 2. A true finite-time exponentially integrable global score

Use R154 high Fourier terminal shifts on the final .1 physical time interval, but start the observation block 1 physical time earlier. Let arbitrary complete initial state x at t=0, observe at t_*=1.1. Let U=D∑_H Z_i e_i, high score vector from the last .1; H may be any symmetric complete high Fourier union, e.g. R153 cutoff .8 (then n_H positive fixed proportion in large volume). For a true drift realization its martingale bracket trace satisfies

    A_* := tr[U]_final ≤ C ∫_1^1.1 (1+Q(X_t)+||X_t||²)dt.

Indeed each score coefficient is θ'e_i−θ Db(X)e_i, trace is D/2 sum over i of squared coefficients; the shell estimate R154 or simple Cauchy/orthogonality pays it with (N/V)(1+Q+z+G), bounded by C(1+Q). No exponential bound on local field spikes was assumed. R108 actual coming-down Lyapunov gives some δ>0 with

    sup_(large R, initial x, β≤.234, t≥1) E_x exp(δ Q(X_t)) <∞.

Jensen over the .1 interval thus gives uniform E_x exp(c_0 A_*)≤C for a fixed positive small c_0. A Hilbert-valued stochastic integral with this trace bound has a useful norm exponential moment, proven as follows rather than assuming Gaussianity:

Let F(U)=sqrt(1+||U||²). Its gradient norm≤1, Hessian operator≤1. Itô gives F(U_final)≤1+M_*+A_*/2, for a scalar continuous martingale M with [M]≤A_*. For c>0 small,

    E exp[c(M_*+A_*/2)]
      ≤ (E exp[2c M_*−2c²[M]])^(1/2)
        (E exp[c A_*+2c²[M]])^(1/2)
      ≤ (E exp[(c+2c²) A_*])^(1/2).

The first factor ≤1 by the positive exponential local-martingale supermartingale bound (localize if needed). Therefore for some c,C>0 independently of full volume and initial x,

    E_x exp(c ||U||) ≤ C.                              (1)

This is a global Hilbert norm assertion. It does not bound U(y) uniformly in space or grant an exponential moment of ||U||².

## 3. Charge score tails to the genuine terminal state Dirichlet form

Let a(X_t*)=||l(X_t*)||_2, where l is any real state-dependent spatial profile in the original low band. Conditional on x, its square is a terminal density weight. Actual finite-time conditional LSI from R104/R108 gives

    Ent_(P_t*(x,.))(a²)≤2D C_t* E_x||∂_X a||².

This is not a deep stationary LSI. The joint trajectory entropy of a terminal density tilt equals its terminal entropy. For K>0, apply entropy variational inequality to g=||U||1_(||U||>K) with tilt a², using (1) with c'=c/2:

    (c/2) E_x[a² g] ≤ Ent(a²)+log E_x exp[(c/2)g] E_x a²
                          ≤ 2D C_t* E_x||∂_X a||²
                            +C exp(−cK/2) E_x a².

Integrate against the actual invariant law at the start and use ||∂a||≤||∂l||_HS (a=0 handled by regularization). Thus for stationary terminal profiles,

    E[||l||² ||U||1_(||U||>K)]
       ≤ C_1 D E||∂_X l||_HS² + C_2 exp(−cK/2) E||l||².       (2)

This is a true volume-uniform global score-tail form estimate, with the appropriate actual adaptive state penalty. It uses no independence between the score and l. Constants depend on the original full range, but have not been made small enough for the deep bare mass threshold.

## 4. A uniform positive adaptive lower on delocalized low profiles

For clarity suppose the real low l(X,y) is normalized E||l||²=1 and satisfies the deterministic delocalization condition

    ||l(X,. )||_∞ ≤ K_l ||l(X,. )||_2

with fixed K_l independent of volume and state. This includes arbitrary state-dependent scalar amplitudes of the spatial zero mode, and bounded combinations of finitely many normalized global Fourier modes. It does not cover arbitrary localized low lattice paths or critical field-adaptive profiles.

Let r=A_0/α_s>0 and f(x)=x/sqrt(r+x²). Define q_l=E∫ l² f(X)^2 ∈[0,1], e=D E||∂_X l||_HS². Apply actual terminal shift IBP with each high e_i and the test ∫e_i(y) l(X,y)² f(X(y))dy. This test varies l too; no frozen l assumption. Summation gives the exact identity

    n_H E∫ l² f'(X)
        = E∫ U l² f(X)
           − 2D E∑_H ∫ e_i l f(X) ∂_i l.

The last term has absolute value ≤2sqrt(n_H e q_l), by ∑ e_i²=N_H pointwise and Cauchy. Since f'=(1−f²)^(3/2)/sqrt(r), Jensen under the probability weight l² gives the lower n_H(1−q_l)^(3/2)/sqrt(r) on the left. On ||U||≤K, the first term's absolute contribution ≤K_l K sqrt(q_l): use spatial Cauchy with ||l||∞≤K_l||l|| and then expectation Cauchy. On the tail use |f|≤1 and (2). Thus

    (n_H/sqrt(r))(1−q_l)^(3/2)
       ≤ K_l K sqrt(q_l)
           +K_l[C_1 e+C_2 exp(−cK/2)]
           +2sqrt(n_H e q_l).                           (3)

This actual inequality contains no local conditional-noise independence or unknown weighted quartic moment. Choose K large fixed so the tail constant is below a quarter of n_H/sqrt(r), and then take e sufficiently small (fixed thresholds uniform in V). If q_l were also sufficiently small the RHS would contradict the positive LHS. Consequently, for every fixed K_l,

    inf_(delocalized l, E||l||²=1)
       [D E||∂_X l||² + E∫ W_eff(X)|l|²] ≥ c(K_l)>0

uniformly in the full original deep mass range (take K_l bounded, n_H bounded below, and A_0,r fixed as above). Here W_eff≥A_0 f(X)^2. The claim follows by the dichotomy that e is above its small threshold or q_l is bounded below. Approximations extend from smooth terminal tests to the state derivative form domain by the actual moment/conditional LSI arguments.

The constant is not asserted >β at either deep candidate. This result is a genuine state-adaptive **global/delocalized** positive lower form, not a proof for all state-adaptive low profiles. The precise debt remaining for R153 is still to control spatial localization with the kinetic cost and obtain a lower constant greater than the negative bare mass. No volume-dependent scalar concentration counterexample may simply be ignored.

## 5. Verdict and reproducibility

The retrospective unadapted archive guard suggests the static magnitude is within range, but is not independent thermodynamic evidence. The analytical terminal score argument gives finite uniform global form control and an actual delocalized excitation gap, not a deep full stationary gap. This combines R108 coming-down, R154 exact conditional score and R153 saturated potential in a new way, rather than tuning the separated selected-point probe coefficients. The original deep shifted criticality remains undecided. Gate D, the original critical Phase04/05, and the full Nature headline remain not passed.
