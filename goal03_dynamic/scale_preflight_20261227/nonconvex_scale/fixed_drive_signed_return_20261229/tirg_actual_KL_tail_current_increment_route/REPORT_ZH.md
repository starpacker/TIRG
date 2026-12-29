# Fixed-drive critical KL tail gate: exact stationary increment bound in terms of actual observed current, not whole field energy

Companion Agent3 kl/tail.md (f7ad393) gives true Gaussian detector tail criterion and orbital reverse coupling. This page connects that criterion directly to actual low-mode current estimates being developed in the high-shell proof. It reduces the needed normalized high moments from static field amplitudes to actual observed motion. No equilibrium approximation and no change to physical readings or h=.004.

## 1. Exact stationary Lyons–Zheng-type two-sided decomposition with nonzero current

For the true stationary continuous original physical sign arm,
    dX_t=b(X_t)dt+sqrt(2)dW_t,
    v=b−grad log ρ,
time-reversed stationary diffusion has drift b*=2 grad logρ−b and its own innovation Brownian motion W^rev under the reversed path. For any fixed interval [s,s+T], add the forward equation and the negative reversed equation. In law/on the original path with reversed innovation,
    X_{s+T}−X_s = ∫_s^{s+T} v(X_t)dt
                     + (W_T^fwd−W_T^rev)/sqrt(2).
Both innovation increments are real Brownian with the same marginal moments; no independence between them is asserted. This identity exactly cancels all reversible gradient drift even at fixed physical drive, arbitrary mass and nonlinear interaction. It requires true stationary regularity of original finite box, already established.

Let D_C denote the original fixed gain/noise whitening linear map from physical latent field to a camera's real quadratures. Dimension at each frame fixed 6. For any fixed p≥2, Minkowski and stationary moments give
    ||D_C(X_{s+T}−X_s)||_p
     ≤ C_p sqrt(T)||D_C||_HS + T ||D_C v||_p.
The current moment is the actual observed component of stationary irreversible probability velocity, not full EPR nor unprojected drift. Use only the linear subspace of actual observed modes with their actual detector scaling. Time T remains the prescribed physical time gap in chosen generator coordinates; if using engineering coordinates use T=nh with generator as above, not silently convert to macroscopic τ.

## 2. Sufficient actual KL-tail criterion using only current increments

Agent3 orbital coupling gives valid reverse candidates via stationarity/space symmetries; even identity spatial transform and reflection centered at middle frame yields for five frames
    D_orb² ≤ 2|y_0−y_4|²+2|y_1−y_3|²,
where y_t here is actual NOISELESS detector-whitened signal, and expectation over true stationary forward path. Therefore for each fixed finite p,
    ||D_orb||_p ≤ C_p (sqrt(h)||D_C||_HS + h ||D_C v||_p).
This uses no static normalized amplitude moment bound. If along a verified physical critical trajectory (same h protocol, independent ξ)
    sqrt(h)||D_C||_HS ≤ ξ^{o(1)},
    h||D_C v||_p ≤ ξ^{o(1)} for every fixed finite p,
then ||D_orb||_p≤ξ^{o(1)}. This is a route to tail-to-KL using actual normalized *current* rather than normalized field. Static amplitude moments can be larger and cancel in the difference. If whitened Brownian bound grows polynomially, this particular sufficient route fails; no inference that KL and H really differ. Transforming to rotating/co-moving frame would need exact orbital proof, not assumed.

With any finite-power target H≤h_*=p_B²H_B or H_B and h_*≥ξ^{-O(1)}, top-mass functional obeys
    T_{h_*}(D_orb²) ≤ h_*^(1−2/p) ||D_orb||_p².
Choosing p arbitrary large but fixed (and diagonalizing exponent estimates) gives T_{h_*}(D_orb²)≤h_* ξ^{o(1)}. Agent3's exact detector bound for polynomially many reverse candidates then yields I≤h_*ξ^{o(1)}. The Hellinger second-moment lower I≥2H gives same powers if H lower paid.

## 3. What remains in original TIRG

This criterion directly consumes the actual low-current projection bounds in the critical high-shell source program: the high-index Hodge cancellation / score gradient normalization must eventually control D_C v in fixed Lp; the diagonal surface term cannot be substituted for this whole stationary velocity. Actual detector scales D_C and independent critical time normalization are required. R3 true fixed-g current/weak sign does not supply scale-uniform moments, current direction or h_* lower. Existing radial concentration only polynomially upper bounds detector input; no claim the new sufficient conditions already hold. This route does not price the physical H_A/H_B ratio; it is a separate concrete KL-tail gate compatible with the 15 whole-movie block comparison. No extra acquisition or confirmation; Gate D not passed.

## 4. Replace full current moment by low-history innovations (exact optional projections)

A more targeted sufficient condition uses only true latent low-coordinate history, analytically (does not add any measurement or change original camera). Let X_L denote all retained low coordinates used in proof, including observed legs. Over fixed interval [0,T], forward filtration F_t^+=σ(X_L(s):0≤s≤t), backward filtration F_t^−=σ(X_L(s):t≤s≤T). Denote b_L^+(x)=b_L(x), b_L^−(x)=b_L^*(x); define exact low predictable drifts
    β_t^+=E[b_L(X_t)|F_t^+],
    β_t^−=E[b_L^*(X_t)|F_t^−].
By optional projection of drift, each low process minus integrated drift is a continuous martingale in its respective filtration with deterministic quadratic variation 2I dt, therefore Brownian innovation after sqrt2 normalization. This uses actual adapted conditioning, not a filter ansatz or Markov assumption on low variables. Average forward and negative reverse increment equations:
    X_L(T)−X_L(0) = (1/2)∫₀ᵀ(β_t^+−β_t^−)dt
                    +(B_T^+−B_T^−)/sqrt2.

Set instantaneous marginal current ar v_L(x_L)=E[v_L(X)|X_L=x_L]. At same time t, β^±−E[b_L^{±}|X_L(t)] = δ_t^± are true low-history gains. Then exactly
    (β_t^+−β_t^−)/2 = ar v_L(X_L(t))+(δ_t^+−δ_t^−)/2.
This cancels the instantaneous marginal reversible drift without requiring that hidden trajectory responses be the same; any remaining forward/backward history difference is paid explicitly. For observed whitened linear map D_C on L,
    ||D_C ΔX||_p ≤ C_p sqrt(T)||D_C||_HS + T||D_C ar v_L||_p
                  + (1/2)∫₀ᵀ(||D_C δ_t^+||_p+||D_C δ_t^−||_p)dt.
Hence the orbit tail can be paid from the actual marginal current and true forward/backward history gains rather than the full hidden high-induced instantaneous velocity. This is aligned with the existing critical high conditional pair/filter estimates: the latter should be continued to actual low drift prediction (for both playback arms), measured whitening and normalized p-moments. Actual same-sign forward filter bounds must not silently transfer to reverse score gain; the reverse δ contains true stationary score. This remains a concrete sufficient KL-tail condition, not a claimed critical bound.

## 5. Stronger observed-posterior current criterion: no inverse low-history score gain required

There is an exact further reduction for this tail goal. Let Y be the ORIGINAL complete noisy five-frame film, and choose T between two of its actual exposure times. Write ~tilde X_t=D_C X_t for the no-noise whitened readings, Y_t=tilde X_t+N_t. Take conditional expectation of the exact stationary two-sided increment identity in §1 given Y. The forward and reversed Brownian terms contract in Lp under conditioning. Also, although the latent increment is not itself observed,
    tilde X_t−tilde X_s − E[tilde X_t−tilde X_s|Y]
      = −(N_t−N_s)+E[N_t−N_s|Y],
because Y_t−Y_s is measurable. Its Lp is bounded by a fixed Gaussian noise moment, independently of actual latent field tail. Hence under true stationary fixed-sign law:
    ||tilde X_t−tilde X_s||_p ≤ C_p(1+sqrt(T)||D_C||_HS)
       + || E[∫_s^t D_C v(X_u)du | Y] ||_p.
This is potentially strictly sharper than both §1 full velocity and §4 separate low-history gains. It needs only actual original film's reached conditional projection of integrated current.

One may equally work in equal original forward/reverse playback mixture with direction label ε. Each oriented hidden path has drift grad logρ+εv and its own forward/reverse Brownian innovations; both have the same Brownian marginal bounds. The same proof then yields
    ||tilde X_t−tilde X_s||_{p,mix} ≤ C_p(1+sqrt(T)||D_C||_HS)
       + || E[ε ∫_s^t D_C v(X_u)du | Y] ||_{p,mix}.
For forward p-moment bound, positive-arm measure is dominated by twice the equal mixture; use factor 2^(1/p). This is an actual signed whole-film conditional current, the exact original ε label, no conditional independence assumption. It may be decomposed as posterior direction × conditional current plus conditional covariance; the covariance is real and cannot be discarded.

Therefore a concrete sufficient KL-tail gate is subpower moments of this reached signed integrated current for the two endpoint intervals (0,4h),(h,3h), plus whitened Brownian factor, not full stationary field moments or all current directions. This can be targeted by actual high-filter/marked-window propagation. No claim the posterior current is automatically O(H) or that the tail gate is already passed. All physical Q and original readout fixed.

## 6. Exact divergence martingale payment: use directional current primitive, not velocity norm

A further identity (collaborator) can make §5 substantially cheaper. For any real smooth vector field F of adequate actual polynomial integrability, write the Stratonovich integral along the stationary physical path and along its exact reversal. They are negatives of each other as pathwise line integrals. Replace Stratonovich by Ito on each path (diffusion sqrt2), sum, and use b+b^*=2 grad logρ:
    0 = 2∫₀ᵀ div_ρ F(X_t)dt
          + sqrt2(M_F^fwd+M_F^rev).
Here div_ρ F=div F+F·grad logρ, M are the corresponding Ito martingales. Thus for weighted divergence δ_ρ=−div_ρ,
    ∫₀ᵀ δ_ρ F(X_t)dt = (M_F^fwd+M_F^rev)/sqrt2.
No independence or reversible spectral gap is needed. Conditional projection onto actual movie contracts Lp (also if the identity is used in the two oriented playback arms, same marginal ρ). BDG and stationarity give ||∫ δ_ρ F||_p≤C_p sqrt(T)||F||_p, with finite-R approximation for form-domain fields if desired.

For a true antisymmetric two-form primitive N with v=δ_ρ N, selected whitened camera row of current is divergence of the row primitive. Sum over the fixed observed dimension yields
    ||E[ε∫₀ᵀ D_C v dt | Y_C]||_p
        ≤ C_p sqrt(T) ||D_C N||_{L^p(ρ;HS)}
with appropriate row convention. If only a trial M exists and v=δ_ρ M + R true residual, pay
    ≤ C_p sqrt(T)||D_C M||_p + ||E[ε∫ D_C R dt|Y_C]||_p.
Thus the Hodge-row scale already being investigated for actual signed propagation serves also the KL-tail gate, but here under TRUE ACTIVE stationary density ρ. The passive μ Hodge inverse/covariance is not an active primitive without residual. Negative critical mass or full-measure nonconvexity forbids automatic uniform inverse. No requirement to bound all rows if only camera-visible rows matter. Scalar alternative for p=2: for centered v_i solve A_sym ψ=v_i with A_sym=−Δ−grad logρ·grad; v_i=δ_ρ grad ψ and resulting variance bound ≤2T||v_i||_{H^-1(ρ)}². Higher p needed for the full subpower tail and cannot be inferred from p=2 alone.

This is a new exact finite-drive path identity that matches the directional high-index Hodge program, not a proof that its actual normalized camera row norm is subpower. Keep original detector gain and h physical normalization separate. Independent stationary forward/reverse innovation properties are sufficient; no extra virtual observations in actual protocol.

## 7. Critical normalization check: the Brownian factor is a genuine debt, not bookkeeping

For illustration of why the whitening condition must be proved rather than assumed, suppose independent finite-size matching establishes ξ proportional to R and physical field ψ=φ/√R has a fixed low-mode variance ∝ξ^(−2Δσ). Then the engineering observed power P_q=R E|ψ_q|² scales as R^(1−2Δσ) (in 3D, 1−2Δσ=−η under usual normalization). If detector relative SNR is fixed, ||D_C|| can grow as R^(η/2). With fixed engineering h this is not subpower merely because η is numerically small. These are conditional scaling formulas, not independently established for the actual driven critical family. Even an O(1) unwhitened reference primitive can then leave a positive exponent in the crude martingale tail estimate. To close the exact KL exponent one would need sharper measured-scale cancellation/conditional current projection, or direct normalized increment/low-field moment bounds (or desired true orbit small-ball criterion), not declare small η equal zero. The original noise and time protocol must not be changed to force the proof.
