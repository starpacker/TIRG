# Supplement: compact proofs, immutable evidence, and limitations

This supplement is the reviewer-facing proof map for the bounded alternative manuscript. It does not replace the full technical proofs at immutable commits. Scalar-field uniform-volume results depend explicitly on the actual entropy and cutoff estimates on the independent collaboration branch. No new physical trajectories or original confirmation records were used in this final sprint.

## S1. Exact original scalar model and extensive full-state EPR

For the physical cutoff |k|≤1, normalized Haar norm, V=R³, D=1/V, and N/V→4π/3, the original drift is b=(-9K+β)X−PX³/18+aP|∇X|², a=.18√3. The conservative potential is H=9<X,KX>/2−β||X||²/2+∫X⁴/72. Quartic confinement gives nonexplosion, a unique positive smooth finite-box invariant density ρ and finite polynomial moments.

Let z=E||X||²,Q=E∫X⁴,G=E||∇X||². The true stationary generator identity is
    0=−18G+2βz−Q/9+a E∫X² KX+2N/V.
Using ||KX||²≤G, Young gives a E∫X²KX≤9G+a²Q/36. Since Q≥z², N/V≤5 eventually and β≤.234, obtain z<13,Q<149. Set S=∇_X logρ, j=b−DS. Stationarity div(ρj)=0 gives orthogonality to all gradient fields, hence the exact Fisher trace
    E||S||²=VN(9 kbar−β+z/6), kbar=tr K/N,
from −E div b; active divergence vanishes because Σ_i e_i(y)²=N is constant. Confined smooth tails support integration by parts.

### S1.1 Curl lower and uniform upper

For ζ=clip(X,−16,16), write multiplication M_ζ projected and B=[M_ζ,K]. The solenoidal test Y_i=−ρ⁻¹Σ_j ∂_j(ρ B_ij) is orthogonal to gradients since B is skew; clipping can be approximated by smooth 1-Lipschitz functions. The antisymmetric active derivative gives
    E<Y,j>=aN E<ζ, WX>;
    w_R(k)=N⁻¹ Σ_{|p|,|p−k|≤1} (|p|²−|p−k|²)²;
    ||Y||_{L²(μ)} ≤ N+16 √(E||S||²).
From score integration E X_i S_i=−1 and weighted Cauchy,
    U=E<X,WX>≥(Σ√w_i)²/(VN C_R), C_R≤67/6.
The sphere-overlap polynomial gives w_R(k)≥.056|k|², w_max≤.08, mean |k|≥.7 for sufficiently large R (uniform boundary-voxel error). Hence U≥.0098. Clipping correction E||X−ζ||²≤149/(16·16²) yields
    E<ζ,WX> ≥ U−√(149·.08 U)/64 > .00445,
evaluated at U=.0098 because residual is increasing. N/V≥4 eventually; therefore 1+16√((67/6)/4)<28, and E||j||²>.0972(.00445)²/28²>2.4×10⁻⁹.

For the upper bound, j is the solenoidal part of aP|∇X|². The projection P contracts L², and coordinate-wise bandlimited Bernstein gives ||∂_i X||_4≤||X||_4. Thus E||j||²≤a² E∫|∇X|⁴≤9a²Q<130.3452. Full physical EPR=D⁻¹E||j||²=Θ(V). Both estimates refer to the total true EPR, not the singular part after background subtraction.

Sources: [R122 finite-box rational certificate](https://github.com/starpacker/TIRG/tree/3af0e0406899800279ef7ca242af53ef4b28012c/final_20261231/ROUND_122_ORIGINAL_FINITE_CURL_EPR), [R132](../ROUND_132_NONCRITICAL_EXPONENTIAL_INVISIBILITY/REPORT_ZH.md), [R141](../ROUND_141_EXTENSIVE_EPR_AND_RETAINED_FRACTION/REPORT_ZH.md). R122 certificate JSON reproduced byte-for-byte.

## S2. True noncritical mass window and limitation of the proof method

Technical input: actual volume-uniform stationary logarithmic Sobolev, not an equilibrium Gibbs assumption. The independent proof sequence gives sufficient upper β values 1/6000, 1/1800, 1/1000, and 1/800. The latest verified explicit estimate for R≥10⁶ and β≤1/800 is C<1000 in Ent(g)≤CD E(|∂g|²/g). Hence Var f≤2CD E||∂f||² and
    d Var(P_t f)/dt=−2D E||∂P_t f||² ≤−Var(P_t f)/C.
The true physical normalized correlation and response are bounded away from critical growth, with the small-wavenumber connected spectrum continuous.

The long proof is constructive. A common field-tangent metric G_s=I−sK retains both nonlinear quartic and joint diffusion/active-gradient costs. Entropy-tilted true paths give the score-velocity budget. Local thermal noise prevents near-optimal entropy directions from living indefinitely at anomalously weak damping positions; marked space-time points and adapted reference feedback control the entropy cost of this selection. Delayed marks spread the four-moment price over a longer future window without treating marks as independent. Continuous weight and joint dissipative cost yield a contradiction to the putative high LS constant: exact rational checks give a retained fraction >.7331289 and overlap upper <.820213 below its required .836. Exact lattice sum and thin-shell bounds are certified at R≥10⁶. Continuity of the best finite-box LS constant extends from β=0 to the stated fixed interval. This large sufficient R threshold is not a trajectory size that was simulated.

Original immutable proof sequence (collaborator branch, not merged):
[uniform](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/UNIFORM_ZH.md),
[continuity](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/CONTINUE_ZH.md),
[explicit](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/EXPLICIT_ZH.md),
[feedback](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/FEEDBACK_ZH.md),
[delayed marks](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_coercivity/DELAY_ZH.md),
[joint dissipation](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/JOINT_WINDOW_ZH.md),
[finite grid](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/VOLUME_ZH.md).
Independent audit and logs: [R139](../ROUND_139_EXPLICIT_NONCRITICAL_WINDOW/REPORT_ZH.md), [R140](../ROUND_140_EXPLICIT_WINDOW_DELAY/REPORT_ZH.md), [R142](../ROUND_142_WINDOW_AND_PROBE_LIMIT/REPORT_ZH.md). Full expert proof review remains necessary despite replaying all arithmetic scripts.

Structure-factor flatness follows from the true Fourier shift and sharp sphere error estimates, not merely an upper susceptibility bound. Its proof shows normalized two-point shapes are flat across any vanishing wavevector band and ξ_R/R→0 for the first-shell ratio length; it does not guarantee the raw second-moment length is absolutely bounded (Hölder regularity alone permits nonanalytic differences). True time correlations and linear response have uniform bounds. See [IR_ZH](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/IR_ZH.md), [R136](../ROUND_136_IR_DYNAMIC_RESPONSE/REPORT_ZH.md).

**Deep-mass methodological obstruction.** The latest independent [PROBE_LIMIT](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/PROBE_LIMIT_ZH.md) shows a necessary limitation of the old separated-cost thermal test: even if the other errors vanish and arbitrary deterministic spatiotemporal probe waveforms are allowed, the final separated-cost estimate would require β<.091511 (or <.152518 under an optimistic reduced diffusion cost). The sphere average of |k|⁻¹→3/2 and Σ |k||F_k(h)|²≤2||Fdot||₂||∇F||₂ make the combined terminal test cost unavoidable. These are **not** proved exclusion windows. Neither reaches .15625 or .234. Real deeper shifted criticality remains undecided; more tuning of this same bound cannot by itself answer it.

## S3. Quantitative Gaussianization and real noisy movie KL

For a linear source F=<φ,X> with bounded norm and m retained Fourier modes, write u=∂P_t F, W=∂²P_t F. Real common-metric tangent comparison gives ||u(X)||≤C exp(βt). The true Hessian equation, with A=G^(1/2) W G^(1/2), has fourth trace energy Z=D E tr A⁴ satisfying
    Z'≤8βZ−4𝔅+4D|E tr A³F₂|,
    𝔅=D² E Σ_i tr A²(∂_i A)².
The diffusion sign follows from |tr AQAQ|≤tr A²Q² for symmetric A,Q; it does not assume their commutation. The second drift derivative is exactly −∫X u h l/3+2a∫u ∇h·∇l. Actual LS, genuine stationary point moments, and bandlimited reproducing-kernel estimates bound the last term by C(Z+𝔅)^(1/2)[Z(m exp(Ct)+Z)]^(1/4). After Young absorption and Gronwall from W₀=0, D E tr W⁴≤C m exp(Ct). The factor m comes from multi-mode source support, not the full UV dimension. This estimate uses the original projection only in L² and explicit bandlimited geometry. Detailed proof source [WHITE_ZH](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/WHITE_ZH.md).

On each finite movie's fixed-dimensional readout, let θ be any unit scalar projection and truncate the true transition martingales to their last L units. Then X_θ=M_θ+E_θ, with ||E_θ||₂≤Ce^(−cL). Uniform Poincaré on the true gradient pairing gives
    Var <u_i,u_j> ≤ C exp(CL)(m/V)^(1/2),
because D E||W||op²≤√(D·D E tr W⁴). Cauchy across the finite set of overlap windows yields E|[M]−v|≤C exp(CL)(m/V)^(1/4), v=E[M]. Constants grow at most exponentially by the explicit trace Gronwall above.

Dambis–Dubins–Schwarz represents the scalar continuous M as B_[M], with [M] a stopping time of the changed Brownian clock. Itô isometry comparing that clock to deterministic v yields E|B_[M]−B_v|²=E|[M]−v|, without assuming independence of bracket and B. The earlier-history remainder and resulting variance difference are exponentially small in L. Choosing L=c'log(V/m) for sufficiently small c'>0 thus bounds the one-dimensional Wasserstein distance of **every unit projection** of the true signal to the Gaussian with the same variance by C(m/V)^α, α>0 (not a uniform multivariate W2 theorem).

The actual spatial translation and inversion symmetries give scalar identity covariance in each real sin/cos Fourier pair at every stationary lag; different wavevectors (except a conjugate pair) are orthogonal. Thus the multivariate Gaussian with the same **actual** movie covariance is already reversible, without a need to assume a Gaussian latent process. For Fourier argument ω, the slice bound gives true characteristic-function difference at most C|ω|(m/V)^α. Gaussian sensor smoothing multiplies by exp(−|ω|²/2), integrable; observed forward and reverse densities differ in sup norm by at most C(m/V)^α.

Actual g=0 reference variance per unit Fourier component is ≥3/(40V) by Gibbs score/Fisher identity; matching passive noise at 0.1 standard deviation therefore bounds D||a||² for each white readout row (see R135). Actual LS Herbst gives common square-exponential signal tails. The normalized full movie densities satisfy p,q≥cφ and |log(p/q)|≤C(1+||y||²), by Jensen and Gaussian square completion, φ the standard Gaussian reference. On ||y||≤√(α log(V/m)), sup-density comparison bounds the log ratio C(m/V)^(α/2); the complementary integral is ≤C(m/V)^(cα) by tails. Therefore
    I_C≤A(m/V)^η, η>0.
This uses correct finite physical frame times even if the original engineering frame interval would stretch with volume. It is an upper, not equivalent power law or a critical exponent. The retained fraction relative to the full physical stationary path over a nondegenerate fixed-duration window is O(V⁻¹(m/V)^η) by S1.

For the limiting statement only, a shorter Gaussian-channel check is available: any coupling U,V of latent forward/reverse movie laws gives output KL≤E||U−V||²/2 by common-coupling conditioning and marginal data processing. Thus I≤W₂²(μ_latent,T_*μ_latent)/2≤2W₂²(μ_latent,ν) for a reversible Gaussian fluctuation limit ν. True weak convergence plus uniformly integrable squared norm suffices for W₂→0. This known channel inequality provides no power rate on its own.

General coexistence of extensive EPR and vanishing marginal KL is not new: N independent driven three-state rings produce entropy N(p−q)log(p/q), while a normalized scalar sum at fixed times converges by a classical CLT to a reversible stationary Gaussian, whose fixed Gaussian-noisy arrow disappears by the same coupling bound. The novelty claim is the genuine fixed-drive **interacting active field**, its explicitly bounded noncritical range, sharp-cutoff and fixed physical sampling, and the quantitative bound.

See [R135](../ROUND_135_FROZEN_PASSIVE_NOISE_GUARD/REPORT_ZH.md), [R137](../ROUND_137_TRUE_IR_MOVIE_REVERSIBILITY/REPORT_ZH.md), [R138](../ROUND_138_QUANTITATIVE_NONCRITICAL_IR/REPORT_ZH.md), [R141](../ROUND_141_EXTENSIVE_EPR_AND_RETAINED_FRACTION/REPORT_ZH.md). Do not claim η is measured, an exact leading exponent, or a universal critical θ.

## S4. Exact short-window camera coefficient and selection

For any finite stationary confining diffusion with constant scalar diffusion D, fixed per-frame Gaussian noise, symmetric time grid ht_l and c_l=t_l−mean(t_l), noisy movie kernel F=∏φΣ(y_l−Cx_l). At h=0, latent x_l=X. The real derivative is
    p'_0=E[Σ_l t_l b·∂_l F+DΣ_{l,k}min(t_l,t_k)∂_l·∂_k F].
Subtract the reversed grid derivative and use common-state integration by parts (Σ_k∂_k=∂_X). The resulting true difference is
    p'_0−q'_0=2m(y)(Σ_l c_l y_l)^T Σ⁻¹ E[Cj | bar y].
At zero duration the mean measurement has noise Σ/n and is independent of the Gaussian temporal contrasts; stationary exponential tail and kernel derivatives give the L² Taylor expansion under a common Gaussian reference with Jensen lower envelope. The exact KL second-order expansion is
    lim I/h²=2Σ c_l² E[v^TΣ⁻¹v], v=E[Cj|bar y].
R3 actual short-window coefficient bounds have separate certified original steady-state covariance/conditional current inputs. The fixed h→0 limit cannot be interchanged with thermodynamic limit.

In original M2 true Gibbs integration by parts yields
    v(Y)=E[C gK_r∂H|Y]=−gT_b C K_r C^T ∂log p_Y.
The observed static Fisher bounds are Cov(Y)⁻¹≼F_C≼nΣ⁻¹, from score integration and conditional Gaussian noise respectively. This yields the exact selection coefficient and positivity iff Ω=CK_rC^T≠0. For reflection-invariant full histories exact zero is separate and stronger than vanishing leading h². At equal SNR ρ, the two-channel guaranteed lower coefficient is maximized by the absolute dominant eigenvector of S⁻¹/² B S⁻¹/², and relative optimality factor is ≥1/(1+nρ²); exact asymptotic optimization as ρ→0 is not a claim about finite-ρ optimum.

Sources: [R127](../ROUND_127_ORIGINAL_NOISY_SHORT_GAP_ORDER/REPORT_ZH.md), [E camera theorem](../E_PREP_M2_CAMERA_FISHER/REPORT_ZH.md), [E optimal sensor](../E_G_OPTIMAL_SENSOR_SELECTION/REPORT_ZH.md), [E static replay](../E_M2_STATIC_FISHER_REPLAY/README.md).

## S5. Finite physical lag, weak sensors, and model-constrained thermodynamic inference

Reflection preserves all even history Y and maps odd latent history V to −V. Conditional odd noisy density relative to Gaussian is r_λ(z|y)=E[exp(λ z·V−λ²||V||²/2)|Y=y]. For fixed y, true quartic moments ensure integrable Taylor expansion and opposite first-order scores ±z·E[V|y]. Gaussian conditional KL convexity gives I_y/λ²≤2E||V||²|y, a common integrable domination. Thus exact weak coefficient lim I/λ²=2E||E[V|Y]||² in whitened noise. No projected Markov approximation.

For a mode w with Bw=κw, the genuine finite-lag witness F(h)=E(U₀V_h−V₀U_h) has F'(0)=2gT_bκ, |F(h)−2gT_bκh|≤Mh², M=(Γ²+g²κ²)T_b E H_UU. This follows by differentiating the actual P_t twice and bounding <L*U,P_t LV> and counterpart by M. Therefore for finite 0<h≤|g|T_b|κ|/M, mean(odd sensor witness)≥|λgT_bκ h|. Cauchy through the true reversal mixture and conditional Gaussian coupling give positive lower/upper proportional to λ²; Pinsker lower necessity and sample-mean sign upper via Chebyshev give Θ(λ⁻²) fixed-error independent sample count. The finite window must be verified; no uniform critical h,λ,R limit is asserted.

Constrained hidden EPR:
    C_f''(0+)=<L*f,Lf>=||S_df||²−||𝒜 f||²
for real even f=w·φ1. The actual Gibbs M=E∇₁H∇₁Hᵀ=E∇₂H∇₂Hᵀ≻0 and true symmetric rotation A=gB imply
    d(w)=Γ² wᵀMw−C_f''=wᵀ A M A w,
    σ=2 tr(AMA)/(ΓT_b).
If frozen B known and Bw≠0 the single even mode fixes g². If A unknown symmetric and all even modes measured, sum d(w) over an orthonormal basis to recover σ exactly. Since actual model compatible, the whole even-law compatible inf=sup. Partial orthonormal rows C, curvature H_c=CAMA Cᵀ gives trace lower; in the summary-only unrestricted symmetric-class take A=Cᵀ A_s C, A_s=M_c^−1/2(M_c^1/2 H_c M_c^1/2)^1/2 M_c^−1/2, M_c=CMCᵀ, reaching equality. This is not a full partial-path matching proof. Finite-lag estimator has error ≤M₃h/3+2(ε₀+ε_h)/h² by the exact bound |C'''|≤||L*f||₂||L² f||₂. Subtract calibrated sensor variance at zero lag. All-history observation KL remains exactly zero, which does not prohibit this time-even model-based inference. Prior work already includes time-symmetric entropy bounds and curvature identities; the specific model-class compatibility optimum is the retained claim.

Sources: [E weak sensor](../E_PREP_M2_FINITE_LAG_WEAK_SENSOR/REPORT_ZH.md), [E lag matrix check](../E_M2_FINITE_LAG_GALERKIN/README.md), [F constrained optimum](../F_M2_CONSTRAINED_HIDDEN_DISSIPATION/REPORT_ZH.md), [F checks](../F_ANALYTIC_CHECKS/README.md), [Dechant et al. (2023)](https://arxiv.org/abs/2303.13038), [Di Terlizzi et al. (2024)](https://arxiv.org/abs/2403.10442).

## S6. Correct reversed scan in adaptive M3

Original [vision-cone v2](https://arxiv.org/html/2606.06981v2) uses current spin to choose pre-update enhanced couplings. The full stationary sweep forward/reversed-order protocol KL telescopes into nonnegative phase step divergences. At λ=.1, the actual local four-state affinity is F(4(K+λ/2),2λ)−F(4(K+λ/2),−2λ)<−.0396, K=βJ,F(x,y)=log(1+e^(−x+y))−log(1+e^(x+y)). Flip/stay≥q=(1+e^(8K+4λ))⁻¹. All local patterns of ≤8 spins have stationary phase probability ≥q⁸ because each site was updated once in the preceding sweep. Self-loop and link-TV comparison gives local two-step KL≥A²q²⁰/64 by cycle log telescoping. The pair and immediate-neighbor initial/final states determine intermediate state; this same bound holds for their two endpoints. Disjoint row pairs give full sweep lower L floor(L/2) A² q²⁰/64. λ=0 has common Gibbs detailed balance per site; correctly reversed scan exact zero. Do not interpret scan artifacts as heat, and do not equate this sub-sweep sensor protocol to the original critical five-frame M1. Source [F M3 proof](../F_M3_ADAPTIVE_SCAN_POSITIVE_KL/REPORT_ZH.md).

## S7. Reproducibility and release boundaries

[G clean replay](../G_CLEAN_REPLAY/README.md): exact 119-file source manifest, 20 upstream receipt hashes and 80 deterministic checks in a fresh directory; R127 and R122 actual source replays, and E/F key example JSON reproduced byte-identically. Later explicit-window checks are in R139/R140/R142. The R3 actual KL and finite optimal error comparisons remain conditional on original steady-state density, moment, endpoint and old confidence certificates; the historical thousands of raw blocks and all earlier risks were not regenerated. The E/F numerical calculations are deterministic Gibbs quadrature or generator matrix algebra on a stated illustrative interacting model. Historical Phase01 package was not reacquired; its 16 successful calibration tests are the original page's report, not a re-run today. Original formal Phase04/05 confirmation not started. Original F=0 and independent conjugate-field/mass calibration stay separate. Quantum extension deferred.

The original Gate D headline has **not passed**: true common critical family, independent z, ≥5 ξ and 3 L/ξ, two distinct nonzero information exponents and singular EPR are unresolved. Deep shifted criticality is not proven or ruled out. Complete technical claims are subject to expert proof review and detailed priority/novelty comparison [G_NOVELTY_AUDIT_ZH](../G_NOVELTY_AUDIT_ZH.md). Do not claim Nature or Nature Physics acceptance.

## S8. Volume-uniform interacting M2 specialization

See [R144 full proof](../ROUND_144_M2_VOLUME_UNIFORM_SELECTION/REPORT.md). On a fixed-spacing periodic lattice with extensive H, B=I and r>0, the Gibbs Hessian ≥rI gives uniformly sub-Gaussian normalized Fourier coordinates. Gibbs IBP yields T/K_*≤Var(U)≤T/r and full rate Sdot=(g²/Γ)E tr Hess H=Θ(N). The true cross-time antisymmetric witness has F'(0)=2gT and |F''|≤2M_* via the stationary L² norms of L and L*. Thus a common fixed h≤|g|T/M_* works at every volume, and Hellinger Cauchy converts the noisy antisymmetric witness into the stated uniform KL lower. Conditional Gaussian convexity applied to exact reflection gives the matching λ² upper. The even-history covariance curvature inversion is uniformly conditioned by T E H_UU≥Tr. This is an interacting noncritical M2 subclass, not a common M1 critical family or a uniform critical h result. No extra physical acquisitions.


## S9. Genuine rotational Gaussian approximation

[R145 full proof](../ROUND_145_ROTATIONAL_IR_GAUSSIAN_ARROW/REPORT.md) treats the R144 lattice subclass with 0<|g|≤Γ. Pathwise common-noise contraction in global extensive norm follows from on-site quartic Hessian u(|z|²I+2zzᵀ), |2(v·Jz)(v·z)|≤|z|²|v|² and skew cancellation of the spatial Laplacian. Restart at zero at −A log N to approximate stationary normalized rows with O(N^−3) L² error. A local auxiliary ball radius B log N uses only its Brownian drivers; comparison of differences gives a path sum C√N Σ_{q≥ℓ}(2dκ√(Γ²+g²)(A log N+T_w))^q/q!, arbitrarily polynomially small for large fixed B. These auxiliaries are mathematical couplings, not new physical integrations. Interior cubes with side b=N^(1/(4d)) separated by driver corridors are independent. The deleted fraction's variance is O((log N)^(d+1) N^−1/(4d)) by the finite-dependence graph. ∑ block fourth moments ≤C b^(3d)/N≤C N^−1/4; total variance is bounded by actual Gibbs convexity. Taylor comparison of independent block characteristic functions, plus the L² deletion error, gives a true-covariance Gaussian characteristic-function error C(|ω|+|ω|²+|ω|³)N^−δ. Gaussian sensor smoothing and common sub-Gaussian tails/Jensen density lower upgrade this to a positive-power difference of true and Gaussian reversal KL. Unlike scalar M1, the rotational actual covariance is not reversible for the selected odd sensor: λF_w(h)≠0 uniformly. Thus the same Gaussianization mechanism can retain arrow information; the criterion is covariance symmetry. No thermodynamic critical extrapolation.


## S10. Uniform finite-record estimation from a reversible M2 camera

[R146](../ROUND_146_REVERSIBLE_CAMERA_DENSITY_COST/REPORT.md) establishes all fixed-order covariance derivative constants in the fixed-spacing positive-mass model with known H,T,Γ and bounded unknown g. L^a φ_{i,1} has degree ≤2a+1 and radius ≤a; same for adjoint g→−g. Single-site Gibbs sub-Gaussian moments bound every fixed polynomial-gradient moment. At each spatial gradient entry only q_a≤(2a+1)^d inputs can contribute, hence unit spatial w gives E||∇ L^a f||²≤q_a C_a, then actual Gibbs Poincaré gives ||L^a f||₂²≤(T/r)q_a C_a, uniformly in N. Splitting k derivatives across adjoint and forward generators bounds |C^(k)| uniformly via L² contraction. For p+2 one-sided nodes j, cardinal polynomial weights a_j have Σ a_j j^k=2δ_{k2} for k=0,...,p+1 (33 exact rational moment checks for p=1,...,6). The finite-difference bias is B_p h^p and per-movie variance of h^-2[Σ a_j Y0Y_j−a0σ²] ≤16(T/r+σ²)^2(Σ|a_j|)^2 h^-4. Rescale by k_N/(T E H_UU) bounded uniformly and use h∝ε^(1/p), Chebyshev to obtain n=O(ε^−(2+4/p)/γ) for entropy-density error ε and failure probability γ. The camera's KL is identically zero at all budgets. Known model/static calibration and independent movies are essential; runtime of obtaining them, a fixed minimum frame spacing, and derivative-order constants are not controlled. No original critical inference is claimed.


## S11. Original M1 growing-dimension spatial camera guard

[R147](../ROUND_147_GROWING_IR_CAMERA_BUDGET/REPORT.md) extends R138 on the exact noncritical M1 window to total scalar movie dimension d_R≤c0 log(V/m_R) for fixed frame count and bounded whitened normalized spatial row operator norm. Group θ-weighted rows at each time into one spatial source: true Hessian trace/source norms and number of transition windows unchanged with d_R. Unit slice W2≤Cδ^α, δ=m_R/V. After noise, sup|p−q|≤2C√d δ^α(2π)^−d/2. Actual centered Jensen envelope ≥(2π)^−d/2 exp(−(|y|²+C_U d)/2). On ball |y|²≤α log(1/δ) log-ratio bound ≤2C√d δ^(α/2) exp(C_U d/2). A 1/2-net cardinal 5^d and true directional sub-Gaussian proxy S² give tail ≤2·5^d exp(−x²/(8S²)); integrated tail yields KL power if c0≤min(α/(2C_U), α/(16 S² log5)). A positive η=min(α/8,α/(32S²)) suffices after logarithmic factors; constants not numerically calibrated. No higher-dimensional or critical claim.


## S12. Polynomially growing camera dimension via true multivariate martingale smoothing

[R148 full proof](../ROUND_148_POLYNOMIAL_IR_CAMERA_BUDGET/REPORT.md) replaces R147's logarithmic cap by a polynomial cap. From R138 form the d-vector of true transition martingales M and remote E, E||E||²≤Cd exp(−2cL). Matrix bracket density dot Q_ij has Var≤C exp(CL)δ^(1/2), δ=m/V; summing the d² entries gives integrated E||dot Q−A||_F≤Cd exp(CL)δ^(1/4), A=E dot Q. For bounded test f use F(t,x)=E f(x+B_t^(1/2)Z), B_t=I+∫_t^T A_s ds≥I. Gaussian quadratic variance gives ||Hess F||_F≤√2 dimension-free and ∂_t F=−tr(A_t Hess F)/2. Itô yields true smoothed TV to N(0,I+E Q_T)≤C integrated bracket Frobenius deviation. True remote-history correction after sensor noise is ≤C√d exp(−cL) and true covariance correction ≤Cd exp(−cL) by the same Gaussian heat pairing; choose L∝log(1/δ) to get TV(P,G_true-cov)≤Cd δ^a. Original scalar translation/inversion makes G reversible. True KL=½∫|p−q||log(p/q)|≤C τ(d+1+log(1/τ)) for τ=TV(P,P_rev) by R147 dimension-aware Jensen/noise envelope and sphere-net tails (split at radius²=8S²[d log5+log(1/τ)]). Thus if d≤δ^(−a/4) then I≤Aδ^(a/2). No high-dimensional joint W2 from slices, no Gaussian latent substitution, no deep mass or critical claim.


## S13. True spatial averaging-scale bound and explicit trace time growth

[R149](../ROUND_149_LOCALIZED_MESOSCOPIC_CAMERA/REPORT.md) keeps original M1 true dynamics and replaces m by per-row b=max(1,(Σ|c_k|)^2), using linearity and translation covariance of single-mode gradient to get sup_y E|u|²≤Cb exp(2βt), integrated E|u|²≤C exp(2βt). Then E∫|u|⁴≤C[b exp(Ct)+Z]. Original true source contribution C√(Z+B)[Z(b exp(Ct)+Z)]^(1/4) absorbs into εB+C(Z+b exp(Ct)) by Young/AM-GM; coefficient of Z fixed, so Z≤C b exp(Ct) (not double exponential). Pair bracket variance and R148 depend on δ_eff=max_i b_i/V. For smooth compact window radius ℓ whose Haar norm is 1, Fourier coefficient magnitude (ℓ/(2πR))^(3/2)|ψhat(ℓ k)|/||ψ||₂. Summing decaying coefficients gives l1≤C(R/ℓ)^(3/2), discarded above original cutoff norm²≤C_M ℓ^(3−2M), original sharp P_R and passive noise whitening bounded gains. Disjoint preprojection windows have orthonormal rows, retained projected row operator norm controlled. Thus δ_eff≤Cℓ^−3 and R148 true noisy KL≤Cℓ^−(3a/2) for d≤cℓ^(3a/4), correct physical clock, enough disjoint centers in R. No independent-window assumption, no fixed microscopic resolution or critical claim.


## S14. Deep-mass actual UV causal forgetting (not a full gap)

[R150](../ROUND_150_DEEP_MASS_UV_MEMORY_TRUNCATION/REPORT.md) uses R106 exact adjoint G=.15 metric inequality and H=|k|≥1/4, L=|k|<1/4. Two high trajectories driven by identical prescribed low path and high noise, difference Δ=Gu (u=G^-1Δ), obey half energy derivative ≤−(.0855)||Δ||_(G^-1)^2−integrated weighted signed squares, since 5.112/16−.234=.0855. Hence pathwise physical high contraction e^(-.0855 t) on full deep mass interval. The integrated weighted norms ||X_r u||², ||u∇X_r||² and ||Δ||² after L time are ≤C E_initial e^(-2λL) along the connecting segment. For a uniformly smooth bounded low test f, write cubic difference pairing <f X_r²,Δ>=<G(f X_r²),u>, expand spatial Laplacian; all terms bounded by C||X_r||(||X_r u||+||u∇X_r||), no L∞ or quartic spike debt. True stationary Haar second moments and high contraction yield actual integrated low drift difference O(e^(-λL)) after resetting the auxiliary high state at 0 L in the past and keeping the true low path/high driver. This is a pathwise mathematical comparison, not independent conditional sampling. It excludes autonomous slow high memory at the same low history, not cross-history feedback or positive-center criticality. It applies even to the two deep candidates but the original critical gate is still unclosed.


## S15. Actual deep-mass tangent memory and no autonomous UV critical clock

[R151](../ROUND_151_DEEP_MASS_UV_TANGENT_MEMORY/REPORT.md) splits the exact J_t=Db(X_t) tangent, eliminates the high block by its actual U_H(t,s) with ||U_H||_(M→M)≤e^(-.0855(t−s)), and obtains the genuine random Volterra kernel P_L J_t P_H U_H P_H J_s P_L. For fixed bounded deterministic low profiles f,v the bare linear cross-block cancels; stationary actual E||X||²≤13 and E∫X⁴≤149 bound the forcing/output L² moments, giving E|<f,K(t,s)v>|≤C_out(f)C_in(v)e^(-.0855(t−s)) across the full deep interval. Its mean fixed-profile transform is analytic Im ω>−.0855 with factorial derivative bounds. Actual low v_s remains correlated with K(t,s), so this is not a full self-energy/clock theorem. The nonlinear differing-low-path gain also follows from the R106 signed square: −||Xu||²/15−<Xu,Xv>/6≤5||Xv||²/48 and active cross cost ≤3.888||∇v||² because ∇G u is high and ∇v low, hence their dot product identically zero. No full low susceptibility, Jp, or D PASS.


## S16. State-dependent deep-mass lifted high-block resolvent

[R152](../ROUND_152_ADAPTIVE_TANGENT_HIGH_RESOLVENT/REPORT.md) lifts to the actual field-dependent vector generator A=𝓛+Db(X)^T in true stationary L²(μ;G). P_H commutes with state generator, and its invariant diffusion contribution is −D E||∂_X h||_G² without any stationary LS assumption. Full R106 signed inequality gives A_H=P_H A P_H high coercivity λ*=.0855 and weighted squares for arbitrary state-adaptive h(X). Matrix Feynman–Kac along full true process gives ||T_H(t)||_G≤e^(−λ*t), resolvent analytic Re z>−λ* and norm≤1/(Re z+λ*). Crucially actual Schur form <f,A_LH R_H(z)A_HL l>_G has uniform bound C B_out(f) B_in(l) for Re z≥−λ*/2, with quadratic low weights B_in including ||Xl||, ||XΔ_sp l||, ||∇X·∇l||, ||l∇X||, ||lΔ_sp X|| in stationary L² and B_out including ||XGf||,||∇Gf||. Expand <lX²,Gh>=<G(lX²),h> and pay actual high ||Xh||,||h∇X|| and gradient energy, avoiding X²l quartic debt. Truncate high multiplication potential with χ_n B−(1−χ_n)λ I, test bounded-perturbation resolvent energy, dominated true-path Feynman–Kac and weak lower semicontinuity extend estimate without assuming a deep LS or unproved unbounded-potential core. Exact projected gradient Duhamel/Laplace retains full state in both low and high. High block uniformly nonsingular even for state-dependent tangents, but low weighted norms/sign not controlled and no full gap/criticality result.


## S17. Sign-controlled low Schur lower guard at deep mass

[R153](../ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) general G_s=I−sK, d_s=9−6a²/s, α=(1−4s)/6, ζ=s/6, c_s=6a/s. True pointwise quadratic from R106. Split high cutoff k_c, reserve ρ and b∈(0,d_s), λ_H=(d_s−b)k_c²−β, A_0=(1−s)(λ_H−ρ), γ=bζ/(b+ζ c_s²). Minimize b||∇G h||²+ζ||(l+h)∇X−c_s∇G l−c_s∇G h||² first in the high gradient, then A_0|h|²+W|l+h|² pointwise with W=αX²+γ(1−ε_0)|∇X|². This yields actual full form bound by retained high reserve/state derivative and low state derivative, d_L E<G l,K l> (d_L=d_s−γ(ε_0^−1−1)c_s²), positive bounded W_eff=A_0 W/(A_0+W), minus β||l||_G². Exact Schur high solution annihilates high component, so the real low Schur form satisfies the same low guard. Uniform low-only weighted inequality D E||∂_X l||_G²+d_L E<G l,K l>+E∫W_eff|l|²≥(β+margin)||l||_G² would imply full volume-uniform gradient gap; it is not proven at deep mass. Example s=.1,b=.5,k_c=.75,ρ=.1,ε_0=.5 gives safe full window β≤.234, A_0=1.050075>β, d_L>2.707. The real state-adaptive low concentration remains the explicit obstruction rather than unknown separate high feedback sign.


## S18. Deep-mass true high thermal innovation after full low history

[R154](../ROUND_154_DEEP_HIGH_INNOVATION_GIVEN_LOW_HISTORY/REPORT.md) applies actual R118 terminal-shift adapted score to a test also containing exact continuous low history and full initial past. h_u=θ(u)e_i in the high band leaves the low path variation exactly zero at every time, control (θ'e_i−θ Db e_i)/√(2D) explicitly includes low noise compensation; therefore E[Z_i F|Y]=E[∂_i F|Y] even for the low-history sigma-field. On .1 physical interval θ linear, true moments z≤13,Q≤149,G≤13 and complete Fourier shells give −mean<e_i,Db e_i>≤67/6, mean sum||Db e_i||²/N_H<126, Ito total score ∑ E Z_i²<12.7 V N_H. With n_H=N_H/V>4.1, actual conditional hidden high residual E||z−E[z|Y]||²> .322. Local random score U=DΣ Z_i e_i yields E[U(X−E[X|Y])|Y]=n_H, E∫E[U²|Y]≤12.7 n_H, hence E∫1/Var(X(y)|Y)<3.1 and weak conditional variance b fraction ≤3.1 b. Bounded test F=x/√(r+x²), q=E F²|Y implies (n_H²/r)(1−q)^3≤B(y) q, B=E U²|Y; true conditional saturated potential lower on moderate-B pairs. This is no conditional independence claim, and no uniform adaptive low ground-form cost: real low tangent may not be Y-measurable and can concentrate on large-B histories. Original deep candidates still open.
