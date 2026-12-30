# Gate D detection-cost theorem: actual Gaussian camera likelihood tails, Chernoff achievability, and the verified finite-box A lower cost

2026-12-30. Pure analysis; no new physical integration or confirmation access. This is a genuine second Gate-D subcriterion and DOES NOT stand in for original fixed-drive criticality, independent theta/z or Jp dominance. Original five-frame A/B detector law remains unchanged. The prior 94ecc4c3 fixed-box conditional IA<IB is used only where explicitly stated.

## 1. Exact detection cost for reversal observations

Let P_R be the actual stationary five-frame observation law of one camera, Q_R=R_*P_R for its frame reversal involution. This can be the full continuous noisy readout; finite quantization is separately distinguished. Write I=D(P||Q)=D(Q||P), affinity A=integral sqrt(pq), h²=1-A, and equal-prior optimal independent-N-movie error e_N=(1-TV(P^N,Q^N))/2. For a reversal involution, the Chernoff integrand Z(s)=int p^s q^(1-s) is log-convex and Z(s)=Z(1-s), so its minimum is EXACTLY A. Thus Chernoff information is -log A, without an approximation or asymptotic sample estimator.

Elementary finite-N bounds are
    1/2(1-sqrt(1-A^(2N))) <= e_N <= A^N/2 <= exp(-N h²)/2.
The upper uses likelihood-ratio optimal test and integral min <= affinity; the lower is Cauchy giving TV<=sqrt(1-affinity²). For target fixed 0<delta<1/2, independent movie cost is therefore Theta(1/h²) as h²->0, with explicit integer endpoints from
    N >= log[1/(4 delta(1-delta))]/[-2 log A],
    N sufficient >= log[1/(2 delta)]/[-log A].
A second lower bound uses binary data processing: symmetrize any successful test by reversal so its two type errors are both at most delta; then
    N I >= (1-2 delta) log((1-delta)/delta).
Equivalently apply convexity to type errors. These are necessary/sufficient independent **movie** counts, not independent individual frames in a movie. Multiple time lags in one movie are not independent. A continuous-duration claim requires dependence/rate control separately.

## 2. Actual KL vs Hellinger, with an explicit scale-aware tail

At every pair p,q let ell=log(p/q), h=(p-q)/(p+q), midpoint m=(p+q)/2. Reversal equivariance gives
    I = E_m[h ell].
The exact quotient
    (p-q) ell / (sqrt p-sqrt q)^2 = |ell| coth(|ell|/4)
lies between 4 and 4+|ell| (continuous at zero). Therefore
    4 h²_affinity <= I,
    I <= (4+L) h²_affinity + E_m[|ell| 1_{|ell|>L}]
where h²_affinity=1-A (distinct from pointwise h). This is a sharp-enough central/tail bridge. A pure KL ordering does not imply a detection-cost ordering.

### Continuous original Gaussian readout: new proof of likelihood-tail price from ACTUAL latent displacement

The original camera uses independent circular Gaussian detector noise on the retained Fourier coordinates, unchanged at each reversal-permuted frame (e.g. fixed original comparison nu_b=.00043839161449976796, nu_c=.0002236587457687685, archived tirg_reference_optimal_movie_witness/REPORT_ZH.md; real circular variance is nu/2). This section uses only the fixed positive detector covariance Sigma in its specified camera units, not Gaussian latent dynamics. Let X be an arbitrary ACTUAL latent selected movie, Y=R X its reversed latent movie on the same probability space, Z independent N(0,Sigma). The two actual readout laws are X+Z and Y+Z. Time reversal commutes with Sigma.

Couple as above, introduce joint laws Pstar,Qstar on (X,Y,O) with identical latent pair law and O|X,Y Gaussian means X and Y respectively. Define noise-normalized displacement d=Sigma^-1/2(X-Y). The joint log-likelihood under Pstar is
    L_joint= (1/2)||d||²+d dot N, N~N(0,I) independent of latent pair.
For any fixed p>=1 the function F(t)=t (log t)_+^p is convex on [0,infinity) (its positive-branch second derivative is nonnegative, one-sided derivatives at 1 agree or increase). Data processing/Jensen for this f-divergence prove
    E_P (ell_+)^p <= E_Pstar (L_joint)_+^p
                   <= C_p E[||d||^(2p)+||d||^p].
Interchange P,Q for the other sign; since q<=p on ell>=0 and vice versa, the real midpoint moments satisfy
    E_m |ell|^p <= C_p E[||d||^(2p)+||d||^p].
This proves the previously unpaid likelihood-tail moment input in terms of the ACTUAL reversal displacement in detector units, not full microscopic path Fisher, not a fitted Gaussian latent law. In particular large common static offsets cancel in d. The argument works for continuous readout and any deterministic binning (data processing for F).

### What uniform control is actually available in the original M1?

In physical variables psi=X_field/sqrt(R), with normalized spatial Haar and original retained real Fourier ball, the actual all-order spatial quartic norm moments are uniform in the original mass window. A fixed finite camera retains fixed real Fourier dimension, and each selected raw engineering field coordinate obeys |X_k|<=sqrt(R)||psi||. With a fixed positive detector covariance in these raw engineering units, E||d||^(2p)<=C_p R^p for the actual five-frame movie, by stationarity and frame count. Thus
    E_m |ell|^p <= C_p R^p
for all fixed p. This is an actual uniform polynomial bound even without any claimed critical moment scaling. If the physical detector standardization changes with R, explicitly replace R by the corresponding noise-normalized amplitude scale; do not silently transfer a frozen finite-box noise number to a new normalization.

Suppose an eventual actual critical family has a finite polynomial KL exponent, I_R>=c R^-C for some finite C (still unproved in original M1). Choosing L=R^(1+epsilon) and fixed p sufficiently large so 1-epsilon(p-1)<-C gives tail=o(I_R). Therefore
    I_R R^(-1-o(1)) <= h²_R <= I_R/4,
    c/I_R <= N_delta <= I_R^(-1) R^(1+o(1)).
Constants or small exponent losses understood asymptotically; this is an ACTUAL polynomial cost bracket conditional only on the stated KL power and retained detector units, not a declaration of exact exponent equivalence.

Stronger and useful exact transfer: if the actual noise-normalized reversal displacement has every fixed moment subpower in R, then the above moment proof gives tail price with L=R^epsilon and any fixed p large enough; hence 
    h²_R = I_R R^o(1),  N_delta = I_R^(-1) R^o(1).
Sufficient independent inputs include bounded/subpower all fixed moments of actual readout latent coordinates in the frozen detector units, or directly their time-reversal increments in those units (weaker, because common offsets cancel). For conventional independently verified finite-size static amplitude scaling, raw engineering fixed-mode X moments ~R^(-eta p/2) with nonnegative eta and regular moment scaling would suffice; do not infer this from a single R or mere normalized TV convergence. The user still needs true same-family critical scaling and actual θ; no new acceptance condition or changed normalization.

### Finite detector quantization: second moment is enough, but do not silently quantize the target

If the observation law really retains only a fixed FINITE partition of noisy readouts, with each nonempty cell containing a fixed compact positive-volume set and fixed positive detector covariance, then for each cell B
    P(B) >= c_B E exp(-C_B||Sigma^-1/2 X||²)
         >= c_B exp(-C_B E||Sigma^-1/2 X||²)
by integrating the Gaussian kernel over its compact subset and Jensen. Q has the same bound with reversed movie. Thus max |ell_cell| <= C(1+ E||Sigma^-1/2 X||²). In the actual finite-bin setting, subpower second moment alone implies exact independent detection exponent transfer as above. If bins were only an estimator/inequality used to certify the CONTINUOUS original camera, this conclusion is valid for that binned observation, not an automatic upper bound on unbinned KL or its sample count. The continuous argument above remains the appropriate one for full original noisy readout.

## 3. Exact actual finite-box independent A lower bound (conditionally certified)

At fixed original 123-mode continuous active stationary five-frame protocol, the accepted conditional result 94ecc4c3 (goal03_dynamic/steady_order_20261227/tirg-direct-rank-20261227/TERMINAL_REPORT_ZH.md) gives I_A<=.000050166841455940633973 nat, I_B>=.000050730700341198786 nat, under its full mathematical/sampling conditions. Do not transfer this to startup or critical family.

Applying the binary data-processing lower for equal-prior error delta=.2:
    kl(Bern(.8)||Bern(.2))=.6 log 4 = .83177661667...,
    N_A >= ceil(.8317766.../.000050166841455940633973)
         >= 16581 INDEPENDENT stationary five-frame movies.
This follows strictly from the certified I_A upper and the original reversal symmetry. It is a conditional independent-restart **lower bound**; no new records are collected, no assertion of independent sliding windows. A simple exact interval check of the decimal is included. The earlier weaker Pinsker bound would give 14353. B's lower KL alone does NOT upper bound its detection cost or show B is easier to detect: Hellinger or a paid likelihood-tail upper is needed. For example on a finite reversal pair A with midpoint mass 1 and asymmetry epsilon, I_A~2epsilon² and h_A²~epsilon²/2. B with a rare reversal pair of total midpoint mass epsilon^4, log ratio epsilon^-3 there and symmetric outside has I_B~epsilon>I_A but h_B²~epsilon^4<h_A². Same reversal involution, opposite detectability ordering. This abstract example is not an actual M1 counterexample.

## 4. Dependent continuous observation and physical clock

For a stationary movie sequence, under an INDEPENDENTLY proved absolute-regularity bound beta_R(g)<= C exp(-g/tau_mix,R), sample disjoint movies with gaps g. By successive maximal coupling (or conditional TV chain), joint law of N spaced movies is within (N-1) beta_R(g) of the independent product in each direction. Choose N from Sec.1 with target delta/2, and gap g>=tau_mix,R log(2 C N/delta). Then the product likelihood test is an achievable continuous-observation test with total duration at most
    O(N [movie_duration + tau_mix,R log N]).
If actual physical movie duration and mixing/relaxation time are <=tau_R R^o(1), tau_R~xi^z independently established, and exact detection exponent transfer above holds, this is an achievable upper O(xi^(z+theta+o(1))) for the spaced protocol. The actual mixing rate or z is NOT established here. A continuous **lower** bound at this same power would require a true upper on long-path observed KL per physical duration, e.g. I_observed(T)<=C (T/tau_R) I_movie up to controlled terms. Neither short-window KL nor ordinary beta-mixing by itself supplies this; additional long-history irreversible channels may enter. Do not claim these continuous lower/upper exponents without their independent physical inputs. Equal resources and physical clock still unchanged.

## 5. Scope

This provides the missing rigorous conversion of Gaussian-camera KL tails to Hellinger/Chernoff cost, explicit actual polynomial tail price and conditional sharp detection exponent transfer, plus a strict existing-data finite-box A detection lower. Not a proof of actual critical θ, z, two distinct nonzero exponents, actual C1 direction or global Gate D. Original criticality and low-history feedback remain the first obstruction. No new integration or confirmation, no collaborators, no altered detector/criterion.
