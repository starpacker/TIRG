# R165 — One bit of handedness calibration controls the observable arrow of a genuine interacting field

31 December 2026. Actual rotational quartic M2 of R144, strictly positive mass, fixed physical parameters and fixed Gaussian measurement budget. This is a new exact observation-design result for the standalone alternative article and scoped E/F theory. It does not change M1, add new physical trajectories, open confirmation data, or repair the original critical Gate D.

## 1. Exact stronger matched observation control

Use the two-component O(2)-symmetric Gibbs stationary lattice field and skew rotational drive of R144. For any normalized real spatial row w, let U=w·φ1,V=w·φ2. The calibrated noisy movie C+ has frames (U+Z1,λ V+Z2) at a symmetric finite physical-time grid; Z1,Z2 independent centered Gaussians at each frame, 0<λ≤1. Let P be its forward movie law, P^r its exact time-reversed law. Internal reflection φ2→−φ2 maps the true stationary forward dynamics to the physical reversed one (both variables even, drive fixed). Symmetric noise therefore gives

    P^r = R_sensor* P,

where R_sensor flips the second recorded channel simultaneously at all times.

Now consider the identical two physical channels, but orient the second sensor by an independent unknown sign S∈{±1} *once per movie*, held fixed within the movie. The recorded frame is (U+Z1,S λ V+Z2); the sign is not supplied to the observer. This is equivalent in law to multiplying the entire noisy second channel by S because its independent Gaussian noise is symmetric. Let Pr(S=+1)=(1+η)/2, 0≤η≤1, and define P_η and Q_η for forward/reversed movies:

    P_η=(1+η)P/2+(1−η)P^r/2,
    Q_η=(1−η)P/2+(1+η)P^r/2.                                 (1)

This can also be implemented with a uniformly random physical orientation S and a one-bit orientation label L whose independent error probability is (1−η)/2; condition on L, multiply the second channel by L, and (1) is the resulting calibrated movie law. The label itself is identically distributed for forward/reverse. No trajectory data are used to choose the orientation.

**Every P_η has exactly the same full joint one-frame observed law as P**, not merely equal-time covariance or separate SNR. Indeed the stationary Gibbs density is reflection invariant, including at nonzero quartic interaction. The entire single-channel history laws are also exactly the same as for P: the first channel is unchanged, and a full sign flip of the second channel preserves its marginal *path* law by the internal π rotation (both latent components flip, original dynamics at the same g is equivariant). Thus all individual-channel finite-dimensional statistics and both autocovariance sequences agree. This is stronger in these respects than duplicate-row/noise controls; unlike the previous cosine/sine control it matches the full nonlinear one-frame law. The two-channel joint multitime correlations need not agree, and it is exactly the relative orientation information that differs.

At η=0 the sensor is entirely reversal blind, P_0=Q_0, for every movie duration and N, despite original true EPR Θ(N) and nonzero skew current. At η=1 it is the known orientation C+. Hardware, signal amplitude, spatial row, number and times of frames, and Gaussian readout noise are identical; calibration metadata differ by at most one classical bit per movie. Do not describe these as identical observation kernels or claim the missing sign is free physical information.

## 2. Exact finite-movie calibration law and detection threshold

Let M=(P+P^r)/2, v=(dP−dP^r)/(dP+dP^r) on the common support (|v|≤1). Reversal preserves M and sends v to −v. The exact noisy reversal KL and TV are

    I_η = D_KL(P_η||Q_η)
        = 2η E_M[v artanh(η v)],
    TV(P_η,Q_η)=η TV(P,P^r),                                  (2)

for 0≤η<1 (the endpoint η=1 by its ordinary KL/monotone limit). These follow from the likelihood ratio (1+ηv)/(1−ηv); the odd term in its logarithm integrates to zero under M. In particular

    2η² E_M v² ≤ I_η ≤ η² I_1,
    I_η ≤ η log[(1+η)/(1−η)].                                (3)

The upper η² I_1 uses convexity of artanh on [0,1), atanh(ηx)≤η atanh(x). The final upper is the KL of two Bernoulli orientation priors or directly |v|≤1 in (2). For |η| bounded strictly below one, Taylor expansion gives I_η=2η² E_M v²+O(η⁴ E_M v⁴) uniformly over all hidden system sizes and movie laws. This leading coefficient is the triangular discrimination functional of P versus its actual reverse, not a newly named universality exponent.

For equal priors, the exact optimal Bayes error is

    e_η = (1−η TV(P,P^r))/2 ≥ (1−η)/2.                         (4)

So an arbitrarily long movie with one unrecorded orientation whose prior is not certain has a *strict direction-error floor*. For η<.6 it cannot reach error .2 even with infinitely many frames of that same orientation. If orientation is resampled independently per short movie, this ceiling no longer applies to the entire collection; independent repeat records do carry increasing direction information. If orientation is shared once across all records and remains unrecorded, the correct joint law is the mixture of the two joint path laws, not a product of the separate mixed marginals, and the same error floor holds.

## 3. Volume-uniform nonzero coefficient and optimum independent-record cost

Choose the R144 positive fixed physical delay 0<h≤|g|T/M_*, M_*=(Γ²+g²)T K_*, K_*=r+4dκ+4uT/r. For the true two-frame cross witness W=Y1(0)Y2(h)−Y2(0)Y1(h),

    E_P W=λ F_w(h), E_{P^r}W=−λ F_w(h),
    |F_w(h)|≥|g|Th,
    E_M W²≤64 s1² s2²,
    s1²=T/r+σ1², s2²=λ² T/r+σ2².

Thus E_M[v W]=λ F_w(h), and Cauchy gives E_M v²≥λ²g²T²h²/(64 s1²s2²). Combining with (3) and R144's exact upper I_1≤4λ² T/(rσ2²),

    η² λ² g² T² h²/(32 s1² s2²) ≤ I_η ≤ 4η² λ² T/(rσ2²).      (5)

All constants independent of N; this is actual finite-delay noisy relative entropy in a coupled non-Gaussian physical field. The lower is uniform for positive η,λ, and fixed h as above. Independent short movies with independent orientation sign and target equal-prior error .2 require at least .72/(4η²λ² T/(rσ2²)) copies by Pinsker and additivity. The witness sign test attains O((ηλ)^−2) copies by Chebyshev since E_{P_η}W=ηλF_w(h), E_{Q_η}W=−ηλF_w(h), E W²≤64s1²s2². Hence true optimal independent-movie detection cost Θ((ηλ)^−2) uniformly in system volume (for fixed nonzero physical h/g and calibrated sign of g). At η=0 it is impossible. This does not assert that independent copies have zero preparation cost.

## 4. The single-orientation ceiling is sharp on actual long interacting records

For the original calibrated camera at any fixed N, use repeated two-frame windows (e.g. frames at 2jh and (2j+1)h) within a long stationary trajectory, with independent sensor noises at each frame. The physical scalar generator has uniform centered L² contraction exp(−Γ r t) by the true Gibbs Poincaré and skew part energy identity. For disjoint W_j,W_l, Markov conditional expectation at the endpoint/start of their physical windows, followed by this contraction, bounds |Cov(W_j,W_l)| by exp(−Γ r gap) times the common second moment bound. The sensor noises on disjoint frames are independent; no independence of the physical blocks is assumed. Therefore the sample-mean calibrated witness variance ≤C(h) s1²s2²/n, uniformly in N. Its nonzero means under P and P^r give vanishing direction error as n→∞, for fixed λ,g,h. A full symmetric time grid may include all these frames; the same witness test is a function of the full record in either direction, with reverse distribution defined physically, and the bound remains valid. Hence TV(P,P^r)→1.

With an unknown orientation once per full long record, for 0≤η<1 equations (2)–(4) then give the exact limits

    e_η → (1−η)/2,
    I_η → η log[(1+η)/(1−η)].

Indeed E_M|v|=TV(P,P^r)→1, and the continuous bounded function η v artanh(ηv) converges in mean to η artanh η. These limits need no Gaussian approximation, large-volume/time interchange or critical scaling. Uniform contraction and witness bounds even give a common approach to TV=1 across volumes at fixed parameters. The amount of arrow information obtainable from one long movie with uncertain handedness is explicitly limited by its classical orientation calibration. Conversely the covariance-curvature dissipation inference of R144/R146 still works unchanged using the first channel alone: the full true hidden EPR is identifiable in the specified model class even when η=0.

## 5. Scope and conservative numerical identity audit

The equations are exact observation-mixture and Bayesian testing identities, applied to the actual interacting M2 with independently established finite physical-time witness and mixing. They are not a priority claim for Bayes mixtures or a new critical exponent. They provide a sharper matched physical observation control: identical full static law and entire individual-channel movie laws, same actual hardware and noise, a single handedness label controlling direction and the distinction between independent-record and continuous-record resources.

For a purely arithmetic example the attached verify_calibration.js checks the exact mixture TV and KL identities and inequalities on a four-point reversed probability pair for multiple η. Such arithmetic is not physical simulation. The actual model estimates are the R144 interacting proof. Original M1 critical Gate D remains INCONCLUSIVE; formal Phase04/05/Q and primary Gate G cannot be promoted by this new noncritical result.
