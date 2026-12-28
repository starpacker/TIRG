# 独立审计 detector overlap：次幂共定位正确，B 内有号 witness 扩展与 projection 反例

Mathematics-only; audit `tirg_detector_overlap_subpower/REPORT_ZH.md`. Actual latent movie law arbitrary, independent additive Gaussian detector as physically specified. No new physical samples, no protocol changes. Main theorem valid with stated uniform assumptions; adds a direction-specific *existence of bounded B witness* (not fixed A/common pair projection).

## 1. Cauchy/Remez proof check

For any signed latent μ with TV≤1, Gaussian convolution U(z) complex modulus equals kernel prefactor times exp(+.5 Im z·Σ^-1 Im z) times ≤1 real factor. Thus uniform entire bound M exp(d r²/(2s0)) on polydisc of radius r, dominated on complex compact sets; Taylor coefficient Cauchy bound correct. On Q=[−L,L]^d, total-degree tail ≤M e^{d r²/(2s0)}Σ_{k>n} binom(k+d−1,d−1)(L/r)^k. Set r=max(2L,sqrt(n s0/d)), geometric-polynomial tail gives exp[−.5 n log n+O(n)] with constants only fixed d,L,s0. n~C logξ/loglogξ permits ε≤ξ^-C2 for any fixed C2. No dependence on hidden tails, beyond finite signed mass. For actual bounded labels a,c, masses u=ma,v=mc TV≤1 exactly.

Elementary univariate Remez: normalize Lebesgue measure on E; choose n+1 quantiles at (i+.5)/(n+1), in closure of E (continuity suffices), separation at least |E|/(n+1) between adjacent quantiles because Lebesgue density ≤1. Lagrange products yield bound (C/δ)^n sup_E |P| with factorial denominator; factor2 margin root chose harmless. Multivariate Fubini good projection slices occupy fraction≥δ/2 and on each first-coordinate slice measure≥δ/2. For each fixed first coordinate, extend polynomial on good projection by induction in d−1 coordinates. Bound (C_d/δ)^{dn} valid even for arbitrary measurable E. δ=1/4 and big fixed exponent gives strict small-value set <Q/4 for nonzero polynomial; two good sets intersect ≥Q/2. L2-sup equivalence exp(O(n)) follows from same single-polynomial good set. No need invoke sharp Remez theorem.

m≥m0,m≤M imply m0 p_Q²≤||u||²₂≤M p_Q², similarly v. Lower p_Q²,j_Q²≥ξ^-C0 and m0^-1 subpower make uniform Taylor errors negligible even relative to good-set thresholds exp(−O(n))||u||₂. Then root lower ∫u²v²/m³≥M^-3 m0² p_Q²j_Q² exp(−O(n)), upper≤m0^-3 M² exp(O(n))p_Q²j_Q² correct. Fixed Q capture fractions subpower yields global overlap lower, not global upper. Statement p_Q² etc are nonzero; Q fixed L>0. At finite ξ use explicit constants; asymptotic theorem n=o(logξ). No hidden assumption of stationary Markov latent or Gaussian dynamics.

A weaker sufficient input than latent tightness for m0^-1 subpower: after detector whitening, existence of a latent ball with radius L_ξ=o(sqrt(logξ)) and mass ≥ξ^-o(1), then min density on fixed Q≥mass×const exp[−C(L+L_ξ)^2] is subpower. Tightness gives a fixed-radius positive mass. Merely all moments subpower need NOT guarantee this (latent could drift to log ξ); must check local capture separately, cannot infer from roadmap.

## 2. Actual R3–R6 camera assumption status

Original B has fixed d=30 real channels (three complex modes, five frames) and independent circular Gaussian detector. Original R3 sensor variances for shells 9,18,45 protected in `recovery_archives/collab/TIRG_Phase03_mixing/base/sensor.json`: .0007476619160650642,.00043839161449976796,.0002236587457687685 (complex variance convention). Finite R3 additive noise can be whitened per real channel, making covariance I without changing physical protocol; all symmetry transformations retained (time reversal permutes frames; third-mode sign flips). Archived `upstream/parity.md` provides both local signals within C5, so finite-box local positivity. C5 is product radial disks; choose a containing fixed cube after whitening, positive density lower via any latent positive-mass ball. Constants not evaluated quantitatively here.

For varying R4–6/future ξ, available actual static-only calibration and roadmap specify same camera dimension and independent gain/noise policy (relative SNR predetermined), but do not provide uniform true local label capture or noise-whitened latent tightness/ball mass along full critical family. Whitening can always set detector covariance I even if physical noise decays, but then latent signal scales in noise units; this merely relocates needed assumption, cannot treat it as proved. Independent calibrated static branches/original zero field must stay separate, R6 unconfirmed. Therefore theorem assumptions finite R3 plausible/verified positivity, not certified critical R3..∞, no exponent conclusion.

## 3. New bounded signed B witness existence from same overlap theorem

Assume Q invariant under sign and time involutions (axis-aligned cube in original whitened mode/time coordinates). Let P_u,P_v degree≤n approximate u,v, P=P_u P_v degree≤2n. Root above bound ||P||∞≤ξ^{o(1)} p_Q j_Q. The signed pairing with posterior product is

    E_m[1_Q a c P] = ∫_Q (uv/m) P
                    = ∫_Q (uv)²/m + negligible error.

Taylor error bound choose C2 large compared C0; ||uv/m||_1≤(M/m0)p_Q j_Q, ||P−uv||∞≤ε(||u||∞+||v||∞+ε), hence negligible relative to p_Q²j_Q² ξ^-o. Main integral ≥m0²∫u²v²/m³≥p_Q² j_Q² ξ^-o(1). Expand P in tensor Chebyshev T_α(y/L), |α|≤2n; coefficients bounded by 2^d||P||∞ via cosine orthogonality. Number ≤(2n+1)^d=ξ^{o(1)}. Hence at least one bounded test O_α=1_Q T_α has

    |E_m[a c O_α]| ≥ p_Q j_Q ξ^-o(1).

Can symmetrize each O_α to sign-even/time-odd by averaging four involution characters; since ac has these parities and m equivariant, pairings retained, |O|≤1. This is an existence theorem for a **predeclared subpower-size bounded menu on B**, not requiring choose sign(ac) arbitrary posterior. More directly E_Q|ac|≥p_Q j_Q ξ^-o by overlap and sup bound. To select an actual witness requires independent validated score evidence, no test chasing confirmation. This proves some B-observed signed product direction is nonvanishing at expected power, not necessarily fixed b,c power test, A, or common pair projection. It does not give conditional covariance k=c−ab.

## 4. Sharp counterexample to extending signed projection without new dynamical direction

Take independent real Gaussian latent U,V, independent fixed standard Gaussian detector on both. Let f(U)=tanh U, g1(U)=tanh(2U), h(V)=tanh V. Write f̃,g̃1,h̃ for conditional Gaussian-noise averages given respective observed coordinates. Choose g=g1−λ f, λ=E[f̃ g̃1]/E[f̃²], then E[f̃ g̃]=0. g not zero: Gaussian convolution injectivity on finite signed measures (Fourier) implies smoothed functions cannot be proportional unless originals are, which tanh and tanh2 are not. All f,g,h bounded odd; scale by small positive δ so |a0|+|c0|≤1 with a0=δ f(U), c0=δ g(U)h(V), b0=0. Define actual label probabilities conditional latent by (1+σ a0+στ c0)/4, valid, priors independent uniform by oddness. Field-sign involution U→−U swaps σ; time reversal V→−V swaps τ, actual joint law and detector equivariant.

Posterior a=δ f̃(Y_U), c=δ g̃(Y_U)h̃(Y_V), b=0. Both nonzero on every fixed nonempty open Q (analytic density), overlap positive and bounded below independent ξ if repeated family; all theorem assumptions satisfied. Yet exact signed projection of ac to retained Y_V is

    E[ac|Y_V]=δ² h̃(Y_V) E[f̃ g̃]=0.

Thus even stronger local co-location, analyticity and genuine Gaussian detector do not imply projection on a designated low readout. This is an abstract valid latent/label counterexample, not physical M1, and only rules out generic detector argument for A/common projection. Actual M1 must use intershell transport, charge-specific signs or an independent directional angle. No new samples; Gate D unchanged.
