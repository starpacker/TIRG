# Gaussian normal-ordered connected j²u：O(R) leading 分类与生成 quadratic gradient

Scope: positive fixed r, original sharp Fourier B_R, fixed b,c and h=.004, exact Gaussian tangent at u=j=0. Explicit normal-ordered A°=V_J−ΓV_J, D°=−∇W4; not original H=0 uncompensated branch, not fixed u=1/critical. This extends `NORMAL_ORDERED_GAUSSIAN_FIXED_H_FULL_CONNECTED_UV_BOUND_ZH.md` and single-bubble ledger. No new physics/sampling. Write K_p=9|p|², q_p=K_p+r, s_p=1/q_p. All Wick sums below use ordered Fourier words, same existing fixture convention.

## 1. Remaining classes after power count

Connected four external roots have unique cycle. For high |p|∼N, only m2 J–J single response+cov yields O(1) per p; its diagonal drift m0 collapse already canceled. Remaining possible O(N^-2) per p classes are (a) J–u m2 single response+cov; (b) J–J m2 two cov; (c) J–J–u m3 one cov/two response; (d) J–J self-energy first duration moment. All other cycles O(N^-4) per p or smaller, sum O(1) (dyadic). All bridge momenta belong to finite fixed set; at high p each cycle momentum is ±p+fixed shift. In ordered coefficient products and scaled time integrals, replacing shifted K,q by K_p and fixed-low K by0 has error O(N^-1) relative to leading N^-2 terms, hence O(log R) summed. Sharp mask discrepancy for fixed shifts within O(1) thickness at outer B_R costs O(1) at weight N^-2. Thus the leading O(R) coefficient depends only on the constant high-momentum limit and local low combinatorics, not low directions. No assumption of rotationally uniform cutoff beyond actual ball. Sum Σ_{0<|p|≤R}1/K_p=(4π/9)R+o(R) by radial Riemann sums (singularity integrable; |p|≤εR bounded O(εR)).

## 2. J–u bubble: exact two orientations, generated gradient

V_{J,a}=−Σ_{p+q=a}(K_p+K_q)X_pX_q, D_a=−1/6 Σ_{p+q+l=a}:X_p X_q X_l:. Consider m2 response+cov cycle with J and D; each has fixed-low bridge legs. Collapse high duration t, keeping all stationary and observed placements as earlier. Outer J, inner D: inner high p has inputs −q,ℓ,m with ℓ+m=a. D coefficient −1/2 for one high leg + ordered low ℓ,m (3 high placements). Two choices of which J leg is differentiated yield per ordered p,q after time integral:

    c_JD(p,q;a)=½ (K_p+K_q)(s_p+s_q)/(q_p+q_q).

Outer D, inner J: one low ℓ in D, high pair p+q=m with ℓ+m=a; D coefficient −1/2 (three low placements). J high p has inputs m,−q with two placements. Thus

    c_DJ(p,q;m)=[(K_q+K_m)s_q+(K_p+K_m)s_p]/(q_p+q_q).

Both =1/K_p+O(|p|^-3), positive. Each duration first moment O(N^-4), summable; strip/propagator errors O(1) by fixed-low anchored time integrals. Normal ordering of collapsed low quadratic is valid: a self-contraction of its two remaining bridge legs would create another cycle or disconnected tadpole, not in the connected class. Therefore total effective low drift at order j u is

    +(2Σ_{p≠0}1/K_p) P_low :φ_low²: + o(R)
      = +(8π/9) R P_low :φ_low²: + o(R).

This is a scalar gradient of cubic potential, but **crossed with the remaining low non-gradient J**, so not arrow-null. With D2°=−½ P:φ²: the corresponding coefficient is ε_eff=−(16π/9) R j u+o(R). All stationary and gap placements of this collapsed graph are exactly the low mixed coefficient [jε]F(A°,D2°). Previous full/restricted charge tree fixture proves it is independent of R once ≥4, strict negative [−1.448683e−6,−1.448681e−6] at r=1,h=.004. Hence this class gives positive leading linear R.

## 3. m3 J–J–u cycle with one covariance

The two response edges on three cycle vertices form a tree with a unique outgoing low bridge (response to root), and three incoming low bridge legs. High time relative integral has scaling K_p^-2, two J polynomial factors K_p², one cov s_p~K_p^-1, hence O(K_p^-1). After summing internal orderings each leading tensor is constant independent of low charges, with symmetric low input combinatorics from ordered vertices. Therefore collapse gives a real scalar local cubic low drift c_R P_low:φ³:, i.e. gradient quartic. It is a j²u *single* tangent on Gaussian reference; its arrow strictly zero. Duration first moments of high tree extra factor O(N^-2) ⇒ summable time collapse errors; charge-shift errors O(log R) and cutoff mask errors O(1). No need to compute scalar c_R to prove this class's leading arrow zero. A tree with two or three cov cycle edges is already summable. This classification does not include a quartic high vertex with extra tadpole (normal ordering deleted at anchor).

## 4. m2 J–J double covariance: scalar additive noise

Both J have low response output bridges. Their contracted high inputs induce additive centered covariance kernel

    Q_a(t)=2 Σ_{p+q=a} (K_p+K_q)^2 s_p s_q exp[-(q_p+q_q)|t|].

Factor2 from two cross Wick pairings; no same-vertex contraction. Its total two-sided mass ∫Q =8Σ1/K_p+o(R), independent of fixed low a at leading. ∫|t|Q(t)dt per p O(K_p^-2), sum O(1). For OU response r_a(t)=1_{t≥0}e^{-q_a t}, replacing Q by scalar white mass in covariance r_a*Q*reverse(r_a) has sup error ≤Lip(r_a*reverse(r_a))∫|t|Q(t)dt; low q fixed, bounds uniform R. Hence all stationary two-external-time covariance legs (including D low tree insertions, deterministic integrable response) use same approximation. This induced scalar additive noise tangent mixed with D_low is reversible: gradient drift with scalar constant positive diffusion has Gibbs density with modified temperature. Therefore leading arrow zero (direction-dependent remainder only o(R)).

## 5. m2 J–J one response/cov: first duration moment as scalar friction

Full high bubble drift kernel κ_a(t) from earlier:

    κ_a(t)=Σ_{p+q=a}2(K_p+K_q)[(K_a+K_q)s_q+(K_a+K_p)s_p] e^{-(q_p+q_q)t}, t≥0.

Its mass m0,a may depend on fixed direction and grow O(R³); retain exactly as real diagonal gradient. First moment m1,a=∫tκ_a(t)dt=2Σ1/K_p+o(R), scalar at leading; second moment sum ∫t²κ_a dt=O(1), since per pair O(K_p^-2). The low stochastic response correction is exactly r_a*κ_a*r_a (on any low response leg including OU covariance terminal legs); root-tree contraction proof: one high response edge of bubble connects the two J, leaving two low bridge endpoints, so replacing it by this memory insertion maps each decorated low tree to original Wick graph with the same ordered multiplicities. This statement includes decoration on low output side of D and on low leaf side, plus stationary prehistory. It does not require assuming instantaneous high force small.

Let k_a=r_a*r_a=t e^{-q_a t}1_{t≥0}. Then

    r_a*κ_a*r_a = m0,a k_a−m1,a k_a′+E_a,
    ||E_a||_1 ≤ ½ TV(k_a′)∫t²κ_a(t)dt=O(1).

Proof: translation Taylor in L1 with derivative of bounded variation: ||k(·−τ)−k+τk′||_1≤τ² TV(k′)/2. This explicitly covers t=0 response jump of k′, no missing observation boundary; k itself continuous, derivative includes no delta. For covariance endpoints the error convolution with a bounded bare OU response gives sup O(1). For D low tree output legs integrate over its insertion time against bounded Gaussian covariance and fixed low OU, so L1 error sufficient (fixed h, stationary −∞). Remaining unperturbed covariance changes bounded by 2||E||_1||r||∞. This gives exact weak replacement including finite frame discontinuities and all stationary+gap positions.

The Laplace transform of m0 k−m1 k′ is (m0−m1 s)/(s+q_a)^2, precisely first derivative of low response for local linear operator (1+j²m1)∂t+q_a−j²m0,a. With nonlinear gradient D_low, this replacement decorates every low tree response leg, including the response carrying its own drift insertion, and changes Gaussian covariance legs via same response. Equivalent tangent of

    (1+j²m1) dX = [−q X+j² m0,diag X+u D_low(X)]dt + √2 dW

at j², with leading scalar m1=2Σ1/K_p. A possible order j² scalar white noise above is included by changing RHS covariance. At each fixed R, after dividing by scalar friction this is a gradient diffusion with scalar noise. It is reversible for small j,u (positive baseline r, confining gradient quartic). Thus all these local tangent mixed coefficients with D_low are zero. Original m1,a deviations o(R) need not reversible but produce o(R) response (fixed finite-low coefficients and OU semigroups). m0 kept exact, no product with m1 at order j². This is not a claim of full colored-noise reversibility: the memory/colored kernels are replaced only to leading order and error priced above. It addresses the prior O(R) duration-first-moment/observation-strip obstruction rather than silently dropping it.

## 6. Combined asymptotic and caveats

Under the **explicit normal-ordered Gaussian anchor**, connected fixed-h coefficient therefore has sole surviving O(R) term from the J–u scalar quadratic generation crossed with J:

    [j²u]F_h = −(16π/9) R [jε]F_h(A°,D2°) + o(R).

For fixed r=1,h=.004,b,c and R≥4 mixed coefficient support saturates, the leading slope is positive ≈8.091e−6 per R. This does not cancel the original uncompensated zero-mode field tadpole O(R³); mass insertion terms require separate ledger. Nor is the generated bare scalar quadratic potential itself proof of renormalized physical p_R or critical Jp dominance (u fixed, higher loops, physical rescaling, time normalization and camera projection all still unpaid). This is first interaction derivative at Gaussian anchor, no interchange of u,R limits; no Gate D conclusion. All calculations source-only mathematical.
