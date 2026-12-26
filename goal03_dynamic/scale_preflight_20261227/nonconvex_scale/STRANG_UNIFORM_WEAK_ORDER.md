# Uniform stationary weak-order two for scalable symmetric split

Original finite Galerkin polynomial active model (any fixed R, fixed finite r, external source h_ext=0); no new physical field. Completes the uniform moment step left open in SPLIT_R5_STATIONARY.md. Constants are cutoff- and observable-dependent; not numerically priced.

Write B=B_c+D_a, B_c=-Kx-rx-(u/6)Πx³, D_a=gΠ|∇x|². Q=K+m with fixed positive m, D_c=B_c+Qx. Numerical step h, a=e^-Qh, β=(1-a)/Q, c²=(1-a²)/Q. Passive trapezoid preimage F=x−βD_c/2, W=h||F||²_(c^-2). Deterministic active half-step Φ obtained by explicit midpoint of D_a,h=η_h D_a, η=(1+h²(1+||x||²)^2)^-1. Transition Φ -> passive Gaussian implicit trapezoid -> Φ. Fixed-h invariant and local weak order2 proven in prior report; here uniform h moments and stationary rate.

## 1. Deterministic active-step estimates

All constants below allowed to depend on fixed cutoff and polynomial degree. For small h, ||Φ(x)-x||≤C h η_h(x)(1+||x||²)≤C, since the midpoint perturbation is uniformly bounded and 1+||x||² and its midpoint counterpart are comparable. Also ||D(ηD_a)||≤C η(1+||x||): derivative of log η is bounded by C/(1+||x||). Thus
    Φ(x)-x=(h/2)ηD_a(x)+O(h² η²(1+||x||)^3).
Passive map has both bounds
    c0 ||x||(1+h||x||²) ≤ ||F(x)|| ≤ C0 ||x||(1+h||x||²).
Lower follows from <x,β^-1F>=<x,(β^-1-(m-r)/2)x>+(u/12)∫x⁴≥c h^-1||x||²+c||x||⁴, then Cauchy. h c^-2 uniformly positive and bounded, so W comparable to ||x||²(1+h||x||²)^2, including at large x. Gradient DW=x+O(h(1+||x||³)+h²||x||⁵); Hessian O(1+h||x||²+h²||x||⁴). Expanding active increment with preceding estimates gives
    W(Φ(x))-W(x) = (h/2)η<x,D_a(x)> + O(h^(3/2)(1+||x||⁴)).
Indeed sup_x h η(1+||x||)=O(sqrt h), sup h²η(1+||x||³)=O(sqrt h); Hessian times squared displacement ≤C h²(1+||x||⁴). As D_a quadratic, absolute active change ≤C h(1+||x||³)+C h^(3/2)(1+||x||⁴).

For any fixed p≥1, define W_p=W^p (use integer p≥1). By the mean value theorem and uniform comparability of W along bounded active displacement, 
    |W_p(Φ(x))-W_p(x)| ≤ [C_p h(1+||x||³)+C_p h^(3/2)(1+||x||⁴)](1+W^(p−1)).
For any ε>0 choose fixed sufficiently large R_ε; for ||x||≥R_ε, W_h(Φ(x))/W_h(x) lies in [1−ε,1+ε] uniformly in small h. To see this, ||DF||≤C(1+h||x||²), lower bound ||F||≥c||x||(1+h||x||²), bounded displacement. Same comparison holds for (1+||x||)^j. No invertibility of explicit midpoint required.

## 2. Passive Gaussian power drift

For input x and passive deterministic preimage w=a x+βD_c(x)/2, exact identity from earlier proof:
    W_d=h||w||²_(c^-2)=W+h<x,B_c(x)>.
The passive radial estimate <x,B_c>≤a_exp ||x||²−(u/6)||x||⁴ implies W_d≤W−c h||x||⁴ outside a fixed compact. Whitened preimage noise in W scale is sqrt(h) Z, standard real normal. For integer p, expansion of norm power and cancellation of odd Gaussian terms gives
    E W(Y')^p ≤ W_d^p+C_p h(1+W_d^(p−1))
for exact solve and h≤h0. Row-local approximate solve residual ≤h³ in F adds O(h³)(1+W_d^(p−1/2)) after Gaussian expectation, since sqrt h c^-1 is uniformly bounded; with W^1/2≤C(1+||x||³) this is absorbed by negative quartic for small h outside compact. For W_d≤W, W_d^p−W^p≤−(W−W_d)W^(p−1). Hence
    E[W_p(Y')−W_p(x)] ≤ −c_p h||x||⁴(1+W^(p−1))+C_p h(1+W^(p−1))
with fixed adjusted constants everywhere (outside compact, W large; inside absorb bounded terms). 

## 3. Integrate over stationary full composition

Let X have invariant law ν_h of full split, X'=Φ(X), Y' passive from X', Y=Φ(Y'). Y has law X. Fixed-h geometric Foster already guarantees all moments, so all expectations finite. Write stationary telescoping sum of W_p over stages:
    0=E[W_p(X')−W_p(X)] + E[W_p(Y')−W_p(X')] + E[W_p(Y)−W_p(Y')].
The passive negative term evaluated at X' can be bounded above by −c h||X||⁴(1+W(X)^(p−1))+C h via active bounded-shift comparability. Positive lower powers similarly transfer. For last active term apply comparability in reverse to Y' relative Y (no inverse needed since |Y−Y'|≤C), and use stationarity Y~X. Then
    0 ≤ −c h E[||X||⁴(1+W^(p−1))]
        + C_p h E[(1+||X||³)(1+W^(p−1))]
        + C_p h^(3/2) E[(1+||X||⁴)(1+W^(p−1))] + C h.
Choose sufficiently small h to absorb h^(1/2) term, then fixed large compact radius to absorb ||X||³ and lower powers into negative quartic. Uniform E||X||⁴(1+W^(p−1))≤constant, hence uniform all polynomial moments using comparison W≥c||X||². This argument works even for nonconvex r and arbitrary fixed finite R; no active one-sided derivative certificate required.

## 4. Stationary weak rate

Full local expansion for smooth polynomial-growth f: active midpoint half-step I+(h/2)D_a·∇+(h²/8)(D_a·∇)²+O(h³ weighted); tamer changes generator by O(h² polynomial). Passive trapezoid expansion I+hL_c+h² L_c²/2+O(h³), previously derived by additive Gaussian Taylor. Symmetric composition gives I+hL+h²L²/2+O(h³), L=L_c+D_a·∇, and row-local solve error O(h³) preserves local order. All needed derivative remainders polynomial at fixed cutoff, no uniform-in-R claim.

For exact continuous invariant μ, physical radial quartic dissipation gives polynomial Foster and compact elliptic minorization, hence geometric weighted mixing for each polynomial-growth test f. Poisson solution Lu=f−μf has polynomial growth; elliptic interior estimates on balls of radius (1+||x||)^−3 give polynomial-growth derivatives as in prior report. Apply stationary expansion to u and Lu with uniform moments in ν_h: ν_h Lu=−(h/2)ν_h L²u+O(h²) and ν_h L²u=O(h), hence |ν_h f−μf|=O(h²). Fixed finite-lag polynomial movie moments analog via weak telescoping, including actual observable independent detector noise moments. Need polynomial derivative bounds on exact finite-time semigroup; finite-cutoff one-sided drift upper does exist (e.g. compact product norm lower for trigonometric polynomials) even if unusably large, suffices for finite time derivatives and growth. Result is a rate, not a usable quantitative C_f, not KL continuity or a gate pass.

## 5. New independent R5 symmetric split fixed-step result

Seed600 n16, r=-1, h=.004, physical lag .016, all met before base. S0=.17850186,S1=.06699140, ratio2.66455 ±.27063 empirical delta SE, ξ/L=.20533757 (nominal propagated SE≈.0167). This falls between h=.001 explicit refinement .18573 and first-order stable split .22339. No selective reporting. None proves a physical continuum interval. A fresh paired same physical lag .016 h=.004/.002 symmetric method seed601 n20 under original field zero is running. No external field branch until user approves.

## 6. Paired R5 result (completed)

Seed601 n20, paired h=.004/.002 identical lag .016; all pairs met before average. Connected S0=.16527693→.16529345, S1=.06938499→.06933959, ratio2.38202727→2.38382493. ξ/L=.18710200→.18722365, paired difference +.00012165 ±.00009596 empirical jackknife SE. This is much smaller than gap to original fixed actual lower .24676185 and consistent with independent h=.001 finite-burn refinement .185725. Confirms numerical resolution in the tested mass at h0, not a rigorous continuum interval or no-go for all r. User asked to decide separate source branch; no source change until authorized.
