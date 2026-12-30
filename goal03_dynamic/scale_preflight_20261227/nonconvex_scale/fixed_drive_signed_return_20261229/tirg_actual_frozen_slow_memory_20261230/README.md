# First gate: actual slow-coordinate freezing at the critical amplitude; required old hidden-state memory

2026-12-30. Original continuous zero-external-field fixed-drive M1. This is a finite-time first-principles transfer at the *critical fluctuation amplitude*, not replacement of the actual stationary ensemble by clamped equilibrium. It bypasses the endogenous observation/posterior score issue for a specific, stronger test: freeze the actual slow initial coordinate and propagate its actual initial hidden state with the same high noise. It also gives a precise force-mixing/response criterion for a critical no-go and a required memory signature. No new simulation, integration, confirmation or collaborator task.

## 1. Notation and actual critical hypotheses

Write q0_noise=2/V; q is the scalar zero mode, m_R=E q, S_R=Var(q), Z_t=(q_t-m_R)/sqrt(S_R) (not the local quadratic Z_field). Consider the regular slow critical candidate of 272f6906: S_R->0, chi=V S_R->infinity, actual normalized microscopic slowness ||Z_t-Z_0||_2->0 for each fixed t, and marginal normalized Fisher u->0 when the strict weighted moment floors are invoked. No exponent or actual existence is asserted. E Z_t²=1. Denote
    eps_R(T)=sup_{0<=t<=T} ||Z_t-Z_0||_2.
For each fixed T, pointwise slowness implies uniform eps_R(T)->0: by stationarity and triangle, d(t)<= d(t+s)+d(s) for any s>=0; integrate s on [0,T], so sup_{t<=T}d(t)<=2/T integral_0^{2T} d(u)du ->0 by bounded dominated convergence. No assumed rate.

Let H be all nonzero modes, eta=P_H psi. At actual time zero (the start of this argument), freeze q at its *actual initial value* Q_i=q(0). Define bar_eta_t^Q to follow the original H equation with the fixed prescribed uniform q=Q_i, starting from the actual eta_0 and using exactly the same high Brownian increments. This is a mathematical synchronous comparison, not a physical acquisition or a stationary clamped state. Write bar_psi_t=Q_i+bar_eta_t^Q. Initial Q_i and eta_0 may have their full original conditional correlations.

## 2. Uniform clamped moment and finite-time comparison

The common metric of 826822c and 015f62c applies to any Fourier-invariant H including arbitrarily small nonzero radii, with all-background forward metric growth at most t0=.234. For prescribed constant q, the exact nonlinear secant has Euclidean bound C_M exp(t0 t). It applies to the whole H, without assuming the latter is thermodynamically mixing. Existence on compact times follows from the deterministic metric inequality after subtracting the additive high noise.

All fixed spatial L4 norm moments of bar_psi are uniformly bounded in R and time under the actual initial law; this useful fact follows directly rather than assuming clamped equilibrium. For a fixed q value Q_i and full clamped field phi=Q_i+eta, Z4=integral phi^4, P3_H=||P_H phi³||²:
    L^Q Z4 <= C(1+|Q_i|^4+Z4)-c P3_H.
Indeed the gradient test is 4P_H phi³, kinetic quartic energy nonpositive by integration by parts, mass term <=C(Z4+|Q_i|^4), active paired with P_H phi³ and bounded by Young plus ||Dphi||_4^4 <= C||phi||_4^4 (larger smooth Fourier ball multiplier). Noise trace term <= C integral phi². The missing zero-mode projection is explicitly accounted for. Also
    <P_H phi³,eta>=Z4-Q_i integral phi³.
For Z4>=C|Q_i|^4 this is >=Z4/2, and ||eta||<=2 Z4^(1/4). Hence
    P3_H >= c' Z4^(3/2)-C'|Q_i|^6
globally. The quadratic variation of Z4 is 16 q0_noise P3_H. Apply (1+Z4)^p, absorb the q0 term for every fixed p at large R, and obtain
    L^Q (1+Z4)^p <= C_p(1+|Q_i|^{6p})-c_p(1+Z4)^p.
Increasing concave cutoffs and Gronwall are valid for the clamped process; average over the actual initial state whose Q_i and Z4 moments are uniform. Thus all the moment constants needed below are uniform in t,R, including for long windows. No unprojected sixth moment needed.

Set delta_t=q_t-Q_i. Exact forcing difference evaluated at the actual field:
    b_H(q_t+eta_t)-b_H(Q_i+eta_t)
       = -(delta_t/6)P_H psi_t²+(delta_t²/6)P_H psi_t.
The active gradient, mass and kinetic terms do not change in H. The same-complement nonlinear metric estimate consequently gives
    ||eta_t-bar_eta_t^Q||
       <= C integral_0^t exp[t0(t-s)] |delta_s|
                        (||psi_s||_4²+|delta_s| ||psi_s||) ds.
This is pathwise with the same high noise; no comparison of conditional noisy innovations is involved. Also ||psi_t-bar_psi_t||<=|delta_t|+||eta_t-bar_eta_t^Q||. Uniform force Lipschitz polynomial estimate
    |b_q(phi)-b_q(phi')|
        <= C(1+||phi||_4²+||phi'||_4²)||phi-phi'||
follows from the original mean cubic and gradient energy and bandlimit K<=1. Since delta_s=sqrt(S_R)(Z_s-Z_0), Cauchy in probability, actual and clamped all-order L4 moments (also |delta_s|<=|q_s|+|Q_i|), give
    E |b_q(psi_t)-b_q(bar_psi_t)|/sqrt(S_R)
       <= C [d(t)+integral_0^t exp(t0(t-s))d(s) ds]
       <= C (1+T exp(t0 T)) eps_R(T), 0<=t<=T.
Importantly we needed only L2 normalized slowness, not uniform fourth moments of Z. This is an O(sqrt(S)) comparison and its normalized error vanishes at fixed T; a leading-order comparison would be insufficient for critical feedback.

## 3. Actual initial conditional field propagated with frozen q must have tiny integrated force

Write mu_R^q for the **actual instantaneous conditional nonzero-field law given initial q**. Given this initial law, use independent future high Brownian noise with frozen q parameter; this is precisely the synchronous comparison above. Define F_R(q,t,eta)=E_W[b_q(q+bar_eta_t^q)|eta_0=eta] and
    B_R^{[a,b]}(q)= 1/(b-a) integral_a^b integral F_R(q,t,eta) mu_R^q(d eta) dt.
No assertion that mu_R^q is invariant for this clamped generator.

For every bounded measurable test f(Q_i), |f|<=1, actual q dynamics and initial adaptation give
    E[f(Q_i) integral_a^b b_q(psi_t)dt] = E[f(Q_i)(q_b-q_a)].
The high-noise comparison from Sec.2 and taking the supremum over all such f (which may depend on R) therefore prove the strong conditional L1 bound
    E_{p_R}|B_R^{[a,b]}(q)|/sqrt(S_R)
       <= 2 eps_R(T)/(b-a)+C(1+T exp(t0T))eps_R(T),
             0<=a<b<=T.
For every fixed interval of positive length in a regular candidate the left tends to zero. This is true for the actual joint initial conditional law, not merely a weak signed statement on a preselected f. In particular no fresh q-history reweighting or posterior high score term occurs here: it has been removed at the fluctuation amplitude by actual slow-coordinate freezing and the initial test is adapted.

A fixed finite set of soft real Fourier coordinates extends by the same proof. If X is its low vector, rank r fixed, S_X=E||X-E X||², and normalized joint actual mean-square slowness holds, freeze the actual initial X_0, evolve entire complement with same noise. The L∞/derivative L∞ bounds of the low finite Fourier space <=C sqrt(r)||delta X|| control cubic and active difference forcing. Clamped Q moments remain uniform: <P_H phi³,eta>=Z4-<phi³,X_0> and ||X_0||_4<=C_r||X_0||; kinetic correction <phi³,K X_0> bounded by C_r Z4^(3/4)||X_0||. This yields the analogous estimate with constants C_r and vector modal force, using the modal force Lipschitz bound for normalized real Fourier tests. No extension to an extensive low rank with uniform C_r is claimed.

## 4. New actual memory lower at critical amplitude after resetting q to its COMMON mean

The previous short-window score proof located a required old-state covariance. The frozen comparison now proves a more direct observable memory signature: even with q reset to a common fixed mean m_R (rather than initial q), the actual initial hidden field must carry a force bias of order sqrt(S_R), which is much larger than fresh-noise scale 1/sqrt(V) when chi diverges.

Define the fixed short-time reset-force predictor
    A_T(eta_0)= (1/T) integral_0^T E_W[b_q(m_R+bar_eta_t^{m_R}) | eta_0] dt,
where exactly the same actual initial nonzero field is retained, initial q parameter reset to m_R. This is an analytical conditional function of the initial state. Let F_T(Q,eta_0,W)=T^-1 integral_0^T b_q(Q+bar_eta_t^Q)dt along same high noise. For Q_i=q_initial=m_R+delta, compare the two clamped trajectories by the finite-time metric, using force difference in Sec.2. On bounded normalized slices |Z_0|<=M, |delta|<=M sqrt(S_R); with uniform clamped moments the indirect hidden-state contribution to E|F_T(Q_i)-F_T(m_R)| is O(sqrt(S_R) T) for T<=1.

The direct parameter force at fixed eta is exact:
    b_q(Q_i,eta)-b_q(m_R,eta)
      = -delta [tau+(Q_i²+Q_i m_R+m_R²)/18+||eta||²/6].
Let Lambda_i=tau+integral psi_0²/6. The coefficient differs from Lambda_i by O(|delta|(|Q_i|+|m_R|)) plus (||eta||²-||eta_0||²)/6. For the frozen Q_i process the generator of ||eta||² is
    -18G-2tau||eta||²-(1/9)(Z4-Q_i M3)+2a<eta,|Dphi|²>+q0_noise rank(H),
bounded in every fixed Lp by the just proved moment bounds; martingale bracket is 4 q0_noise||eta||². Thus || ||eta_t||²-||eta_0||² ||_p <=C_p(t+sqrt(q0_noise t)). For any bounded test g(Z_0) supported in |Z_0|<=M, the force difference at initial critical amplitude satisfies
    | E[g(Z_0)(F_T(Q_i)-F_T(m_R))]/sqrt(S_R)
        + E[g(Z_0) Z_0 Lambda_i] |
       <= C_{M,g}(T+sqrt(q0_noise T)+sqrt(S_R)).
All expectations include same high noise, bounded initial tests. The direct coefficient and hidden response are explicitly separated; this estimate is short-T and does not assume long-time restoring of full nonzero modes.

By Sec.3, the first term with F_T(Q_i) alone is o(1) at this normalization for each fixed T. Therefore
    E[g(Z_0) A_T(eta_0)]/sqrt(S_R)
       = E[g(Z_0) Z_0 Lambda_i] + O_g(T)+o_R(1).
In a regular critical candidate with the standardized nondegenerate TV scaling used in e349f1b/272f, fixed positive and negative normalized q windows with bounded Lipschitz gates g_+,g_- and masses bounded below can be selected. (Uniform second standardized moment ensures uniform integrability of the first moment, so a nondegenerate limiting density has both signs.) Normalize each gate by its actual mass, choose supports Z>=c_* and Z<=-c_* respectively. The weights g_+ Z and -g_- Z are bounded nonnegative Lipschitz weights, so actual weighted curvature floor from 272f gives >=.095 on both weighted slices at tau>=-.234. Consequently for a fixed sufficiently small T>0 the two conditional weighted means of A_T(eta_0) on the opposite critical q slices differ by at least c sqrt(S_R), c>0. By Cauchy across these two bounded normalized weights, 
    liminf Var(E[A_T(eta_0)|q_initial])/S_R > 0.
This is an actual *required* memory at the critical amplitude in the OLD hidden state AFTER erasing q's value and using only deterministic common-mean clamped evolution for the predictor. Initial correlations cannot be replaced by independent high equilibrium even on this scale. Fresh finite-time posterior variance O(1/V) given initial state does not account for this O(S_R) conditional predictor variance. It does not prove the actual critical candidate exists; it does not establish a uniform upper or lower on such memory as T->infinity.

## 5. Precise force-mixing/response route to a genuine critical no-go

The quantitative estimate in Sec.3 holds also for growing T_R if (1+T_R exp(t0 T_R)) eps_R(T_R)->0. In particular one may choose a slowly increasing diagonal time from fixed-window slowness. If a purported conventional dynamic scaling supplies a quantitative eps_R(C log R)<=O(R^-zeta) for each fixed C, choose T_R=c log R, c*t0<zeta.

Suppose one could additionally establish, on the actual q windows, BOTH:
(a) clamped whole nonzero-field force mean B_R^eq(q) exists, and actual conditional initial states propagated at frozen q converge to this mean with late-window error o(sqrt(S_R)) in L1(p_R);
(b) B_R^eq(q) has strictly negative slope bounded away from zero on the shrinking q window encompassing the two typical slices above (or the corresponding strict finite secant).
Then Sec.3 on the last unit window [T_R-1,T_R] would imply E|B_R^eq(q)|=o(sqrt(S_R)), contradicting the two-slice slope separation >=c sqrt(S_R), independently of the value at m_R. For example with a uniform clamped force mixing error C exp(-gamma T), S_R~R^-s, one needs c>s/(2gamma) as well as c*t0<zeta. This is an explicit sufficient route and quantifies the actual obstruction: the whole nonzero generator includes infrared modes, so its force mixing and its q response cannot be inferred from the high union contraction alone. Neither (a) nor (b) is now established. Do not use this conditional criterion as a pass.

## 6. Decision

The true slow-critical hypothesis now supplies a direct first-order constraint on the whole frozen nonzero generator with the ACTUAL initial conditional states, without conflating observed low path likelihood with deterministic tangent response. It also identifies a necessary order-sqrt(S_R) old hidden-state force-mean memory after a common-mean reset. These are stricter targets for the remaining physical proof. No new integrations/confirmation/collaboration. Original zero-field criticality/no-go, same critical family exponents and strong Jp dominance remain unproved. Gate D OPEN.
