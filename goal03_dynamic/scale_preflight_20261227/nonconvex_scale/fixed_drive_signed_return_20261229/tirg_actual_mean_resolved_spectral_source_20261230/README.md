# First gate: mean-resolved signed high-source spectral cap, and actual local marginal Fisher constraints

2026-12-30. Original continuous fixed-drive zero-external-field M1. Pure analytical/deterministic rational work, no physical integration. Refines the signed direct high-response certificate by using the actual common mean/radial moment constraints and the exact score projection of the nonlinear source. Also derives local point/sample anti-concentration inputs; these do not yet provide a low-frequency coercivity proof.

## 1. Exact score source-power identity on spectral subsets

Retain the actual regular weighted slice setup of 272f and 76dc6c. Denote m=E psi zero-mode, z=E integral psi², Y=Q-z², J=E||U||², g=E||DU||², G=E integral |Dpsi|². Here U is the directional Fisher-score projection of each nonzero Fourier coordinate of psi (as in 76dc6c). Let r=psi²-z-2mU; the exact per-mode score IBP implies E r_k U_k=0. Thus for ANY nonzero spectral set H,
    E||P_H psi²||² = 4m² J_H+||P_H r||² <= Y-4m² J_{H^c,nonzero}.
This is stronger than using total Y regardless of mean. The projection identities are unchanged for bounded q-dependent slice weights because nonzero directional derivatives do not differentiate that weight. Directional Fisher sums give exact lower J_L for physical radii below beta by restricting the original outward geometric cells of signed.py to the prefix with upper radius i/1024+2/100000 <=beta. Cells are not selected from observed spectra.

For the complete high response source the needed quantity in 54ce156 is U_H=E <P_H psi²,C^-1 P_H psi²>, C=9K_H+tau. Therefore with tau>=-th, kap=9beta²-th,
    kap U_H <= Y-4m² J_low.
More generally subtract score energy in high tails, because C^-1 decreases:
    kap U_H <= Y-4m² [J_low+sum_{j}(F_j-F_{j-1}) J_{kappa>=gamma_j}],
    F_j=1-kap/(9gamma_j²-th),
for increasing thresholds gamma_j>beta and F_0=0. The score residual orthogonality holds in each mode independently, hence this is a signed spectral source bound, not an approximation treating thin shells as independent responses. The tail version uses only cells whose lower radii are strictly above gamma_j (guarded by 2/100000).

## 2. Mean-resolved moment constraints, not fitted mean

In each rectangle for actual z,t=-tau, and m, define mu=min |m| on its interval, w=upper 18a m. Use exact lower J,g and the interval stationary radial bound from 76dc6c:
    (1-c_k)Y <= A-(162-k)G-(k-18am)g-4 c_k m² J,
    A=18n+18t z-z², c_k=81a²/(4k).
In particular use w (signed, not an absolute upper) and mu², iterate exact directional score floors. All rectangles maintain z>=m²+J and Q cap. The true mean balance is 18aG=m(z+2J-18t)+M_r, with M_r=<r,psi-m-U>, |M_r|² <= (z-m²-J)(Y-4m²J). Also the two joint mean/radial shared-residual inequalities from f666b53 for ±M_r apply; their negative W coefficients may be dropped, positive W coefficient upper-paid by Gcap-g_lower. Exclude a mean rectangle only with a strict contradiction to the actual lower/upper 18aG. m range [-.8,1.775] is the previously verified actual weighted envelope at tau>=-.234, NOT an observed m value or positivity assumption.

An extra safe refinement: at fixed admissible m,z,t,Y, the Cauchy envelope of the mean RHS with respect to unknown J>=J0 is contained in its value at J0:
    m(z+2J-18t) ± sqrt[(z-m²-J)(Y-4m²J)] .
Set d=z-m²-J, B0=Y-4m²(z-m²); the variable part becomes -2md ± sqrt(d(B0+4m² d)). On the feasible positive domain the derivative of the square root is (B0+8m²d)/(2sqrt(d(B0+4m²d))) >=2|m| (square difference B0² and numerator nonnegative). Thus upper envelope increases with d and lower envelope decreases; both widen at J0. This monotonicity is used ONLY in the Cauchy-envelope exclusion, separately from the original broad-J shared-residual bound, since its direct term need not be monotone with the latter bound.

## 3. Exact rational definitive direct-return certificate

Reuse the necessary scalar inequality for full active direct return from 54ce156 (actual same-complement tangent, e=M0-tau and e<=th+epsilon if M0<=epsilon):
    AA*(zlo-6e)^2/e + BB*e <= 1+6c.
Use exact source cap kap U_H<=YH to replace total Y by YH in AA=(1-theta)kap/YH. BB, c, eta, and the product G2/variance projection are unchanged, as is the exact link z-6e>=6(ell-epsilon). All actual slice hypotheses, moment caps and numerical inequalities from that proof stand. Only refine mean where the original broad moment box does not pass; recursively bisect m until a positive certificate, exclusion by true mean, or width <=.025. Floating rankings choose from a finite rational eta/theta set; all accepted bounds exact Fraction arithmetic. Failed rectangles retained, no changed threshold or fitted physical parameter.

For the deepest original window tau>=-.234, ell=.095, epsilon=.002, original prefix version resolve.py gives:
- beta=.70: strict contradiction gap >.000596; only 16 of 7400 broad boxes needed mean subdivision.
- beta=.69: strict gap >.000616; 20 broad boxes refined, 122 subboxes checked.
- beta=.675 and .65: inconclusive (negative gaps retained).
Tight safe Cauchy envelope and high-tail variant are in resolve_tight_safe.py and resolve_tail.py; results separately archived if complete. The conservative new main result is beta>=.69 leaves signed full active direct restoring margin >.002 in the hardest original window, extending .75 of 54ce156. The same limiting moment proof applies to 9170d4f finite critical-amplitude secants because those moments match actual weighted moment limits. No claim that all physical low histories have been paid. Reducing beta to .69 expands the jointly responding fraction of the physical ball from about 57.8% to about 67.1%, still not the whole infrared block.

## 4. Actual pointwise scalar and finite sample anti-concentration: local input, not a mixing proof

For any fixed spatial point x, U=psi(x) is an actual stationary scalar marginal, with noise variance 2n (n=N/V). Its marginal stationary probability current vanishes and
    n p_x'(u)=E[b(psi)(x)|U=u] p_x(u).
Actual drift square at a point equals E||b||² by translation. Using previously proved actual global G2<.346971, Q cap, P3=E||P psi³||²<2795.221, and Agrad<18.736387 at tau>=-.234, one obtains the explicit norm bound
    [||b||]_2 <= sqrt(81 G2+.234² z)+sqrt(P3)/18+a sqrt(15 Agrad) <13.52.
Here the favorable 18 tau G cross was discarded, and a<.312. The actual n eventually >4.188. Hence scalar marginal Fisher I_x<= (13.52/n)^2. Since integral|p'|>=2 sup p, Cauchy gives
    sup_u p_x(u) < 1.62
uniformly for sufficiently large R; no Gaussian substitution or assumption on mean. Consequently P(|psi(x)|<=epsilon)<=3.24 epsilon. This is a pointwise anti-concentration bound, not a bound on spatial maxima or local rare-region volume.

A local finite sample extension: choose integer m_grid=2 floor(R/sqrt3)+1 and sample the regular m_grid³ torus grid. The original full Fourier ball contains the entire corresponding cube of Fourier modes. The cube evaluation matrix is exactly orthogonal up to m_grid³, in real or complex normalized bases. Therefore for ANY subset of n_s sample sites the stationary sample vector Y has diffusion matrix D_s >= (m_grid³/V) I -> (2/sqrt3)^3 I. Integrating its stationary marginal continuity equation against log p (allow nonzero circulating current, use smooth cutoffs) gives weighted Fisher
    E ||D_s^1/2 grad log p||² <= E ||D_s^-1/2 b_sample||².
Actual translation and the above uniform force norm imply ordinary joint Fisher trace I(Y)<=C n_s for all subsets. A radial or Sobolev small-ball bound can thus be dimension-uniform at small radius, but this TRACE estimate alone does not give concentration of local energy at a positive constant with probability approaching one. In particular it cannot be substituted for an actual localized dissipation/coercivity theorem without stronger path score concentration or control of rare regions.

One further exact zero-mean constraint for the direct adjoint product residual is available from the scalar density bound. In the unweighted f=1 case of 54ce156, xi=psi[(1-alpha)-chi], <chi,1>=0 spatially, r=||xi||, x=||C^.5chi||, alpha=6e/z. For epsilon>0 regularize inverse psi by h_e=psi/(psi²+epsilon²), g_e=epsilon²/(psi²+epsilon²). Since h_e psi+g_e=1,
    |1-alpha|(1-Cpi epsilon)
      <= sqrt(Cpi/(2epsilon)) r + sqrt(Cpi epsilon/2) x/sqrt(kap),
with C=1.62, by the exact integrals of h_e², g_e and g_e² against the bounded scalar density. This prevents perfect product alignment when e small and chi controlled, but is not used to inflate the certified margins above; its current constant alone is too weak for full infrared contraction. If using bounded normalized slice weights, the scalar density cap increases by the bound on the weight divided by its mass; no slice-uniform density cap claimed.

## 5. Decision

Signed *direct* nonlinear high response extends to beta=.69 under original deepest mass window and regular slow-slice hypotheses. Actual total low-history feedback remains unbounded above (9170d4f/ded70731), and local point/sample Fisher only supplies potential input to future low-region coercivity, not a critical no-go. Gate D OPEN. No new integration, confirmation, collaborator task.
