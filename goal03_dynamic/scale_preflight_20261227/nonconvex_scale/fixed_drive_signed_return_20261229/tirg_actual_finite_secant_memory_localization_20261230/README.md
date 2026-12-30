# First gate: actual critical-amplitude finite secants and localisation of required memory below the signed high block

2026-12-30. Original full fixed-drive continuous zero-field M1. Pure analysis. Previous signed high-response theorem 54ce156 was an infinitesimal direct tangent, and 2ff3033 located old memory through a full-hidden q freeze. This result proves that the signed high response survives an ACTUAL critical-amplitude finite q change, including the nonlinear remainder, and localises the required compensation to the remaining complement histories/initial state. No physical perturbation or integration is performed. It does not assume posterior independence or an unproved linear Taylor expansion.

## 1. Uniform nonlinear high difference product energy in physical L4

Let H be the entire union of radii >=beta with beta>=.75 (the deepest signed window used here). Use the actual common forward metric of 826822c: K=-Delta, s=.24, G=I-sK_H, M=G^-1, rate kappa_H>3.64. For two same-complement high trajectories difference d, possibly with externally prescribed additive difference forcing F, the averaged secant obeys
    (1/2) d/dt ||M^1/2 d||²
      <= -kappa_H ||M^1/2 d||²
         - (1-4s)/6 integral_0^1 ||psi_u M d||² du
         + <M d,F>.
Here psi_u is the straight segment between the two full fields with identical prescribed complement. In particular psi_1-psi_0=d. Elementary square completion in the segment parameter gives integral_0^1 ||psi_u M d||²du >= ||d M d||²/12. The retained metric quartic term really is enough to control an unweighted L4 difference:
    set U=M d, d=(I-sK)U.
    <U³,d>=integral U^4 - 3s integral U² |DU|²
             >= (1-3s)||U||_4^4.
The inequality uses EXACT physical radius-2 product Bernstein on U²: 4 integral U²|DU|²=||D(U²)||²<=4||U||_4^4. Cauchy gives ||U d||_2 >= (1-3s)||U||_4². Also ||d||_4 <= C_s ||U||_4 by a smooth bounded larger-ball multiplier for I-sK. Hence
    ||d||_4^4 <= C_s ||d M d||².
All constants uniform R; no claim that M is pointwise positive as a multiplier on real-space functions. Young and the metric energy therefore yield on each time interval [a,b]
    E_M(d(b))+kappa_H integral_a^b E_M(d)+c integral_a^b ||d||_4^4
       <= E_M(d(a))+C integral_a^b ||F||²,
E_M(d)=||M^1/2 d||². The analogous exponentially weighted L2 initial/forcing estimate follows directly. This is a true finite-secant, integrated L4 estimate; it avoids the divergent whole-union L4 embedding R^(3/4)||d|| in a naive Taylor-remainder proof.

## 2. Critical-amplitude q shift with fixed actual remaining low histories

Regular critical candidate as in 272f: S=Var(q)->0, chi=V S->infinity, normalized Z=(q-m)/sqrt(S) microscopically slow, marginal u->0 when using the earlier strict moment floors. At start time 0 take an arbitrary bounded nonnegative Lipschitz gate g(Z_0) supported on bounded normalized q values, with E g bounded below and E_g Z_0² bounded below. Here g is a fixed initial selection and no new physical measurements. Let delta=sqrt(S) Z_0=q_0initial-m. On the selected slice |delta|<=C sqrt(S). Denote the actual path psi, and define phi by prescribing q_phi(t)=q_actual(t)-delta, keeping EVERY OTHER complement coordinate Y=P_{H^c minus q} psi(t) at its ACTUAL history, using the same high Brownian increments and the same initial high state. The actual full background and counterfactual Y may be strongly correlated; no independence is asserted.

To compare high differences d=P_H(psi-phi), apply the energy from Sec.1 to the same-q pair psi-delta e0 and phi, with actual extra forcing exactly
    F = b_H(psi)-b_H(psi-delta e0)
      = -(delta/6)P_H psi²+(delta²/6)P_H psi.
Thus ||F||² <= C(delta² Q+delta^4 Z_field). With identical initial high state and actual uniform all-order moments, exponential metric stability gives uniform L2 difference bounds under the bounded gate, E_g ||d_t||²=O(S). The integrated unweighted L4 estimate now gives
    (1/T) E_g integral_0^T ||d_t||_4^4 dt <= C S,
for any positive finite interval, and analogous local or fixed-T moment bounds from its pathwise energy. The full difference includes the uniform shift delta. Therefore all weighted time-averaged quadratic/gradient moments of fields on the straight secant psi_u=phi+u(psi-phi) converge to their original actual moments as S->0; so does Q=integral psi^4, by
    |Q(psi_u)-Q(psi)| <= C ||psi_u-psi||_4 (||psi_u||_4³+||psi||_4³)
and Holder in the combined segment/time/probability space. This is critical: no uniform 2nd trajectory derivative or unproved L4 bound on the normalized tangent is used.

## 3. Exact finite secant signed return, including all nonlinear terms

Let sigma²=E_g Z_0², epsilon=sqrt(S) sigma, f=Z_0/sigma (constant in time, E_g f²=1). In the following pairing use E_g, normalized time average, and segment average when indicated. Define W=integral_0^1 psi_u² du and barpsi=integral_0^1 psi_u du. The EXACT high secant system between psi and phi is linear in their finite difference w=d/epsilon:
    dot w = ( -C - P_H M_W P_H/6 + A_a(barpsi)) w - B,
    B=f P_H W/6, C=9K_H+tau.
Let T_sec be its zero-initial retarded inverse and D_a=2af P_H K barpsi. Then q-force difference is exactly
    <f (b_q(phi)-b_q(psi))>/epsilon
        = Lambda_seg - <B-D_a,T_sec B> = M_seg,
    Lambda_seg=tau+z_seg/6,
    z_seg=< f² integral W>.
We did not replace the secant coefficients by actual-background tangent coefficients.

The 54ce156 signed proof extends literally with the extra segment variable: define adjoint chi=T_sec*(B-D_a), v=f-chi, e=M_seg-tau, x=||C^1/2 chi||, P0=integral_u ||psi_u v||², Q0=integral_u ||v Dpsi_u||². Test chi and Kchi as before, using exact
    ||v Dbarpsi||² <= integral_u ||v Dpsi_u||² = Q0
by Jensen. With d0,dK endpoint fees, the identities are
    e=P0/6+x²+d0+2a<v Dbarpsi,Dchi>,
    Q0=integral_u ||D(psi_u v)||² +6dK+6<KX,X>+12a<v Dbarpsi,DKchi>.
Consequently the same square completion yields
    (1-6a²delta_metric²) Q0 <= integral_u||D(psi_u v)||²-P0+6e,
    delta_metric²=(1-beta²)/(9+tau/beta²).
The exact product projection now takes place in Hilbert space including u:
    psi_u v = (6e/z_seg) f psi_u + xi_u,
    integral_u <xi_u,f psi_u>=0.
The product bandwidth still <=2. Covariance of the projected derivative uses G2_seg-G_seg²/z_seg. All prior product-split inequalities apply. Also source lower x² >=(9beta²+tau)(z_seg-6e)^2/Y_seg follows because
    ||f P_H W||² <= integral_u ||f P_H psi_u²||² <= Q_seg-z_seg²
by Jensen, removal of zero Fourier mode and normalized weight. This gives the identical deterministic scalar necessity used in product_linked.py, including the earlier positivity of e.

Under regular slowness, bounded initial weight g(Z_0)Z_0² is replaceable in time-averaged original actual moments by its instantaneous version g(Z_t)Z_t² (bounded Lipschitz on its support) with o(1) by actual uniform moments. Section 2 then transfers those actual moments to the segment in the limit. Thus the original weighted score/moment constraints needed by the rational certificate hold for every limit point of the segment quantities, even though the segment paths themselves are NOT stationary. The exact certificate at beta>=.75, tau>=-.234, ell=.095 rejects M_seg<=.002 with strict uniform gap. We conclude the nonlinear finite q shift on each such bounded slice obeys
    liminf E_g[Z_0 (1/T) integral_0^T (b_q(phi_t)-b_q(psi_t)) dt]/sqrt(S)
        >= .002 liminf E_g Z_0².
The limit is for a fixed positive physical window T. It does not require any new physical perturbation, uniform tangent differentiability, or conditional distribution substitution.

## 4. Required recovery-force memory when q is reset but actual other low histories remain

Now define a second comparison zeta with q history EXACTLY m (common mean), same other actual complement Y histories, same high initial state and same high noise. The difference of its prescribed q from phi is sqrt(S)(Z_t-Z_0). For each fixed T, actual normalized slowness, uniform moment estimates above and stable high secant comparison imply
    E_g (1/T) integral |b_q(zeta_t)-b_q(phi_t)|dt = o(sqrt(S)).
Here a pointwise L4 bound of the whole counterfactual high field is not needed. In detail use the Sec.1 integrated L4 estimate with actual path forcing also for zeta: delta_t=q_t-m has uniform actual fixed moments, hence all moments of integral_0^T ||zeta_t||_4^4 are bounded, and sup ||zeta_t||_2 moments are bounded by the metric. The corresponding phi bounds follow from Sec.2. Compare their high components with forcing evaluated on phi: absolute L2 source <= C |q_t-q_i| (||phi||_4²+|q_t-q_i| ||phi||). Cauchy in time and L2 difference-to-force Lipschitz estimate convert the result to a product of (integral |Z_t-Z_0|²)^1/2 and uniformly moment-bounded functions of the integrated Q_phi,Q_zeta and sup L2/unshifted q. Cauchy in probability and actual slowness then give the stated o(sqrt(S)). No derivative of posterior q-conditioned density.

Take a positive bounded slice h_+(Z_0), supported Z>=c*>0 (and away from infinity), and a negative such h_-, supported Z<=-c*. Their masses bounded below are available in the nondegenerate regular scaling candidate. In Sec.3 choose g=h_+/Z_0 on the positive support, or g=h_-/|Z_0| on the negative support. Both are nonnegative bounded Lip. The finite secant inequality simplifies to
    E[h_+ (mean b_q(phi)-mean b_q(psi))]/sqrt(S)
       >= .002 E[h_+ Z_0]+o(1)   [liminf form],
    E[h_- (mean b_q(phi)-mean b_q(psi))]/sqrt(S)
       <= -.002 E[h_- |Z_0|]+o(1) [limsup form].
For the actual force, initial-test martingale identity gives E h(Z_0) mean b_q(psi)/sqrt(S) = E h(Z_0)(Z_T-Z_0)/T ->0. Replace phi by zeta using the comparison above. Thus the actual other-complement-history reset observable
    A_T^Y = (1/T) integral_0^T b_q(zeta_t)dt
has opposite signed conditional mean bias of order sqrt(S) on the two slices, for EVERY fixed T>0 (unlike the prior whole-hidden reset which needed short T). In particular
    liminf Var(E[A_T^Y|q_initial])/S>0.
The memory is in the actual non-q complement histories and initial high state together with their correlations with the high driving history; neither q's own varying value nor a renewed direct high restoring term can explain this reset signal. This is an actual required residual memory signature, not an upper bound on it.

## 5. Controlled erasure of initial high state (additional quantitative slow-window hypothesis)

One can localise further if the genuine candidate has slow q on logarithmic windows: take a_R→infinity, length L_R=b_R-a_R→infinity with exp(-kappa_H a_R)/sqrt(S)->0 and eps_R(b_R)->0. For conventional polynomial critical clock and power S this is a natural but EXTRA hypothesis not derived from fixed-time slowness alone.

The preceding proof applies to a new phi comparison initialized at a_R from the actual high field, using the SAME initial label delta=q_initial-m. Weight replacement is uniform by eps_R(b_R), and normalized time-averaged L4 energy bounds and moment transfer are uniform over that late interval by stability. Comparing with a reset initialized already at time 0 costs O(sqrt(S) exp(-kappa_H(t-a_R))) in L2, thus O(sqrt(S)/L_R) in mean force. To check uniform force moments without R-dependent L4 embedding: apply the Sec.1 energy inequality on each unit time cell. Incoming d has uniformly bounded fixed L2 moments (stable convolution), and its integrated L4 fourth power on that cell has uniform moments controlled by the local actual forcing. In the force comparison of Sec.4, use the exponentially decaying kernel and sum future cells: for a cell j, convolution of the output Lipschitz factor is bounded by C sum_{k>=j} exp(-kappa_H(k-j)) (integral_cell k L_b²)^1/2, with all moments uniform. The normalized expectation of the forcing/input times that factor is then <= C eps_R(b_R) by Cauchy in the combined time/probability space. No growing coefficient in window length.

Now start the common-mean reset high state from a FIXED ZERO at time 0 instead of the actual high initial state, using same Y path and same innovations. Same-complement metric contraction bounds the homogeneous difference by Ce^-kappa_H t ||actual initial high||, with integrated L4 energy on each late cell of the homogeneous difference bounded by Ce^-2kappa_H t ||initial high||². The mean force error on the late window is O(e^-kappa_H a_R), hence o(sqrt(S)). All above slice inequalities therefore hold for this late reset observable which is a function ONLY of the actual non-q low histories Y and fresh high Brownian innovations, with deterministic high initial state. High Brownian innovations are independent of the initial q BEFORE conditioning, but their joint correlations with the endogenous Y cannot be removed. Thus under the extra slow-window hypothesis the initial q label must survive at critical amplitude through the remaining low histories (possibly through their correlations with these innovations), even after eliminating all actual initial high state memory. If these remaining histories had no such label-dependent response at amplitude sqrt(S), a true critical candidate would be impossible. This is a sharper target; no such upper has yet been proved.

## 6. Decision

The original deepest-window positive direct high restoring result now holds for exact finite critical-amplitude secants and does not rely on differentiating a thermodynamic limit. The needed old-state compensation has been isolated to actual non-q complement histories (plus, for short windows, residual initial high state). The conditional/global upper on that low-history memory and true criticality/exponents remain open. Gate D not passed. No simulation, integration, new physical acquisition, confirmation or collaborator action.
