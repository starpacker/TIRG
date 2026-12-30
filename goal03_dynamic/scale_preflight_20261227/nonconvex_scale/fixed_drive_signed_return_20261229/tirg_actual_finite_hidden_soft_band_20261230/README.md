# First gate: whole-hidden finite-time posterior concentration, and signed direct response on a genuine soft band

2026-12-30. Original full active stationary M1, zero external field, fixed physical drive. Pure analysis. Two extensions of feb07e5 and 54ce156. We remove the previous artificial conflict between fixing a small observed soft rank and proving high posterior concentration **at finite physical time**, without assuming long-time contraction of the critical hidden modes. Separately the signed direct high-response inequality now covers the entire sufficiently soft deterministic Fourier test band, not only q. The remote initial-state/low-history mixture remains the critical problem.

## 1. Finite-time common metric for ANY responding subset, including uncontracted infrared modes

The metric calculation of 826822c holds for every K-invariant subset H of the original ball with 0<=K_H<=1. In particular H may contain ALL modes except q, or all except any fixed finite number of soft coordinates S. For s=.24, G=I-sK_H, M=G^-1, original actual Jacobian A, the exact same square completion yields
    <G v,A_H* v> <= -<G v,(9K+tau-(6a²/s)K G)v>
                     -(1-4s)||psi v||²/6.
Since 9-6a²/s>0 and tau>=-.234, the spectral expression is >=-.234, including zero kinetic energy. Thus
    <M w,A_H w> <= .234 ||M^1/2 w||² -(1-4s)||psi M w||²/6,
    ||U(t,u)||<= (1-s)^(-1/2) exp(.234(t-u)).
This is a uniform finite-time growth bound, independent of R, actual background and rank, not a decay/contraction assertion for infrared H. Exact nonlinear same-complement finite secants obey the same metric inequality by averaging. The high path as a deterministic map of a prescribed continuous low history L and arbitrary continuous high Brownian path is global on compact times: subtract its additive high noise to obtain a deterministic nonautonomous ODE; compare with zero high variable, whose forcing is bounded on compact times, and use the above metric growth. For Cameron-Martin perturbation h in high innovation time L2 with unchanged L and initial condition,
    sup_{[0,T]} ||x(U+h)-x(U)|| <= C_T sqrt(q0)||h||_L2,
where q0=2/V, C_T can grow exponentially in T, but is uniform R and rank. The same is true for an endpoint or time-L2 path norm on fixed T.

## 2. Actual posterior all-order moment lemma from relative Gaussian score

Let r=rank(S) observed low subspace, with real Fourier basis, H its entire complement; condition on actual initial full state and past, and actual recent continuous S history. Use exactly the high innovation coordinates and true low-noise likelihood of feb07e5, NOT a clamped posterior substitute. Its weak Gaussian-relative score, in Cameron-Martin time coordinates, is the adapted actual adjoint
    J(t)=integral_t^T U(s,t)* (P_S Db(psi_s) P_H)* dW_S(s).
The integrand is adapted for each fixed t (U evolves forward). The only observation cross operator satisfies
    ||P_S Db P_H||_HS² <= C r (Q+G_field+G2)
by testing the normalized real Fourier basis; here Q=integral psi⁴, G_field=integral |Dpsi|², G2=integral (Delta psi)². All actual fixed moments of this RHS divided by r are bounded, since K<=1 and the actual global Q estimates. Use the finite-time metric growth bound rather than the stable-high infinite-past bound. For each fixed p>=2, Hilbert-space BDG + Minkowski give
    [||J(t)||]_p <= C_{p,T} sqrt(r),
    [||J||_time L2]_p <= C_{p,T} sqrt(r).
This proves an all-order moment bound on the ACTUAL conditional Gaussian relative score, even with H including the possible infrared modes. There is no use of a martingale inequality after conditioning on S. As in feb07e5 weak posterior differentiation follows first at finite cutoff/cylinder directions and then via localization and closability; all displayed actual score moments are finite. No artificial reference conditional high noise independence is claimed.

A useful general Gaussian posterior lemma strengthens the earlier entropy-only second moment bound. For Gaussian gamma (finite dimensional first, then Gaussian cylinder/OU exhaustion), density p relative to gamma with weak log-score j and Lipschitz scalar F with Cameron-Martin Lipschitz constant L, let a=gamma F. Standard Gaussian OU resolvent g=int_0^infty(P_t F-a)dt satisfies -L_G g=F-a and ||Dg||<=L by the explicit OU gradient contraction. For p>=2 use Gaussian integration by parts under posterior pi with H(x)=(F-a)|F-a|^(p-2) (smooth/truncated approximation):
    E_pi |F-a|^p = E_pi [DH dot Dg]+E_pi[H j dot Dg]
                 <= (p-1)L² E_pi|F-a|^(p-2)
                    +L E_pi[|F-a|^(p-1)||j||].
Holder and Young give
    ||F-a||_{L^p(pi)} <= C_p L(1+||j||_{L^p(pi)}).
This is not a log-concavity claim; it requires only the actual relative score moment. Approximation by cylinder functions and weak gradients gives the same bound on Wiener Gaussian space. One can use increasing bounded cutoffs of the moment test to justify the estimate before assuming the left moment. Reference Gaussian centering can be replaced by posterior centering by conditional Jensen.

For a 1-Lipschitz scalar of the high endpoint or fixed recent sup/time-L2 path norm, allowed to depend on the observed S history and initial state, its reference innovation Lipschitz constant is C_T sqrt(q0). Consequently the ACTUAL posterior satisfies for every fixed p>=2
    [F-E(F|S history,initial state,past)]_p <= C_{p,T} sqrt(q0)(1+sqrt r).
In particular for S just q (r=1), the entire remaining field, including all potentially critical modes, has true conditional Lipschitz concentration O_p(sqrt(q0)) over any fixed physical interval GIVEN the initial full state and past. This did not require the whole hidden block to contract. It is quantitatively different from the earlier high-union result with r proportional to V: that could forget initial conditions but had large rank. Here the constants may grow with the chosen T and there is **no** step replacing the initial-state conditioning by infinite-past posterior concentration. Do not conflate these.

## 3. True conditional force variance with prescribed initial state

For each normalized real Fourier coordinate e_j, scalar b_j=<e_j,b(psi)> has gradient
    Db_j=-(9 kappa_j²+tau)e_j-P(psi² e_j)/6-2a P div(e_j Dpsi).
On the convex spatial L4 ball ||psi||_4<=M its physical L2 Lipschitz constant is <=C(1+M²) uniformly across Fourier coordinates and R, by ||e_j||_infty,||De_j||_infty<=sqrt2 and K<=1. Extend b_j from each ball by an ordinary scalar Lipschitz extension in the full L2 field; no projection onto the ball is needed. To avoid fixing a growing cutoff and losing powers, use two conditional posterior replicas whose individual full laws equal the actual joint law, and a dyadic partition of max(||psi_y||_4,||psi_z||_4). On event level m, both force values equal the extension from ball 2^m. For fixed p>1, Holder with the strengthened previous O_p moment bound gives
    E |b_j(y)-b_j(z)|² 1_level_m
      <= C_{p,T} q0(1+r)(1+2^(4m)) P(level_m)^(1-1/p).
Actual all-order L4 norm moments imply arbitrary power dyadic tail; sum finite uniformly. Hence
    E Var(b_j | actual S history over fixed T,initial full state,past)
       <= C_T q0(1+r).
For fixed r including the original single observed q this is O(1/V), without shell rank restrictions. The same dyadic argument gives higher fixed moments of conditional force fluctuations. The initial-state mixture is still outstanding. For the finite-time q-path shift l=theta e0 when H contains ALL nonzero modes, its tangent uses the finite-time metric and uniform actual source moments, and the scalar score control u_l=dot theta-Db_q(l+w) has uniform L2 moment at fixed T. Thus E S_l²/V<=C_T for this q-only shift. The exact feedback identity of feb07e5 holds in this projection as well, with bounded posterior D and score cost, but its full-nonzero direct restoring margin has not been proved. A large initial-state-dependent slow component cannot be dropped. This result controls fresh hidden fluctuations and makes the missing slow initial-state/trajectory contribution explicit.

## 4. Direct fully coupled high response for a SOFT Fourier band, not just the uniform coordinate

Return now to the stable high union H of radii >= beta>=.75, original mass tau>=-.234. Choose any normalized real Fourier mode e in the complement with physical radius kappa<=.002 (fixed deterministic coordinate), l=f e on the actual regular slow candidate of 272f, normalized bounded modulation f of q, or simply f=1 for the later marginal trace identity. Translation and inversion symmetry in the weighted law give E_f integral psi² e²=z; E_f integral |Dpsi|² e²=G_field; the cross term E integral l Dpsi dot Dl=0. A=-C-psi²/6+A_a. The exact high input/output are
    B_in=-P_H A l=P_H(psi² l/6 - 2a Dpsi dot Dl),
    B_out=-P_H A* l=P_H(psi² l/6+2a div(l Dpsi)).
Let B_dir=<B_out,T_full B_in>, Lambda_l=tau+9kappa²+z/6, chi=T_full* B_out, v=l-chi, X=C^1/2 chi, x=||X||. EXACTLY as for q,
    -partial_t chi+Cchi=P_H psi² v/6-A_a* v.
Define e0=<l psi²,v>/6 and M_l=Lambda_l-B_dir. Then
    M_l=tau+9kappa²+e0+2a<chi,Dpsi dot Dl>.
The extra soft input term is controlled uniformly below.

The basic adjoint energy is e0=P0/6+x²+d0+2a<vDpsi,Dchi>, P0=||psi v||². Testing Kchi, use Kchi=kappa² l-Kv; this gives the derivative energy of 826822c plus -6kappa² e0 in its Q0 expression. Thus
    (1-6a²delta²)Q0 <= ||D(psi v)||²-P0+6(1-kappa²)e0.
As in 826822c its simple radius-2 Young bound first proves e0>0 (replace coefficient of e0 by 1-kappa², positive); therefore drop the favorable -6kappa²e0.

Now repeat the exact projection of 54ce156:
    psi v=alpha psi l+xi, alpha=6e0/z, r0²=||xi||²=P0-36e0²/z,
    <xi,psi l>=0.
Deterministic Fourier mode, spatial translation invariant weighted law, and IBP give
    ||D(psi l)||²=G_field+kappa² z,
    ||K(psi l)||²<=G2+6kappa² G_field+kappa^4 z,
    sigma²:=||K(psi l)||²-||D(psi l)||^4/z
             <=G2-G_field²/z+4kappa² G_field.
The mixed products Kpsi Dpsi, psi Dpsi have zero weighted spatial expectation by stationarity under spatial translation and IBP; the remaining gradient direction squared is bounded by kappa² G_field. Thus the same complete product inequality gives
    Q0*(1-6a²delta²) <= 6e0-alpha²(z-G_field-kappa²z-sigma²/eta)+(3+eta)r0².
Meanwhile P_H l=0 and ||P_H(psi² l)||²<=Y by actual weighted spatial translation, so x² >= (9beta²+tau)(z-6e0)²/Y when z-6e0>=0. The linked rational certificate of 54ce156 applies with the sole changed Rlo bound:
    Rlo=(1-kmax²)zlo-G2cap/eta
          -max_{g_floor<=G_field<=Gcap}[(1+4kmax²/eta)G_field-G_field²/(eta zhi)],
kmax=.002. The maximizer is clipped (eta+4kmax²)zhi/2. soft.py replays all 7400 Fraction boxes, actual tau>=-.234, ell=.095, and rejects e0+tau<=.002 with strict verified contradiction gaps >.002893 for beta=.75 and >.074774 for beta=.8. No fitting of a soft direction or wavevector.

For the last term in M_l, ||B_out|| <= sqrt(Y)/6+2a(sqrt(G2)+kmax sqrt(G_field)) <1.73, with the same z,Q,G2 actual caps. The common metric high rate for beta=.75 is >3.64; normalized Euclidean semigroup prefactor <1.148, so ||chi||<.55 in the same space-time-law norm. Also ||Dpsi dot Dl||<=kappa sqrt(G_field) by translation invariance and ||De||²=kappa². Thus |2a<chi,Dpsi dot Dl>|<.25*kappa<=.0005 (strict exact decimal bounds with a<.312, sqrt G_field<.726 and ||chi||<.55). Combining with favorable 9kappa² shows **M_l>.0015 for every such soft Fourier mode** in the regular weighted-slice limit, all active high recurrences included.

## 5. Trace consequence for a regular genuinely soft critical band

Take f=1. Spatial translation invariance of the actual background and commuting Fourier cutoff makes the averaged same-complement direct response operator commute with translations. Its quadratic form therefore has no cross terms between distinct real Fourier pairs; within each sine/cosine pair its symmetric part is scalar. Consequently the direct quadratic restoring inequality holds averaged for any deterministic normalized combination in the soft band (not for arbitrary state-dependent directions).

Now condition on the actual finite-dimensional soft vector X=P_S psi with r rank, all mode radii<=kmax. The exact low path shift argument of feb07e5 works for each coordinate: shift that coordinate at the endpoint with a fixed deterministic ramp/hold, all other complement histories held in the direct derivative, respond in H>=.75, and let S_obs,j denote its actual low conditional log-likelihood score. Uniform high forgetting and the uniform source/output bounds above let one fixed long hold give direct restoring >.001 per mode eventually in the regular limit. Define g_S(X)=E[b_S|X]. Stationary marginal continuity (allow its circulating current) gives
    sum_j E partial_j g_j= - I_X/V = - U_S.
The weak path score identity for all j gives
    sum_j E Cov(b_j,S_obs,j|X) = -U_S - sum_j E <e_j,Db v_j>
                              >= .001 r - U_S.
Hence any regular genuinely soft critical band with U_S/r->0 needs average endogenous history covariance >=.001 per soft direction, not only a hidden cancellation in q. This condition does not control its sign upper; beta<.75 modes and truly endogenous low histories can still supply it. We do not infer the joint Fisher condition from variance of one mode.

## 6. Status

Two scope improvements: whole-hidden finite-time posterior force concentration with fixed observed soft rank GIVEN initial full state, and signed full high direct restoring across a deterministic soft Fourier band. Neither removes the old slow initial-state mixture or establishes positivity of the actual total conditional restoring. Actual criticality/no-go and independent critical dynamics/information exponents remain open. Gate D not passed. No integration, no confirmation opening, no collaborators.
