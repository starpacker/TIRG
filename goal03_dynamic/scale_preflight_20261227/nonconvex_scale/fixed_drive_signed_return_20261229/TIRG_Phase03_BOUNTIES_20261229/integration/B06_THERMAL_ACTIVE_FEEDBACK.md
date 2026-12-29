# B06 negative-mass recovery: exact thermal variance and active conditional-score response

This is a concrete route to the currently requested actual B0 versus Lambda cancellation. It exploits one special M1 structure: the active gradient-square force is exactly invariant under a uniform field-coordinate shift. It uses the true active stationary law and its adjoint generator, not a passive conditional substitute.

Let the original physical scaled stochastic generator be L=b·∇ + V^-1 Δ, V=R³, b=-∇U+a Bfield, Bfield=Pi |Dpsi|², a=9(.02)sqrt3 fixed positive drive, U actual conservative potential at the same original tau. The opposite sign is not used for this calculation. Let rho be the true smooth stationary density, v=b-V^-1 ∇log rho the true stationary current velocity, div(rho v)=0. The actual adjoint time-reversed generator L*=b*·∇+V^-1Δ, b*=2V^-1∇log rho-b. Write q zero mode. Its potential derivative is

U_q = tau q + q³/18 + J,   J=q A/6+C/18,
A=∫eta², C=∫eta³, eta=psi-q.

## 1. Exact stationary relative q-score Poisson equation

Let f_q=-partial_q log rho be the full negative q score. Since Bfield is uniform-shift invariant, partial_q b=-∇U_q with no direct active derivative. Differentiating the true stationary equation gives

L^dagger(rho f_q)=-div(rho partial_q b)=div(rho ∇U_q),
L* f_q=Δ U_q+∇log rho·∇U_q.

Define the normalized relative negative score R_q=f_q/V-U_q, up to an irrelevant additive constant. This is minus the q derivative of log(rho / passive Gibbs at same tau), divided by V, without assuming closeness to that passive law. Subtracting the equation for U_q yields the exact identity

**L* R_q = v·∇U_q.**                                     (1)

Indeed V b*·∇U_q=2∇log rho·∇U_q-V b·∇U_q, giving V^-1 times the differential equation difference. The source is mean zero by true stationary current solenoidality. The gradient entering the source is explicit:

∇U_q = tau e_0 + Pi psi²/6.

This equation is actual even for negative mass and fixed nonzero drive. Finite-box localization/score regularity as the worker's directional Fisher derivative argument justify its weak version; a uniform inverse estimate is not inferred. Centering R_q is harmless. At a passive reversible reference v=0, R_q=0 up to constant, but that cannot be asserted for original active drive.

If a true Hodge split v=delta_rho M+r is available in physical scaled coordinates, the source v·∇U_q=-rho^-1 div(rho M∇U_q)+r·∇U_q. By the stationary energy identity, assuming the pairings integrable,

V^-1 E|∇R_q|² = -E[R_q v·∇U_q]
              = -E[∇R_q·M∇U_q] - E[R_q r·∇U_q].           (2)

This is a reached signed score-control problem. Under the engineering-to-physical field/time conversion psi=X/sqrt R, s=R² t_eng, the primitive scales M_phys=R^-3 M_eng=V^-1 M_eng, not as v itself: derivative in psi contributes sqrt R. Existing bounded selected-row/physical Hodge estimates therefore can meaningfully enter (2) if the full relevant source and true projected residual are matched. Do not replace M by its trial and discard r, or assume a full spectral gap near critical.

## 2. Exact conditional thermal/active cancellation formula for B0

Denote bar F(q)=E[F|q], bar R(q)=E[R_q|q]. In previous B06 notation, F=a(G-EG)-q(A-EA)/6-C/18, G=∫|Deta|². For actual conditioning on q,

F-bar F = a(G-E[G|q])-(J-E[J|q]).
The true hidden conditional negative q score h_q=f_q-f_m with f_m=-partial_q log rho_q satisfies
h_q=V [J-E[J|q] + R_q-bar R(q)].

Insert this into the actual identity B0=N_shape-E[(F-bar F)h_q] derived in B06_B0_CONDITIONAL_SCORE_SPLIT.md, N_shape=(I_m-1/S)/V, I_m=E f_m². The result is

**B0 = N_shape + V E Var(J|q) - a V E Cov(G,J|q) - V E Cov(F,R_q|q).**       (3)

This is exactly the actual nonlinear feedback, rather than a fitted effective mass:
- thermal conditional variance V E Var(J|q), positive, may supply real critical cancellation even at passive a=0;
- active signed thermal-gradient cross term, with the actual physical sign and coefficient a;
- true active stationary relative-score correction, governed by (1);
- marginal nonGaussian Fisher shape.

It explains why a small active coefficient is not by itself a proof that B0 is small, and why simply bounding total radial force variance is too crude. It also identifies the correct mechanism for actual B02-style conditional directions: price the signed combination of these specific conditional covariances on the same original hidden field, not independent Gibbs shells or unrelated mean estimates. The two variances/covariances with G,J,F may have real cancellation; retaining it matters.

At a true passive Gibbs reference R_q=0, a=0 and B0=N_shape+V E Var(J|q), a standard conditional thermal reduction. For the actual active law neither of the two active corrections in (3) is known negligible. The true fixed-drive R3 density comparison gives finite B0 bounds from the actual variance, but does not quantify these separate terms at large R or negative tau.

## 3. A conditional criterion to exclude conventional susceptibility divergence

If Lambda has the worker's uniform positive lower, VS→infinity with subpower standardized marginal Fisher / (VS) so N_shape→0, and the total three signed physical terms of (3) are uniformly below Lambda by a positive margin, that conventional family is excluded. A putative critical family requires their combined limit to fill Lambda. This gives B06 a concrete target using actual conditional thermal variance, active flow response and signed high/low corrections. It does not assert that the required margin holds. The original second-moment xi can also grow from a cusp with no critical susceptibility, so the independent physical clock/low-mode family remains required.

No new acquisition, passive replacement, external field change or Gate D pass.
