# Actual fixed-drive curl certificate: a soft-labeled UV current direction and its high-only-orthogonal part

**Independent analytic Gate D subcriterion, conditional on true critical scaling for exponent claims, not a Gate D PASS.** Original physical fixed-drive M1, zero field, sharp Fourier Galerkin cutoff unchanged. No new physical integrations, confirmation access or collaborators. This gives a strict actual finite-R path entropy-production direction and a conditional critical lower that is not the total UV entropy-production floor. It also explicitly separates the part orthogonal to every high-only current, so no conclusion about singular background subtraction is hidden in an assumption.

## 1. Exact actual curl; no weak-drive expansion or stationary density approximation

Use real orthonormal retained Fourier coordinates, spatially normalized inner product, K=-Delta with eigenvalues |p/R|²<=1, V=R³ (constant physical volume conversion immaterial), noise q0=2/V, a=.18 sqrt(3), tau>=-.234. Actual stationary drift b=-9K psi-tau psi-P psi³/18+a P |Dpsi|². Its stationary density rho is positive and smooth in each finite box and score s=grad log rho. Actual stationary current velocity j=b-s/V, and full EPR rate SigmaDot=V E||j||² for the specified original all-even physical reversal. The density Hessian in Dj is symmetric, so the exact antisymmetric derivative equals the bare active curl:
(Db-Db^*)_ij
=2a <Dpsi,e_i D e_j-e_j D e_i>
=-2a (kappa_i²-kappa_j²) <psi,e_i e_j>.
The passive quartic derivative is symmetric even with Galerkin projection. Here actual a is fixed, no small-g limit.

Choose the normalized real soft mode e=sqrt(2) cos(x_1/R) in physical coordinates (equivalently integer Fourier index (1,0,0)), with physical kappa=1/R, and the retained high annulus P_H={1/4<=|p/R|<=3/4}. Define deterministic skew operator
T=P_H [K,M_e] P_H, T_ij=(kappa_i²-kappa_j²)<e,e_i e_j>.
M_e is multiplication by e. Let lambda_e=||T||_HS². By translation covariance of the Fourier mask and K, the quadratic form on test fields e induced by the Hilbert-Schmidt inner product of T_e is a Fourier multiplier (including equality of sine/cosine eigenvalues). Thus for every full field psi, not just in expectation,
sum_ij T_ij (Db-Db^*)_ij = -2a lambda_e psi_e, psi_e=<psi,e>.
Indeed the left quadratic pairing with the curl is exactly -2a <T_e,T_psi>_HS. Orthogonality across Fourier modes and invariance under translations prove the equality; evaluating psi=e fixes the coefficient. The real HS norm can be computed in the unitarily complexified Fourier basis.

There is a quantitative deterministic geometric lower:
||T||_op<=sqrt(2)(2 kappa+kappa²), thus ||T||_op²<=9 kappa² for R>=100.
For integer p with p_x/R in [.3,.6], p_y/R,p_z/R in [-.15,.15], both p and p+(1,0,0) belong to the high annulus for R>=100. There are at least (.29R)^3 such p. The corresponding complex Fourier matrix entry has modulus (2 p_x/R * kappa+kappa²)/sqrt(2)>=.6 kappa/sqrt(2). Thus
**lambda_e >= .18*.29³ V kappa² > .0043 V kappa²**.
No assumptions about the field spectrum or independence of Fourier modes.

## 2. Actual current projection and its scaling condition

For any bounded differentiable scalar phi of actual complete state, stationarity density integration by parts in the high coordinates and skewness give the exact curl-work row
E<j_H, T(grad_H phi+phi s_H)> = a lambda_e E[phi psi_e].
Proof: sum_ij T_ij partial_j j_i is one half of the contracted curl, and integration by parts with phi rho gives -E<j,T(grad phi+phi s)>. No substitution of marginal drift for full current or neglect of hidden variables. Boundary terms are justified by actual smooth positive stationary law and its archived moment/score bounds; use cutoff approximations.

Let S_e=E psi_e²>0 (mean zero by translation), Z=psi_e/sqrt(S_e), chi_e=V S_e. Take phi=tanh Z, bounded and odd. It has mean zero by half-wave translation. Since e is excluded from P_H, grad_H phi=0. The actual L²(pi) projection onto w_phi=phi T s_H has EPR rate
J_phi = V (E<j_H,w_phi>)²/E||w_phi||² <= SigmaDot.
The numerator is exactly a lambda_e E[phi psi_e] and strictly positive at every finite box in the stated scope.

For explicit asymptotic constants use the actual stationary moment bounds E Q<8.125², EG<.526 and z=E||psi||²<=8.125 and the archived directional path score (e.g. 272f6906 unweighted). For each normalized real Fourier direction, linear ramp theta=t on physical time [0,1] gives
E s_i²/V <= .5(1+Lambda_i+B_i/3),
Lambda_i=9 kappa_i²+tau+z/6,
B_i<= (9 kappa_i²+tau)²+(9 kappa_i²+tau) z/3+EQ/36+(4a²/3) kappa_i² EG.
With |9 kappa_i²+tau|<=9 these upper bounds give E s_i²/V<25; eventually rank(P)/V<4.189 from the actual geometric moments. Hence E||s_H||²<105 V², with no Gaussian approximation. Thus E||w_phi||²<=945 V² kappa² and
**J_phi >= 10^(-9) V kappa² [E(phi psi_e)]².**
The stated numerical constant is rounded DOWN from a²(.0043)²/945 > 1.9*10^-9.

On a proposed true regular critical family with nondegenerate standardized soft-mode law in a fixed positive-probability bounded interval away from zero, E[Z tanh Z]>=c_s>0. Consequently
**J_phi >= c  chi_e / R².**
If additionally actual L/xi is bounded above/below, chi_e=R^(2-eta_stat+o(1)) and true physical critical time T_corr=R^(z+o(1)), then the projected EPR in one correlation box over a correlation time satisfies
T_corr J_phi >= c R^(z-eta_stat+o(1)).
This is a scale-selected, soft-labeled actual nonconservative current projection. For independent UV variables completely decoupled from the soft coordinate, all high current and high score factors independent of phi, and E phi=0 would make this projection exactly zero. The actual exact curl row proves nontrivial coupling, not a standalone hidden motor contribution. Also the unweighted same T curl-work expectation is exactly zero, since E psi_e=0. The result is not the total EPR density floor or a difference between two different physical protocols.

However, a soft-labeled projection may contain high-only current correlated with the soft coordinate under the stationary law. This lower alone cannot be identified with the analytic-background-subtracted S_corr^sing of the entire physical EPR. The next section isolates the genuine non-high-only part.

## 3. Exact orthogonality to every high-only current, with a finite-size residual lower

Let H denote the complete instantaneous high annulus state P_H psi, let p(H)=E[phi|H] and phi_perp=phi-p(H). Set
w_perp=T[grad_H phi_perp+phi_perp s_H].
By differentiating the identity integral phi_perp rho d(other modes)=0 in H, we have
**E[w_perp|H]=0.**
Thus w_perp is orthogonal in L²(pi) to EVERY measurable high-only vector (not only independent UV systems). Its projected contribution J_perp=V(E<j_H,w_perp>)²/E||w_perp||² is a lower on the EPR in j_H-E[j_H|H], not on a high-only marginal current. The true curl-work identity gives
E<j_H,w_perp>=a lambda_e D_e,
D_e=E Cov(phi,psi_e|H).
D_e is nonnegative (conditional scalar monotone covariance inequality) and strictly positive because phi=tanh(psi_e/sqrt S_e) is strictly increasing and the finite-R elliptic conditional law has nonzero variance.

For the denominator note grad_H p=E[phi(s_H-E[s_H|H])|H] with ||phi||_infty<=1. Conditional Cauchy yields E||grad_H p||²<=E||s_H||². Also |phi_perp|<=2. Hence E||w_perp||²<=10||T||_op² E||s_H||²<=9450 V² kappa². The exact projection bound is
**J_perp >= 10^(-10) V kappa² D_e².**
Conditional score identity can be justified weakly by integrating the smooth actual joint density; the score bound controls the weak derivative and the density integration by parts. This is a strict finite-R direction orthogonal to all high-only functions.

There is even an unconditional quantitative residual lower without critical shape regularity. The full actual soft directional score s_e obeys E[s_e|H]=0 and E[(phi-p(H))s_e]=-E sech²(Z)/sqrt(S_e) by integration by parts. Since E Z²=1, at least 3/4 of its probability has |Z|<=2, and cosh 2<4 gives E sech² Z>=3/64>.04. Thus
E Var(phi|H) >= (.04)²/(25 V S_e)
by conditional-averaged Cauchy. For any pair z,z' and 1-Lipschitz monotone tanh, (tanh z-tanh z')(z-z') >= (tanh z-tanh z')². Apply two conditional independent replicas to the covariance identity to get
D_e>=sqrt(S_e) E Var(phi|H) >= .000064/(V sqrt(S_e)).
Combining,
**J_perp >= 10^(-19) kappa²/chi_e > 0** eventually in the certified mass/size scope. The constant is rounded down (10^-10*(.000064)^2=4.096*10^-19). This is an actual fixed-drive nonzero direction with high-only work removed, not a weak bare-current coefficient. Its unconditional exponent bound is not enough for Gate D.

If one could prove actual D_e>=c sqrt(S_e), the genuinely high-only-orthogonal projection receives the same lower as section 2, T_corr J_perp>=c R^(z-eta_stat+o(1)). That residual conditional correlation is NOT assumed. Indeed this relates directly to the earlier hidden-state memory obstacle. Exact decomposition
E[phi psi_e]= D_e + E[p(H) E(psi_e|H)]
gives a useful alternative: on a regular critical family with E[phi psi_e]>=c_s sqrt(S_e), either D_e>=c_s sqrt(S_e)/2 (genuine soft-dependent non-high-only EPR projection as above), or the true high annulus alone encodes a macroscopic fraction of the critical soft amplitude:
Var(E[psi_e|H])>=c_s² S_e/4.
The last follows by Cauchy since p(H) has mean zero and |p|<=1. No prediction from high rank counts, no conditional independence or assumed high-mode variance law. This is a physically interpretable dichotomy; either actual residual coupling gives a singular EPR direction under independently proved true critical scaling, or high-mode instantaneous state retains critical amplitude which must be included in the original low feedback proof.

## Verdict

Actual finite fixed-drive soft-labeled curl-work projection and high-only-orthogonal current nonzero strict lower are proved (eventual certified R, all fixed hard mass parameters tau>=-.234, no acquisitions). A conditional exponent bound is given, not a measured exponent. Original zero-field fixed-drive actual criticality, true physical z, conditional residual scale, true camera information exponent difference/Jp, and total background-subtracted EPR singular part remain unproved. The original finite R3 A<B conditional result is unchanged; no Gate D PASS. The core first-gate next target remains the actual hidden-composite / low gradient response and real critical existence/no-go, rather than substituting this EPR-direction result for criticality.
