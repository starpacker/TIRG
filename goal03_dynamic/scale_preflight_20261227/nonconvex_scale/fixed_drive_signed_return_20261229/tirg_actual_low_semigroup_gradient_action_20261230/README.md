# Actual low-sector localization of hidden critical memory via the full stationary backward semigroup

**New analytic result, not a Gate D PASS.** Original fixed physical active drive, zero field, same spectral truncation, same physical clock. No added integrations, no confirmation or collaborator use. Inputs: common metric 826822c, actual weighted restoring floor 272f6906, true hidden-slow-source criterion 6ec3b98. The goal is to replace the unidentified low-history feedback by an exact quantitative actual low-sector gradient action, without imposing conditional Gibbs or Gaussian fields.

## 1. Remove the observed-rank penalty from scalar fresh-innovation variance

Write X=psi for the complete finite R actual physical state, K=-Delta (0<=K<=1), noise q0=2/V per normalized real coordinate, L the stationary diffusion generator. Original common metric Gm=I-sK, s=.24, M=Gm^-1 gives the deterministic forward variational propagator bound on the **entire** state, including zero and arbitrarily soft modes:
||U(t,u)||_op <= (1-s)^(-1/2) exp(t0(t-u)), t0=.234.
It holds along actual backgrounds, and for nonlinear same-noise secants as proved in 826822c. It is a growth bound, not a uniform whole-system contraction.

For an actual scalar endpoint F(X_T) define its deterministic state gradient, and assume the archived actual stationarity gives E||grad F||²<=C_F uniformly in R. At fixed full initial state X0, the subsequent **complete** Brownian noise is independent standard Wiener measure. The Cameron-Martin derivative, as a function on that complete Wiener space, satisfies
D_u F(X_T)=sqrt(q0) U(T,u)^* grad F(X_T).
The ordinary Gaussian variance inequality conditional on X0, and then averaging the actual initial distribution, yield
E Var(F(X_T)|X0)
 <= q0/(1-s) C_F (exp(2t0 T)-1)/(2t0).
It is not necessary to control the relative Fisher trace of high innovations conditioned on the observed path. For ANY further actual observation sigma-field G containing the full initial state, the law of total variance gives
**E Var(F(X_T)|G) <= q0 C_F exp(2 t0 T)/(2t0(1-s)).**
For T<=1 this is O(q0 T). In particular G may contain the entire actual low history with extensive rank ~V (or indeed any extra observed path); the scalar estimate has no rank factor. No assertion of a conditional covariance OPERATOR in arbitrary path-dependent directions is made.

This applies to the original actual q-force, each deterministic normalized real Fourier modal force, eta² / eta³ / gradient-energy spatial averages, and actual zero-mode-subtracted force H from 6ec3b98. For example eta=psi-q and bounded deterministic m=Eq,
grad H=P_{q-perp}[-m eta/3-eta²/6+2a K eta],
so ||grad H||² is bounded in expectation by actual uniform E Q, E Z, E G2. All fixed higher moments of this gradient are also bounded from the archived global Q moments and K<=1. For the fixed modal forces use |e_j|<=sqrt(2), |D e_j|<=sqrt(2), as in 015f62c. The same argument using Gaussian Lp Sobolev inequalities gives actual Lp centered scalar bounds C_p sqrt(q0) exp(t0 T) (and sqrt(q0 T) on short windows), since stationarity gives the appropriate gradient Lp moment. Conditioning on a larger sigma-field costs at most a factor 2 in Lp by conditional Jensen. These are average actual posterior bounds, not a bound at every atypical history or selection of a path-dependent scalar direction. Justification at finite R: additive-noise polynomial diffusion with archived moment bounds and common variational growth; localization and differentiation of the flow followed by integrability justify the Gaussian gradient inequality.

For the actual time average Fbar=int_0^1 f(u) F(X_{Tu})du with f nonnegative, integral 1, the same bound follows by conditional Minkowski (or applying the full-path derivative). In particular any T_R=c log R on a regular critical candidate with chi=V S=R^(b+o(1)), b>0, has
||Fbar-E[Fbar|G]||_2/sqrt(S) <= C exp(.234 T_R)/sqrt(chi)=o(1)
whenever c < b/.468. Combining with 6ec3b98 and microscopic slowness on this log window gives for F=H
Var(E[Hbar|X0]) >= (c_*/2) S eventually,
and likewise for any larger G containing X0. This locates the required singular source in the actual predictable old state rather than any scalar fluctuations newly generated in the interval by fresh noises, even if the whole extensive complement is observed. It does NOT remove the actual dependence of the posterior mean on X0. This closes the previous *rank penalty* for scalar posterior fluctuation, not the old-history mixture.

## 2. Full genuine backward-semigroup gradient equation

Now do not condition on or prescribe any history. Let P_t be the actual full Markov semigroup of the original physical finite-R continuous M1 and pi the actual stationary measure. For a smooth square-integrable scalar observable F put u_t=P_t(F-EF), g_t=grad u_t. Since the noise is additive,
partial_t g_t=L g_t+Db(psi)^* g_t.
This follows by differentiating the full backward equation (the Hessian product is exactly Db^* grad u). It is an equation for the deterministic function of the full initial state, evaluated under the actual invariant law. No passive or frozen high generator replaces L.

Stationarity and the scalar carré du champ identity give the exact nonreversible variance budget
d/dt E u_t² = -q0 E||g_t||²,
Var(F)-Var(P_T F) = q0 int_0^T E||g_t||² dt.
At each original finite R the confining nondegenerate finite-dimensional diffusion is ergodic, so P_TF tends in stationary L² to EF. In detail, the archived confining quartic Lyapunov, elliptic irreducibility and transition regularity give convergence for bounded functions; approximation of F in stationary L² and Markov L² contraction extend it. No uniform-in-R mixing rate is inferred. Thus
**Var(F)/q0 = int_0^infinity E||grad P_t F||² dt.**
This is useful for the critical problem because Var(H)>=c_* S by 6ec3b98, so the required true response gradient action is at least c_* chi/2 (chi=V S). It is not an EPR equality.

## 3. Localize this gradient action to the actual remaining low band

Take Hband all Fourier modes with physical kappa>=beta=.19, Lband its complement. Write v=P_Hband g_t, l=P_Lband g_t. All norms and K are physical, spatially normalized. Db is the original full drift derivative, on any Fourier subset the high block A_H=-9K-tau-P_H psi² P_H/6+2a P_H Dpsi dot D. The pointwise adjoint common metric identity retains both potentials:
<Gm v,A_H^*v>
 <= -<Gm v,(9K+tau)v> -(1-4s)||psi v||²/6 -(s/6)||v Dpsi||²
    +2a <v Dpsi,D Gm v>.
Here product bandwidth<=2 and exact identity <Kv,psi²v>=||D(psi v)||²-||v Dpsi||². Spend sigma=.99 of the last gradient-square reserve, obtaining
<Gm v,A_H^*v> <= -kappa ||Gm^(1/2)v||² - cP ||psi v||²-cQ ||v Dpsi||²,
cP=(1-4s)/6=1/150, cQ=(1-sigma)s/6=.0004,
kappa(k)=9k-.234-(6 a²/(sigma s)) k(1-s k), k=physical kappa².
For a²=.0972, beta=.19, increasing kappa(k) on [beta²,1], the exact rational min is >.0030586. Safely take kappa=.003. So the full simultaneous high union (asymptotically 1-.19³=99.3141% of all retained modes by volume) dissipates its own high adjoint action, with both product reserves intact. No cross-shell decoupling.

The exact coupling from low gradient l is <Gm v,P_H Db^* l> = <l,Db Gm v>, with no exterior mass/kinetic coupling. Expand conservative term, using K(fg)=f Kg+g Kf-2 Df dot Dg:
Gm(psi² l)=psi² Gm l -2s psi Kpsi l +2s |Dpsi|² l+4s psi Dpsi dot Dl.
Define nonnegative quantities (pointwise in the actual full initial state and gradient time)
A_l=||psi Gm l||+2s ||l Kpsi||+4s ||Dpsi dot Dl||,
B_l=||l Dpsi||.
Then by Cauchy
|<v,Gm(psi²l)>| <= ||psi v|| A_l +2s ||v Dpsi|| B_l.
Active coupling
|2a <l Dpsi,D Gm v>| <=2a B_l ||Gm^(1/2)v||
because K Gm<=I on the retained band. Hence applying the three actual reserve Young inequalities gives
<Gm v,A_H^*v+P_H Db^*l>
 <= -(kappa/2)||Gm^(1/2)v||² -(cP/2)||psi v||² -(cQ/2)||vDpsi||²
    + A_l²/(72 cP) +[(s/3)²/(2cQ)+2a²/kappa] B_l².

Since L acts componentwise and pi is stationary, E<Gm v,Lv>=-(q0/2) E||Gm^(1/2) grad v||_HS²; this is exact and does not require detailed balance. Projecting the full gradient equation thus yields
d/dt E||Gm^(1/2)v||² + kappa E||Gm^(1/2)v||²
 + cP E||psi v||²+cQ E||vDpsi||² +q0 E||Gm^(1/2)grad v||_HS²
 <= (25/6) E A_l²+146 E B_l².
All constants are dimension-free: 1/(36 cP)=25/6 and (s/3)²/cQ+4a²/kappa=145.6<146. The sign is crucial: the high source can be driven by the low gradient, but the high block does not itself generate a growing backwards gradient. For smooth polynomial F all finite-R steps can be justified by localization; actual common tangent growth and finite-R polynomial moment bounds justify differentiation, stationary integration by parts on finite t intervals, and the nonnegative integral limit.

Integrate, drop the nonnegative endpoint and other positive terms, use Gm>=1-s and the exact variance budget in section 2:
**(1-s) kappa Var(F)/q0 <= E||Gm^(1/2) P_H grad F||²
 + int_0^infinity E[(1-s)kappa ||P_L grad P_t F||²+(25/6) A_l²+146 B_l²] dt.**

Apply to the actual zero-mode-subtracted source F=H, whose initial gradient squared is uniformly bounded. On a regular critical candidate, Var(H)>=c_* S, and so
**integrated true LOW-gradient action >= (1-s)kappa c_* chi/2 - O(1).**
This is a nontrivial actual low-sector localization of the required hidden-source singularity. It concerns the actual stationary backward semigroup of the full nonreversible model, including low-history feedback, not just high same-history response. The right side requires actual low initial-state sensitivity, and the cross-history coupling is represented by explicit local weighted products (psi Gm l, l Kpsi, Dpsi dot Dl, l Dpsi) with no rank multiplier. An actual uniform O(1) upper on this integrated low action (or o(chi) along a regular candidate) would strictly exclude original regular criticality. For positive chi power, even a logarithmic action upper would suffice. Direct stability of the high union alone cannot give such a bound.

One must NOT replace E||psi l||² by E||psi||² E||l||²: l is the state-dependent actual semigroup gradient. Nor infer small low action from its small number fraction, or sum independent shell responses. The remaining low-band dynamics is exactly the unresolved part, and low-weighted gradient action may itself diverge at an interacting fixed point. These are explicit new necessary bounds and a reduced original-model target, not evidence that actual criticality has been established or excluded. A/B conditional finite R3 ordering and original Gate D acceptance are unchanged. No new physical data.

## 3b. The low-gradient debt survives late physical times (not just initial transients)

There is a stronger old-state persistence conclusion from the 6ec3b98 correlation argument, even when the fresh-noise variance bound has become large. For its nonnegative smooth averaging filter f fix alpha>0 such that supp f is contained in [alpha,1]. On any genuine slow window T_R (possibly polynomial), the centered bounded initial label w(Z0) satisfies liminf E[w(Z0) Hbar]/sqrt(S)>=2 r ell. By the Markov property,
E[w(Z0) Hbar] = E[w(Z0) int_0^1 f(u) P_(T_R u)(H-EH)(X0)du].
The stationary semigroup is an L² contraction, so the norm of the last average is <=||P_(alpha T_R)(H-EH)||_2. Cauchy with the same bounded label gives eventually
**Var(P_(alpha T_R) H) >= c_* S.**
This uses NO conditional fresh-noise estimate, logarithmic-window restriction, or assumption that H itself is a Markov process. In particular the original full semigroup retains a hidden-source component at every time up to alpha T_R. The exact variance identity from section 2 implies
int_(alpha T_R)^infinity E||grad P_t H||² dt >= c_* chi/2.

The full high-gradient estimate can start at any t0 rather than 0. If also T_R S->infinity, the initial high gradient term can be made negligible on a genuine late window. Indeed Var(H)<=C by actual uniform moments, so total gradient action <=C V. Choose t0 in [alpha T_R/2,alpha T_R] where E||Gm^(1/2)P_H grad P_(t0)H||² <= C' V/T_R (by the variance integral). This is o(chi) precisely when T_R S->infinity. Variance is nonincreasing under P_t, so Var(P_(t0)H)>=c_* S. Integrate the same high-gradient inequality from t0 to infinity and use section 2 starting at t0:
**int_(alpha T_R/2)^infinity E[ (1-s)kappa ||l||²+(25/6)A_l²+146 B_l² ] dt >= (1-s)kappa c_* chi/2-o(chi).**
For a regular polynomial critical candidate with true physical clock R^z and S=R^(-s_var+o(1)), z>s_var, take T_R=R^(z-eps) with 0<eps<z-s_var and true slow-window property. Then a macroscopic amount of the actual low-gradient weighted action must persist past a time of order R^(z-eps), and not merely come from an arbitrarily sharp initial boundary layer. This identifies a genuine low-frequency/late-time dynamical obstruction in the full actual M1. Neither z>s_var nor the slow-window condition has been independently shown for the original model; this is a conditional implication under conventional regular dynamic scaling, not a fitted time exponent.

## 4. Next proof target

Derive the true integrated weighted low-band gradient upper or demonstrate a genuine singular lower with independent physical clock. Worth using the actual generator and full gradient equation under stationary measure, or a genuine low-band functional inequality. Bare unconditional Q/G moments are not a low-gradient bound. The new scalar posterior result removes the observed-rank objection; the missing mixture is explicitly tied to actual low-sector old-state action.
