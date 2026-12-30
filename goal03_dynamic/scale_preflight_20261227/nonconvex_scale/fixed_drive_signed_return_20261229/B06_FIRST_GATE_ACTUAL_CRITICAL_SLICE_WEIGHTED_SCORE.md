# First gate: actual critical q-slice conditional force thresholds via slow-time weighted score transfer

Original full fixed-drive zero-field continuous stationary model. Pure analysis. This is a transfer theorem for genuine prospective critical families, not an assertion that the original family reaches one. No new trajectories or protocol changes.

## 1. Explicit critical-candidate hypotheses (do not infer these from nominal xi)
Consider a sequence of actual original boxes with S=Var(q)->0, chi=V S->infinity, bounded negative mass window, and normalized Z_t=(q_t-m)/sqrt(S) where m=Eq. A genuine single-scale slow candidate satisfies microscopic-time slowness
```
E |Z_t-Z_0|² -> 0 for every fixed physical time t.
```
This is implied by a conventional dynamic scaling function continuous at zero with diverging physical clock; it is not implied just by a very long integrated correlation time. Assume also the scalar marginal normalized Fisher u=I_m/V->0; this follows from total-variation standardized density scaling by e349f1b, not from variance divergence alone.

Take any fixed bounded nonnegative Lipschitz f with p_R=E f(Z)>=p0>0 on the candidate sequence. This may be a smooth gate selecting either side, or any finite interior window of the standardized critical shape. Set E_f[X]=E[f(Z)X]/p_R. The weight is a function of the original observed q only. It preserves spatial translations and cubic symmetry of the law.

## 2. Transfer stationary moment identities by slow weighting, without assuming a clamped invariant law
For a real actual field moment F such as spatial Z_field=integral psi² (we use Z_field to distinguish Z_t above), its generator LF and F have uniform higher probability moments from the archived actual Q/force estimates. On [0,T] with T fixed,
```
E[f(Z_0)(F_T-F_0)] = E[(f(Z_0)-f(Z_T)) F_T] = o(1).
E[f(Z_0)(F_T-F_0)] = integral_0^T E[f(Z_0) LF_s] ds.
```
The stochastic integral has zero expectation because the initial weight is adapted. Lipschitz f, true normalized slowness and Holder let us replace f(Z_0) in the integral by f(Z_s) at cost o(1); dominated convergence for fixed T uses bounded f and uniform moments. Stationarity gives E_f LF=o(1). In particular the weighted full radial equality converges to the same algebraic equality as before. Also exact original q marginal flux gives
```
E_f b_q= -(V sqrt(S) p_R)^-1 E f'(Z) = o(1),
```
with Lipschitz approximation if necessary. Thus the mean cubic identity holds in the limit under the weight. This argument does NOT assume the actual instantaneous conditional law under a given q is invariant for a clamped generator. It uses true history slowness over fixed time only.

## 3. Weighted directional score bound with correct adapted control
Use the exact controlled-path terminal score from 018c2e0 and the collaborator's already archived path score proof; for any normalized retained real Fourier direction e, choose deterministic theta on [-T,0] with theta(-T)=0 and theta(0)=1 (same actual field and noise). Define normalized path score
```
S_e = (1/sqrt(2)) integral_{-T}^0 (theta' e-theta Db(psi_s)e) dot dW_s.
```
The actual endpoint negative derivative score divided by sqrt(V) is E[S_e|psi_0] by the integration by parts in e349f1b. This equality is independent of the weight, including e=q. Conditional Jensen gives weighted actual full score square I_e^f/V<=E_f S_e². Do NOT apply Ito isometry directly to a terminal q weight.

By the same fixed-time derivative moment bounds used in e349f1b, ||S_e²||_2 bounded uniformly in e,R for fixed T and bounded theta,theta'. Thus replace the terminal weight f(Z_0) by initial f(Z_-T) in E[f S_e²] at o(1) cost by microscopic-time slowness. The initial weight is adapted, so now Ito isometry is valid. Replace f(Z_-T) under the time integral by f(Z_s) at o(1) cost using uniform fourth moments of the control. Stationarity yields
```
I_e^f/V <= (1/2) integral E_f ||theta' e-theta Db e||² ds+o(1).
```
The weighted law preserves translations/cubic symmetry; hence with mass lambda_e=9 kappa²+tau, z_f=E_f Z_field, Q_f=E_f integral psi⁴, G_f=E_f integral |Dpsi|²,
```
Lambda_e^f=lambda_e+z_f/6,
B_e^f<=lambda_e²+lambda_e z_f/3+Q_f/36+(4a²/3)kappa² G_f.
```
Take theta the scalar hyperbolic optimal control on [-T,0]. The upper cost becomes (Lambda_e^f+sqrt(B_e^cap) coth(T sqrt(B_e^cap)))/2, where B_e^cap is this actual weighted moment upper. Uniform o(1) in e for fixed T, followed by T->infinity, gives the same asymptotic score upper as the unconditional proof, with weighted moments. The finite-T extra fee is at most 1/(2T), even at B=0. For each nonzero e, the weight does not change the directional score, since derivative of f(Z) in that coordinate vanishes. Weighted integration by parts therefore gives V E_f psi_e² >= 1/(I_e^f/V) (nonzero weighted means vanish by translation). The q score upper refers to the original full score evaluated under the weight, not derivative of its reweighted density.

## 4. Reuse the exact strict actual moment certificates on every regular weighted slice
Uniform moment bounds under bounded f and p0 hold. Take any subsequence of candidate weighted moments; pass to a convergent subsubsequence. The exact limiting radial and mean identities from section 2, the nonzero weighted score sums and score projection from section 3 are precisely the inputs of the previous actual algebraic proofs. Weighted high-mode score projection identities do not differentiate f. Initial true lower G_f>=.244 follows from the archived superpolynomial actual G lower tail (a27605f CONDITIONAL_ZH eq.13) with bounded weight. Thus the 018c2e0 radial bootstrap applies in the limits to these weighted quantities just as to the original moment data (initial x cap 9.51 at t=.234; radial alone at t=.30). The later exact interval exclusion 76dc6cc and weighted directional variance upper use only these limiting algebraic inputs and have strict positive margins. Consequently on every such positive-mass standardized slice:
```
liminf Lambda_f >= .095, .127, .145, .160, .021
liminf Lambda_f²/K_f >= .028801594, .049824817, .064136036,
                      .076772849, .001548908
```
respectively in the mass windows tau>=-.234,-.20,-.175,-.15625,-.30 (tau<=0); Lambda_f=tau+z_f/6, K_f=E_f |partial_q log rho|²/V. Exact rational lower endpoints and strict margins are in 76dc6cc. The slice transfer proof uses the order of limits fixed T, R->infinity, then T->infinity. It does not assert the conditional laws at a sharp individual q value satisfy pointwise identities.

## 5. Actual critical conditional feedback must be present in every such slice, not only on average
At every finite box define original q marginal score phi=-partial_q log p, hidden conditional score h=partial_q log rho(eta|q), and true conditional feedback C0(q)=Cov(b_q,h|q). Exact original marginal drift derivative from a27605f CONDITIONAL_ZH eq.11:
```
phi'(q)/V = tau + (q²+E[A|q])/6 - C0(q).
```
Weighted integration by parts gives E_f phi'/V=E_f phi²/V - E[f'(Z) phi]/(p_R V sqrt(S)). Both terms tend to zero under u->0, chi->infinity and bounded Lipschitz f, p_R>=p0; the second is O(sqrt(u/chi)). Therefore
```
E_f C0(q)=Lambda_f+o(1),
(E_f C0)^2 <= D_f (K_f-E_f phi²/V),
D_f=V E_f Var(b_q|q).
```
Conditional Cauchy justifies the inequality irrespective of non-reversibility. Accordingly, in a genuine regular slow critical candidate, **every** fixed positive-mass normalized q gate f must obey liminf D_f>=the same actual force-floor constant in section 4 and liminf E_f C0>=the Lambda floor. In particular at tau>=-.234 each regular slice requires D_f>=.02880159 and normalized feedback >=.095. A hidden cancellation concentrated only in rare q tails cannot by itself supply the required typical critical restoration cancellation.

This provides a sharper no-go target: an actual strict upper on the conditional-force variance/score covariance in even one positive-mass standardized slice below the respective threshold would exclude that regular slow candidate, rather than requiring an upper uniformly over the entire marginal. But no such actual all-scale slice upper has yet been proved. Finite R point estimates are not that certificate. No original criticality/no-go or Gate D completion is implied.
