# Actual R3 linear hidden feedback: signed cancellation before density-radius bound

This improves the same original zero-field R3 feedback certificate using the exact sign of the gradient-power and cubic/cross feedback covariance. It is an archived density-comparison computation, no new physical data, no independent field branch used.

Use gamma_R3, rho, sigma, and physical q, A,G,C,F of REPORT.md. Write x=q-gamma q, y=A-gamma A, z=G-gamma G, b0=gamma q=b/sqrt(R). Define
F0 = a z - (b0+x)y/6 - C/18 = D0 - x y/6,
D0=a z-b0 y/6-C/18.
Gamma x is centered Gaussian of variance v independent of the entire nonzero-mode family. Gamma D0=gamma y=0. By nonzero-field parity, gamma C y=gamma C z=0, and Cov_gamma(A,G)=2 sum (|k|²/R²) v_k². Therefore
V_D0=a² VarG+b0² VarA/36 - (a b0/3) Cov(A,G)+VarC/324,
V_F0=V_D0+v VarA/36.
This negative cross term is retained (not an unsigned triangle estimate).

In true mu, F=F0-a(E_mu G-gamma G) + (q/6)(E_mu A-gamma A). Let true d=E_mu x and S=Var_mu q. Then the actual linear feedback numerator is exactly
Cov_mu(q,F)=E_mu W_S - d E_mu F0,
W_S=x D0+(S-x²)y/6.
The crucial S-y term cancels a large piece of the x²-y contribution. For each fixed S,
gamma W_S=0,
Var_gamma W_S=v V_D0+[(S-v)²+2v²]VarA/36,
Cov_gamma(W_S,F0)=(S-2v) Cov_gamma(D0,y)/6,
and gamma x W_S=gamma x F0=0.
These are exact Gaussian Wick identities using x independent of the full hidden collection; they do not assume such independence in actual mu.

Write h=dmu/dgamma-1. The true density-radius premise ||h||₂<=sigma gives t=|d|/sqrt(v)<=sigma, and the component of h orthogonal to x has norm <=sqrt(sigma²-t²). Since both W_S and F0 are orthogonal to x under gamma,

|Cov_mu(q,F)| <= sqrt(sigma²-t²) sqrt(Var_gamma W_S + v t² V_F0 + 2 t sqrt(v)|Cov_gamma(W_S,F0)|).

The true archived original zero-mode connected variance interval is S∈[.3022081073/3,.3797304730/3], physically normalized; source active_baseline_xi.json (old original zero-field stationary comparison, no separate uniform-field data). In check_feedback.mjs, bound the two S-dependent Gaussian expressions by their endpoint maxima (convex squared distance or absolute linear factor); lower-bound S by its archived lower. Maximize the squared last expression over t∈[0,sigma] by 4096 rational intervals, using left endpoint for decreasing factor and right for increasing nonnegative factor, with outward roots. This finite grid is only a rigorous scalar optimization, not a stochastic experiment. All lattice sums and comparisons are exact rational, including a²=243/2500 and a b0=9 b/50. The resulting actual finite bound is

**|D|=|Cov_mu(q,F)|/S <= 0.028213065495101002.**

The intermediate Gaussian variances/covariance upper values and exact S interval appear in FEEDBACK_RESULT.json. This does not establish D sign and is not enough to assume the large-R B06 threshold .0097 is reached at all scales. It is a real improvement over separately pricing each force covariance and shows precisely why the signed A/G relation should be retained. It complements the previous strict original R3 mean-source interval B+Fbar≥.1277680 and positive mean. R3 finite actual bounds do not imply a critical limit.

## Independent large-box implication (conditional necessity)

From B06 SCALE_ZH (af4825a), under its true narrow mass window, positive-source and mean compensation assumptions, the exact stability condition with c=.0097 is
c(1+(m-x*)²/S)<=1/(V S)+D.
If an actual conventional critical family has VS→infinity, it therefore requires liminf D>=c. Cauchy gives **Var_mu(F)>=S D²**, hence liminf Var(F)/S >= c². This is stronger than requiring merely a cubic projection of order S^3 variance. In particular true self-averaging Var(F)=O(V^-1) would exclude such a conventional family, while nonzero mean force alone would not. One cannot assume this self-averaging of the full hidden feedback at a critical point: nonzero long-wavelength modes may generate a slow component. A useful actual proof target is the variance of the *signed* combination a(G-EG)-q(A-EA)/6-C/18, retaining covariance cancellations, not the total energy or separate variances. The exact relation of xi to S/S_1 and the mass-difference correction must also be independently certified; diverging xi alone is not VS→infinity. No actual all-scale bound claimed or physical sampling authorized.

Reproduce both exact rational finite bounds with `node check.mjs` and `node check_feedback.mjs`. Gate D OPEN.
