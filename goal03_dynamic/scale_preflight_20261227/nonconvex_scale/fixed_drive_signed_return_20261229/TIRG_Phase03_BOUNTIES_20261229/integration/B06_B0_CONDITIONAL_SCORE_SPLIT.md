# B06: exact nonlinear recovery cancellation split into hidden conditional score and marginal shape

This directly addresses the current question of the true negative-mass nonlinear feedback B0 versus recovery Lambda. It uses the same actual zero-field, fixed physical drive M1 as SCALE_ZH.md / original B06 worker, not a scalar fitted Markov process. All score and variance objects concern the true stationary physical density; no new data or changed protocol.

## 1. Match the two feedback notations exactly

Use physical normalized variables psi=q+eta, V=R³, true stationary rho, q zero mode, m=Eq, W=q-m, S=EW², c_j=EW^j, A=∫eta², z=E∫psi²=EA+m²+S. Actual
b0=B-lambda q-q³/18+F,
lambda=tau+EA/6,
Lambda=tau+z/6=lambda+(m²+S)/6.
The worker's exact effective recovery cancellation is 1/(VS)=Lambda-B0. Earlier signed linear feedback is D=Cov(q,F)/S, not the same as B0 in general. The true stationary variance equation gives exactly

B0 = D + S/6 - m c3/(6S) - c4/(18S).

For Gaussian centered zero-mode moments c3=0,c4=3S² this reduces to B0=D. Under actual S→0, bounded standardized third/fourth moments and bounded m, B0-D=O(sqrt S+S). No Gaussian assumption or dropping finite-volume skewness. The sign and nonzero-mode covariance can be large.

## 2. Hidden conditional score identity with the physical current retained

Full directional negative score f_q=-partial_q log rho, true marginal negative score f_m=-partial_q log rho_0(q), conditional score h_q=f_q-f_m=-partial_q log mu_q(eta). Then E[h_q|q]=0 and
I_q=E f_q², I_m=E f_m², I_h=E h_q²=I_q-I_m.
The true current velocity in physical scaled drift convention is v=b-(1/V)grad log rho=b+f_vector/V. The marginal current vanishes exactly, E[v_q|q]=0. Since -E partial_q b0=Lambda (the active gradient-square force is invariant under uniform q shift), stationary integration by parts yields

Lambda = I_q/V - E[v_q f_q] = I_q/V - E[v_q h_q].

Thus

B0 = I_h/V + (I_m-1/S)/V - E[v_q h_q].                    (1)

The two Fisher terms are nonnegative (Cramer-Rao I_m>=1/S); the actual active score-current term can have either sign. On the passive reference v=0, the complete cancellation is exactly conditional Fisher plus marginal inefficiency. For the true active system the current term is NOT assumed small or dropped. Let F_bar(q)=E[F|q]. The exact current identity is

v_q = F-F_bar(q) + h_q/V,

because bar b0(q)=-f_m/V. Substitution into (1) cancels the entire hidden Fisher term:

**B0 = (I_m-1/S)/V - E[(F-F_bar(q)) h_q].**                (2)

This is a signed hidden conditional force-score covariance, not the total trace. Its form is especially useful if B02 provides directional conditional control. If actual conditional expectation differentiable, note E partial_q F= -E(A-EA)/6=0, so differentiation under true mu_q gives

E F_bar'(q) = - E[(F-F_bar) h_q],
B0 = E F_bar'(q) + (I_m-1/S)/V.                           (3)

Equivalently derive (3) directly by differentiating actual marginal effective force b_eff=B-lambda q-q³/18+F_bar and integrating against rho_0. The identities require standard finite-box localized integration by parts; if score derivative estimates fail, use weak conditional equations with truncation. There is no assumption of relative Fisher contraction under marginalization.

## 3. Quantitative actual conditional force criterion

Cauchy in (2) implies

|B0 - (I_m-1/S)/V| <= sqrt(I_h E Var(F|q)).

The B06 worker has a true original full directional Fisher upper I_q/V <= c_* for q (h=0), with c_* conditional on the actual mass window (e.g. 1.32 for [-.25,1] in af4825a). Since I_h<=I_q, this gives

|B0-N_shape| <= sqrt(c_* V E Var(F|q)), N_shape=(I_m-1/S)/V.

If a hypothesized critical family has VS→infinity, standardized marginal score I_z=S I_m=O(1) or o(VS), then N_shape→0. In the worker's narrower negative mass range where liminf Lambda>.050, critical cancellation B0→Lambda would then require

liminf V E Var(F|q) >= .050² / 1.32 ≈ .00189394.

In particular if actual conditional force variance coefficient falls strictly below this value (and true marginal shape condition holds), the hypothesized conventional susceptibility divergence is excluded. This is not a bound on total Var(F): conditional variance is more targeted. At fixed q, the constant and q-only deterministic contribution to F is canceled. Direct candidate calculation:
F-F_bar(q) = a(G-E[G|q]) -(q/6)(A-E[A|q]) -(C-E[C|q])/18.
Its variance contains actual signed cross terms. It must be computed or bounded jointly; do not assume high frequencies are independent or that C and G covariance signs are benign. Other worker's B02 thin shell conditional-center estimates may be useful to split actual high contributions, but the true low-q conditioning is not automatically the same as low history. Need proper transfer and the original full field's conditional hidden feedback.

If the shape term is nonnegligible, (2) keeps it and the above simple numerical threshold is not valid. Even exclusion of VS divergence does not alone exclude cusp-induced or exceptional zero-mode second-moment xi divergence. Retain actual nonzero-shell and physical clock tests.

## 4. Conditional transport alternative

As in the true marginal score transport criterion, if actual conditional hidden family has partial_q mu_q=div_eta(mu_q A_q), then h_q=-mu_q^-1 div(mu_q A_q). Integration by parts yields
E F_bar'(q) = -E[A_q dot grad_eta F],
grad_eta F = -2 a D² eta - (q/3) eta - P_H eta²/6.
This is a concrete signed low-dimensional conditional response, rather than a norm of all drift. The real transport A_q and its paired response must be proved; a passive or clamped approximation is insufficient absent its correction.

This handoff matches the current negative-mass B0 vs Lambda issue. It does not establish the actual conditional force variance, marginal shape, or that criticality is impossible. No data acquisition or gate change.
