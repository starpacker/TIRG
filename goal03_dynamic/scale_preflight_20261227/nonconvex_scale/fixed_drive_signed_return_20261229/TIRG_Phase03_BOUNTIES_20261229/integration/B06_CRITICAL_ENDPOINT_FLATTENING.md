# B06: actual zero-mode conditional drift must flatten at a critical endpoint; mass tuning alone is not a proof

This provides exact necessary equations and a conditional finite-size scaling classification for the original active M1 zero-mode marginal. It uses the actual stationary density, not a frozen-q hidden equilibrium substitution. It does NOT prove the actual limiting critical family or a specific exponent.

## 1. Actual conditional force and derivative hierarchy

Use the earlier true original zero-field fixed-drive normalization V=R³, q, m=Eq, S=Var q, and
b_eff,R(q)=E[b_0|q]=B_R-lambda_R q-q³/18+f_R(q), f_R(q)=E[F|q].
The marginal stationary current vanishes exactly on the real line, hence b_eff,R=V^-1 partial_q log rho_0. This is the true conditional drift of the marginal; q itself need not be Markov.

Suppose a putative critical family has S→0 and standardized centered moments W=(q-m)/sqrt(S) through suitable fixed orders uniformly bounded, standardized orthogonal Gram matrices through degree 3 uniformly nondegenerate. For the derivative statements below assume the actual conditional force is uniformly C^4 near m (or, more precisely, Taylor remainder after each degree j is o(S^{j/2}) in the appropriate weighted polynomial pairing), with tail contribution to those pairings negligible. These are real additional assumptions: conditional feedback may instead become nonanalytic with R, which is not ruled out or treated as failure by this result.

Then expanding the exact polynomial stationarity equations gives:
- E b_eff=0 => b_eff(m)=O(S) under bounded derivatives and second moments.
- E[(q-m)b_eff]=-1/V, hence b_eff'(m)=-1/(VS)+O(sqrt(S)). If VS→∞, b_eff'(m)→0.
- For monic P_2 orthogonal to 1,q-m, E[P_2 b_eff]=-E[P_2']/V. Since ||P_2||²≳S², E P_2'=O(sqrt(S)), Taylor remainder O(S^{5/2}) in pairing, it follows b_eff''(m)/2=O(sqrt(S)+1/(V S^{3/2})). If VS^{3/2}→∞, b_eff''(m)→0.
- For P_3 orthogonal to lower powers, ||P_3||²≳S³, E P_3'=O(S), paired remainder O(S^{7/2}), so b_eff'''(m)/6=O(sqrt(S)+1/(V S²)); if VS²→∞, b_eff'''(m)→0.

Thus in a conventional critical family with all these scale/regularity hypotheses the **actual hidden conditional response** must satisfy at the actual mean

f_R(m)=lambda_R m+m³/18-B_R+o(1),
f_R'(m)=lambda_R+m²/6+o(1),
f_R''(m)=m/3+o(1),
f_R'''(m)=1/3+o(1).

These are distinct conditions. Direct modification of the bare mass lambda enters the first two explicitly but not the last two. The same lambda changes the entire active conditional f_R, so this does NOT prove a one-parameter tuning is impossible; it proves that such tuning would have to generate the required actual nonlinear compensation as well. In a non-mean-field regime S≈R^{-1-eta_stat}, eta_stat<1/2, the VS² hypothesis holds. At fixed R3 the real mean positive source condition and finite D are evidence about one point, not these limiting identities.

## 2. Static effective potential gives a rigorous conditional classification

Define the actual dimensionless marginal potential Phi_R(q)=-V^-1 log rho_0(q)+constant. This is just the true zero-mode stationary density; no effective-equilibrium dynamics or FDT is presumed. If x_R is a relevant minimum, b_eff(x_R)=0.

Suppose for some fixed integer k>=1 and constants c-,c+,delta>0 independent of R:
c-|q-x_R|^{2k}<=Phi_R(q)-Phi_R(x_R)<=c+|q-x_R|^{2k} for |q-x_R|<=delta,
and the rest of the stationary weight, including its second moment around x_R, is exponentially small relative to the local weight (a global single-relevant-well assumption, not an actual established M1 fact). Then elementary Laplace comparison gives

S=Theta(V^{-1/k}).

Proof: normalize by y=V^{1/(2k)}(q-x_R). Local density integral is bounded above and below by constant times V^-1/(2k), and local second moment by constant times V^-3/(2k). For the variance lower, choose disjoint positive and negative fixed-y intervals inside delta: each has a probability lower independent of V by the two-sided potential bounds, and their separation is O(V^-1/(2k)); use Var q=(1/2)E(q-q')². Exponential outside weight is negligible by assumption. No Gaussian closure required.

- Uniform quadratic well k=1 implies VS=Theta(1); conventional divergent susceptibility excluded, though a zero-mode-only finite-size anomaly could still affect the original second-moment xi as explained in the nonzero-shell crosscheck.
- Quartic endpoint k=2 implies mean-field fluctuation S≈V^-1/2 and VS divergent. At mode, b_eff'=b_eff''=0 and a nonzero stable cubic drift coefficient is required in the limiting smooth potential.
- Higher flattening or an R-dependent/nonanalytic potential may give different scalings. A measured xi alone cannot choose among them.

In the analytic uniform-potential scenario, a limiting quartic critical point at finite m generally requires b_eff(m)=0, b_eff'(m)=0, b_eff''(m)=0 (the hidden response must provide the last condition). The original active fixed-drive system lacks the passive sign symmetry that would enforce it at m=0; a shifted critical endpoint remains possible. Tuning the mass is not evidence of reaching that endpoint until these true feedback conditions or a valid alternative critical scaling theory are verified. Conversely, the absence of exact passive symmetry alone is not a rigorous exclusion.

## 3. Concrete independent actual test

At existing authorized static original records, estimate/bound the true marginal conditional feedback projections (mean, linear, quadratic, cubic) or their equivalent low-marginal density/score shape, independently of original noisy arrow data. The preceding exact conditional hidden stationarity equation identifies when a frozen-q high response could legitimately predict them. Use nonzero-shell correlation and physical clock to distinguish susceptibility/second-moment length effects. No new trajectory, cost, acceptance threshold, or protocol change here. This is a falsifiable route to the real critical-existence question, not a declaration of criticality or no-criticality. Gate D OPEN.
