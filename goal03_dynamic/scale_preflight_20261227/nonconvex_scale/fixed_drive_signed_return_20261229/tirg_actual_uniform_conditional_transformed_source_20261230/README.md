# Actual conditional transformed source: strict sign in every polynomially probable zero-mode window
2026-12-30. Strengthens 7121624 from an unconditional stationary expectation to **actual conditional original stationary windows, including rare windows with probability bounded below by a finite power of V**. No clamped substitution or physical integration, no perturbative small-a assumption. Still not a critical-point no-go, because an actual transformed restoring term may compensate the source and emerge shifted in the infrared.

Let c=a/9, original composite observable φ=ψ+cψ²/2, qtilde=q+c Z/2, M̃3=∫φ³. Define actual pointwise source (no generator hidden):
```
H_* = a G + c τ Z/2 + c Q/12 + c² M_5/24 + c³ M_6/144.
```
Direct expansion proves the **exact pointwise original zero-mode physical drift**
```
b_q = -τ qtilde - M̃3/18 + H_* .
```
Equivalently the transformed stochastic zero-mode equation has source H=H_*+c L(Z/2). The latter is an exact generator coboundary, not an assumption of zero *conditional* expectation.

Because Q is a spatial average on unit Haar measure, Q≥Z² **for each field**, not merely in expectation. The pointwise completion now strengthens the original full-field mean bound to
```
H_* >= a G + c τ Z/2 + c Q/48
     >= a(G-t²/3) + c (Z-12t)²/48,  -t≤τ≤0.
```
Indeed the higher terms are c ψ⁴[(cψ+3)²+3]/144≥c ψ⁴/48. No sign assumption on any odd microscopic moment or projected residual.

## Actual conditional lower via established actual-energy low tail
Use the true original stationary low tail from the collaborator's pinned a27605f round5/r4/conditional/CONDITIONAL_ZH.md eqs.(1),(13):
- for −.21≤τ≤0, Pr(G<.34)=O_M(V^{-M}) for all M;
- for −1≤τ≤0, Pr(G<.244)=O_M(V^{-M}).

Let any bounded x_R and epsilon_R↓0 satisfy Pr(|q−x_R|≤epsilon_R)≥V^{-B}, with fixed finite B; define w(q)=exp[−√V (|q−x_R|−epsilon_R)_+] and E_w=E[w·]/Ew. Since Ew≥V^{-B}, actual low-tail bounds imply E_w G≥g_min(1−o(1)), including conditioning windows that were not sampled typically. Hence
```
liminf E_w H_* >= a(g_min−t²/3)
```
strictly >.070 on t=.234, >.066 on t=.30, and >.101 at t=.21 (exact arithmetic results below). This contrasts with unconditional stronger EG>.353/.3429 from 018c2e0, which cannot be silently used in such conditional windows.

The true stationary q marginal has zero current, so E_w b_q=−Ew'/(V Ew), with absolute value≤V^(−1/2) because |w'|≤√V w. Therefore
```
liminf E_w [τ qtilde + M̃3/18] >= a(g_min−t²/3)>0.
```
This is an actual **local conditional balance** of a strict positive source, not a clamped-UV sign or assumed conditional Gibbs law. In particular zero mean/third moment of the transformed microscopic field cannot hold in any such balance window. Emergent infrared reflection may coexist with microscopic skew, so shifted true criticality still open.

## Along a rare stationary path block
The same pointwise bound also yields for any stationary path event E with probability ≥V^{-B}, by stationarity and Fubini,
```
E[(1/T) ∫_0^T H_*(ψ_s) ds | E] ≥ a(g_min−t²/3)−o(1)
```
for any deterministic T>0 (no independence, no assumption of small time correlations). Integrating the pointwise b_q identity along the real trajectory:
```
∫_0^T [τ qtilde + M̃3/18] ds
 = ∫_0^T H_* ds −(q_T−q_0)+sqrt(2/V)B_q(T).
```
For T=V^r and fixed B, using uniform actual q second moments and Brownian variance, the conditional endpoint/noise corrections after dividing by T are at most O(V^(B/2)/T)+O(V^((B−1)/2)/sqrt(T)); thus vanish for r>max(B/2,B−1). This yields an actual rare-history conditional source balance at long physical time without time-reversal or adaptation shortcuts. Not a critical exponent or a bound on full D_force.

## Scope
This theorem removes the remaining *conditional mean sign* ambiguity for the transformed source throughout finite-power q windows. The true original feedback covariance D_force and its scaling are separate: a source may remain positive while its q dependence cancels restoring force at a shifted critical point. Do not equate H_* with a Wilsonian conjugate field. Original first gate still INCONCLUSIVE. No R6 physical replacement authorized or executed here.
