# B06 — exact stationary zero-mode closure with current correction
2026-12-29, original fixed physical drive zero field, no physical acquisition. This is a stationary identity and conditional criterion, NOT a Markov replacement of original dynamics. Uses ed22b22481d7b19bc23daa7a893f17c0ab6b7a3a and 1b9828d32ea48b667fe7b0769c91f23104cc3677.

## 1. Exact corrected marginal flux
In the previous notation D=1/V, full stationary m(q) μ_q, true q current v_q, frozen Poisson L_H(q)u=O−ν_q O. Define
 C(q)=E[v_q u|q],  E1(q)=E[v_q ∂q u|q].
These are gauge invariant since E[v_q|q]=0. From the true hidden transfer identity
 m(μ_q O−ν_q O)=(m C)'−m E1
 and actual marginal zero-current equation D m'=m(−τq−q³/18+μ_q O), obtain the exact flux
 **[(D−C)m]' = (b_fr−E1)m**,  b_fr=−τq−q³/18+ν_q O.
Let d_*=D−C and b_*=b_fr−E1. This is a static equation only. In particular d_* is not necessarily positive and not a measured stochastic diffusion coefficient. Where d_*>0 and appropriate boundary conditions hold, the actual stationary density has the exact representation
 m(q)=const/d_*(q) exp(∫^q b_*(x)/d_*(x) dx).
Neither C nor E1 may be omitted. These are conditional correlations under the actual active law, not under the frozen law. This representation handles a q-varying correction without needing to differentiate a true score numerically.

By integration by parts for every sufficiently regular scalar test f,
 **E[b_* f'(q)+d_* f''(q)]=0**.
It reduces to the previous moment transfer for f=(q−Eq)²/2, and likewise covers all higher moments. Boundary terms must be controlled on the original unbounded q support.

## 2. Stronger noncriticality criterion including tails
If there is q_*(R) such that (q−q_*) b_*(q)≤−δ(q−q_*)² globally for δ>0 and d_*(q)≤K/V globally, then for k≥1, use f=(q−q_*)^{2k}. Provided these moments and boundary flux are finite,
 E|q−q_*|^{2k} ≤ (2k−1)K/(δ V) E|q−q_*|^{2k−2}.
Hence E|q−q_*|^{2k}≤(2k−1)!!(K/(δ V))^k; in particular VS≤K/δ. The proof needs only the upper bound on d_*, even if it changes sign, because f''≥0. This yields a Gaussian-type moment/tail upper bound in q, and rules out conventional zero-mode susceptibility divergence when δ,K are uniform. It does not rule out a sharp-cutoff second-moment ξ artifact, nor separately establish physical time relaxation. A local restoring bound on a chosen interval is insufficient: outside contributions to each tested moment have to be paid. This gives a rigorous reason not to claim criticality from the bare negative mass or the sign of a local slope alone.

For fixed positive b_fr restoring δ_fr, sufficient conditions are a Lipschitz direction-specific E1 bound δ_1<δ_fr (shift of root allowed), plus a conditional bound −C≤(K−1)/V. Conditional Cauchy gives |C|≤sqrt(E[v_q²|q] Var(u|q)), |E1|≤sqrt(E[v_q²|q] Var(u_q|q)). The prior conditional Hodge identity addresses integrated v_q²; the pointwise versions or weighted moment analogues are stronger obligations. The integrated bound alone already rules out VS divergence if −Cov(q,b_fr)≥δ_fr S and the combined product is O(V⁻¹), as proved in the previous report.

## 3. Exact sanity audit with no M1 claim
For b_q=−2q+η, b_H=−3η, diffusion D, O=η, u=−η/3, ν_q O=0. The actual joint centered normal satisfies Cov(q,η)=D/15, Var(q)=8D/15, Var(η)=D/3. Actual E(v_q|q)=0, v_q=(−q+8η)/13; conditional Var(η|q)=13D/40. Thus C(q)=−D/15, E1=0, d_*=16D/15, b_*=−2q; the stationary representation reproduces Var(q)=d_*/2=8D/15 exactly. It is *not* an identity of q's dynamic process with an OU: eliminating η in the true time-dependent equations creates memory. This example certifies both sign and the necessity of the current correction even with a q-independent frozen hidden generator.

## Handoff
Remaining real negative mass debts are b_fr restoring response (the signed derivative in the companion proof), and current/corrector centered products. Resolve them with the true active stationary model, not a fitted potential or new field tuning. If cancellation is found, separately establish critical susceptibility and physical relaxation at fixed drive; original five-frame Gate D remains open.
