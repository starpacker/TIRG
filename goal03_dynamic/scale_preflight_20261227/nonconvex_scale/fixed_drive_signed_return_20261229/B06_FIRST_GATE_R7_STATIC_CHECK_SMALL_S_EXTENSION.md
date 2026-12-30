# First gate: R7 static identity independently audited, small-S window to −.30
2026-12-30. Read collaborator's Library TIRG_Phase03_R7.md and exact ZIP (saved 05:52 UTC, not yet pushed by collaborator). Independently executed inspected deterministic static/check.py: algebra, Fisher, counts PASS; zero physical samples. This integrates continuous original zero-field static result only, NOT the MH camera work.

For c=a/9, β=3c²=.0036, f=cA/2+c²C/6, actual H_m+Lf=R+c n_H/V, define R_*=R−W(A−EA)/6, Y=δ[(1−cq)(A−EA)+6ac(G−EG)], ℓ=τ+EA/6+Cov(q,q³)/(18S). Substituting original b yields f=cY/2−β b−β[(τ+EA/6)q+q³/18]+const. Stationary E[b g(q)]=−Eg′/V and E L(Wf)=0 give the exact R7 identity
$$
 \ell S+\beta E(b-Y/(12c))^2=(1+\beta\Lambda)/V+\operatorname{Cov}(q,R_*)+\operatorname{Var}(Y)/48 .
$$
The conditional version with X=(1−cq)A+6acG, X_perp=X−E[X|q], ε=E X_perp² uses E[j|q]=0 and E bf=E jf:
$$
 E[b f]=\beta(I_q/V-\Lambda)/V+\epsilon/48-\beta E(j-X_\perp/(12c))^2.
$$
Thus with U_*=Var(E[R_*|q]), any 0<r≤1, and ℓ>d,
$$
 d\chi+(1-r)\beta V E j^2 \le C+\sqrt{\chi V U_*}+V\epsilon/(48r).
$$
All signs match the collaborator proof. U_* is not U_R.

## Deeper window for a true continuous candidate
Upstream actual R5/r4/root/JOINT_ZH.md (in pinned a27605f1 archive) gives ℓ>.025 at τ≥−.25 when S≤.010; ℓ>.015 at τ≥−.28 when S≤.010; ℓ>.008 at τ≥−.29 when S≤.010; ℓ>.002 at τ≥−.30 when S≤.003, sufficiently large R. These are stiffness certificates for S→0 candidates, not measurements. R7's general table stopped at −.28. Its static identity extends unchanged to the small-S deeper window: at t=.30, c_rad=1/18−.0972/16, n<5, radial c_rad x²≤n+.30 x gives x=√EQ<14 (196c_rad−4.2−5>0). Λ≥−.30 and B≤.30²+(14/6)²<2.36², so actual directional score I_q/V≤(Λ+√B)/2 implies 1+β(I_q/V−Λ)<1+.0036*(2.36+.30)/2<1.005. All endpoint arithmetic rational.

For S→0, χ→∞, necessarily
$$
 \liminf [\sqrt{U_*/S}+\epsilon/(48S)]\ge d.
$$
If U_*=o(S), the required actual ε/S lower ratios are 1.20, .72, .384, .096 respectively on the above four mass windows. If the two actual static U_*, ε are O(1/V), then χ is bounded even through −.30 for a continuous candidate. No such actual bounds proved here.

## Two-polynomial negative-square fee (additional independent derivation)
Define p1=W, α=EW³/S, p2=W²−αW−S, M2=E p2². The nondegenerate smooth finite-volume q marginal gives S,M2>0. The polynomials orthogonal and E[b p1]=−1/V, E[b p2]=α/V. Therefore
$$
 E(b-Y/(12c))^2\ge
 \frac{(-V^{-1}-E[Y W]/(12c))^2}{S}
 +\frac{(\alpha/V-E[Y p_2]/(12c))^2}{M_2}.
$$
Subtract β times this exact lower from the static signed M upper criterion. It pays predictable Y without full density inversion. It uses equal-time original polynomial moments, not a fitted conditional mean upper from bins. Sample substitution remains a diagnostic; no independent uniform scaling proof. Actual reaction covariance and remaining conditional-power debt still decisive. First gate OPEN.
