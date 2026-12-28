# 原物理 β 与 pure J eigenfield 的 exact gradient relation：弱 gu 非局域证书的有号迁移与 λ chart 条件

区分两个 quadratic source（原研究 chart 与固定驱动）：
 β=P|∇φ|²，Fourier coefficient (K_i+K_j−K_k)/2 for i+j=k;
 V_J=2P(φΔφ)=−2P(φ Kφ), coefficient −(K_i+K_j);
 V_λ=−P|∇φ|²−2P(φΔφ), coefficient +(K_i+K_j+K_k)/2.
本文件只做 exact source mapping 和真实 weak-u static tangent，未证明临界 eigenfield normalization。β physical fixed-drive direction vs pure J 不要混称。

## 1. Actual gradient relation valid any potential and cutoff

Define C= (1/2)∫X² KX. On retained real Fourier Hilbert ∇C=P(X KX)+(1/2)K P(X²) with symmetric coefficient (K_i+K_j+K_k)/2, since K selfadjoint and cutoff commutes.
Thus
 **V_λ=∇C,  V_J=−β−∇C.**
For every exact passive Gibbs μ_u, weak active stationary score s_B solves L_u s_B=div_{μ_u} B, v_B=B−∇s_B=P_sol^{μ_u} B (unit engineering diffusion). By linearity and gradient exactness, up to normalization constants,
 s_λ=C, v_λ=0,
 **s_J=−s_β−C+const, v_J=−v_β.**
Therefore derivative in u of nonconstant score satisfies **∂_u s_J=−∂_u s_β+const** (C fixed), whether passive quartic u positive or Gaussian base. In particular actual weak-gu tangent lattice result for β directly transfers with opposite sign to pure J. This is stronger than analogy across different active vertices. If physical r/H calibration also changes along u, gradient additions carry separate score terms; exact projected v relation remains for fixed primitive chart.

The exact OU connected g² b,c power support for original β has zero-mode input killed. For V_J, zero inputs do not vanish, so support theorem allows 0 in addition to b±c. Do not silently drop zero-mode from pure J competitor; independent field/mass calibration might alter its contribution but must be verified. Our strict weak-gu residual transfer via v_J=−v_β does not rely on dropping it.

## 2. Exact requirement on a bare λ-like chart adjustment at u=0

The exact lattice ledger certifies nonlocal static score residual coefficients r_tri for β after common cubic subtraction:
short triad b,c,b−c Ksum=72;
long triad b,c,b+c Ksum=180.
Pure J residual coefficients are −r_tri (local common shift sign accordingly). The local scalar C gives ordered neutral cubic coefficient (K_a+K_b+K_c)/6 because ∫X² KX ordered polynomial symmetrizes one K leg; C factor1/2. Thus C coefficient short=12, long=30.

Suppose, ONLY as a mathematical diagnostic, one wants to represent both residual pure J static derivative scores by a common local cubic constant plus t C:
 −r_short = c0+12t,
 −r_long = c0+30t.
Then necessary **t=−(r_long−r_short)/18**.
Using protected ledger intervals:
|positive-m reference| necessary t interval (outer rounded) |
|---|---:|
| m=2.974 | [−.045054,−.020815] |
| m=2.9078145815721927 matched | [−.045075,−.020849] |
Exact endpoints follow from rational intervals in verify.py output, not fitting times or nonzero-u dynamic data. These intervals are not a determination of physical p_R, because actual p relates renormalized operator mixing, and static calibration mass/field may add distinct directions. They give a falsifiable source-level comparator: an independently determined bare chart coefficient outside this interval cannot absorb both low triad static pieces into one local constant and this gradient operator. Even if inside, satisfying two low triads is insufficient for all other external charges; the full renormalized residual along scaled fixed triads grows Θ(|a|) rather than quadratic |a|², so one common constant+one local quadratic derivative coefficient cannot represent all charges.

## 3. Scope for Gate D

Pure J has nontrivial static score despite being the current-carrying physical eigenfield at one-loop; exact v_J=−v_β makes this distinction explicit. The static weak-gu residual is not automatically the full finite-h time-odd response. Remaining actual terms include dynamic quartic insertion, v_J correction, stationary/current mixed pairing and actual finite-drive nonlinear remainder, independent physical p normalization. Original u=1, critical r scaling, frozen h=.004 not reduced to these positive-m tangent calculations. Gate D NOT PASS, no new physical integrations.
