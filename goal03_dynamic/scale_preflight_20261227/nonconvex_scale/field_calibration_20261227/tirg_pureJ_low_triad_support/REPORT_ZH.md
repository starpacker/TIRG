# 为什么高壳证明不能单独排除 pure J²：被动 OU 参考的严格有限低三模支持定理

目标原 b,c 不平行非零波矢的 fixed h=.004 power antisym（原独立 detector noise）。本证明针对 quadratic physical source 的 **Gaussian passive OU reference**，不是 actual quartic μpass，亦不认定原纯 J² 系数符号。归档已有 Gaussian matched sign nonzero 和真实小 u continuation；这里从 exact response graph 说明哪类实际物理低模式能够独立贡献，免去误追高壳。

## 1. Stationary formal/analytic weak expansion

Reference dX_k=−q_k X_k dt+g Σ_{i+j=k} C_{kij}X_i X_j dt+noise, q_k>0, real conjugation across ±k, coefficients physical gradient-commutator quadratic (不需指定公式). At g=0 independent charge OU modes Z_k, Wick contractions only k'=−k and arbitrary time lag covariance. Stationary weak derivatives at0 can be defined by causal Duhamel polynomial response (for globally stabilized small g physical admitting local parameter regularity, or use formal reference coefficient only; pure unrestricted quadratic drift global stability nonautomatic). 
 X_k^(1)(t)=∫_{−∞}ᵗ e^{-q_k(t-s)} Σ_{i+j=k} C_{kij}Z_i(s)Z_j(s)ds,
 X_k^(2)(t)=∫ e^{-q_k(t-s)} Σ C[X_i^(1) Z_j+Z_i X_j^(1)]ds,
where expansion X=Z+g X^(1)+g² X^(2). This is exact Taylor coefficient when justified; no new physical dynamics synthesized. Terms spatially charge-conserving.

Power S_k=X_kX_{−k}, expand
 S_k^0=Z_kZ_{−k};
 S_k^1=Z_k X_{−k}^1+X_k^1 Z_{−k};
 S_k^2=X_k^1 X_{−k}^1+Z_k X_{−k}^2+X_k^2 Z_{−k}.
Cross covariance order g² between S_b(t0),S_c(t1) contains three terms Cov(S_b^1,S_c^1), Cov(S_b^2,S_c^0), Cov(S_b^0,S_c^2); order0 independent and order1 odd. Means subtraction removes disconnected Wick pairings. Antisym covariance equals antisym moment since means commute. Independent circular detector power adds independent centered measurement noise conditional on latent state and a constant ν; cross-mode distinct detector noises do not alter cross covariance coefficients, at any h.

## 2. Exact Wick support proof

b≠±c and b,c nonzero. In each remaining connected Wick pairing:

**S_b^1 with S_c^1**: each has 3 leaves, total charge0, at least one cross pairing. Number cross can only be1 or3. If 1, the paired remaining two leaves within each term have opposite charge; neutral sum implies sole cross leaf charge0. Thus each quadratic vertex couples b,−b,0 (or c,−c,0), with no arbitrary extra k. If 3, the OU leaf multisets opposite match. One mandatory leaf in first term is ±b, one in second ±c; b≠±c ⇒ each multiset must contain an inc sign b and c and remaining third charge ±b±c. Every vertex index is in these finite triads.

**S_b^2 from X_b^1 X_{−b}^1 with S_c^0**: both c leaves must cross unless disconnected. They cannot both land in same first-order subtree because their charges sum0 but its output is ±b≠0. One c per subtree; each remaining leaf fixed by output charge, some ±b±c, conjugate pair. No arbitrary high loop.

**S_b^2 from Z_b X_{−b}^2 with S_c^0** (conjugate similarly): b leaf cannot pair c because b≠±c, so both c leaves pair with two of 3 OU leaves of second-order tree. The third must have charge −b paired with Z_b. The only internal quadratic output is sum of two of those three charges, hence either0 or ±b±c (the ±c output leaves themselves fixed). Again all indices finite. Same argument for S_b^0,S_c^2. No other topology at quadratic order. Pure linear drift/field compensation may add stationary zero-mode source; it cannot introduce high charge in this connected power term.

Consequently the complete weak g² connected antisymmetric covariance of original b,c powers at ANY fixed h in Gaussian reference depends only on
 **{0, ±b, ±c, ±(b+c), ±(b−c)}**
intersect retained cutoff; omitted modes contribute exactly0. This set includes hidden very low k such as original b+c=(0,1,0) (depending sign convention), as well as zero. Time integral and derivative response preserve support; no claimed sign cancellation by extending to all times. This is stronger than simply a small Gaussian computed example: no high mode count amplification at this quadratic order for two distinct powers.

## 3. What this does and does not prove about actual critical family

Existing Gaussian matched pure J² coefficient nonzero, true interacting small-u continuation persists, so these finite hidden triads are a concrete competing direction. High-shell Ward/thermal curl positive power by itself cannot prove pure J² exclusion, because its reference competitor already requires NO high modes beyond finite low closures. In actual quartic interacting Gibbs, OU independence/Wick no longer applies: connected cumulants and propagated nonlinearities can couple arbitrary modes, renormalize the coefficients and perhaps cancel some. To prove actual u=1 fixed .004 suppression need actual signed **low effective three-mode reachable kernel** and independent static compensation, not only high shell bounds. One cannot claim actual finite support theorem without further conditional mode-resolvent estimates. Zero new integration, Gate D unresolved.

### 原物理 β=|∇φ|² specialized zero leg exclusion

上述有限支持集合允许一般 quadratic charge-preserving coefficient 的 zero-mode triads。原 β_k∝(K_i+K_j−K_k) X_i X_j, k=i+j 具有更强性质：任何 input i=0 或 j=0 的 coefficient 严格为零。故 S_b^1 的内部 contraction 留零叶的情况必用 zero input，消失；S_b^2 tree 若 intermediate output0，则其下一 active vertex 把该0作为 input，亦消失。独立 uniform field compensation 在纯 OU 只影响 zero mode且同理不能通过该 physical quadratic input进入非零 powers。因此原 special β 的 connected b,c mixed g² coefficient 实际只需 **triads (±b,±c,∓(b±c))**，retained cutoff 交集，不需要 zero mode。这与独立 OU Wick-rank Dyson proof 相符。实际 u>0 时 quartic drift 可让 zero mode 再次参与，不能将此 reference exclusion 应用到真实完整物理 calibration.
