# First gate: actual active thin-shell even field survives a genuinely slow spatial background
2026-12-30. Extension of the true clamped active shell theorem (5e34b730) to nonuniform slow x; not the full original stationary conditional law. This isolates a precise positive field mechanism that is compatible with emergent symmetric slow fluctuations. No new data.

## 1. Frozen bounded slow x and true interacting active shell
H is any complete real nonzero shell inside original |k|/R≥1/2, n=dim H/V small, τ∈[−.234,0]. Let x be deterministic, supported on a fixed slow band with 3 times its bandwidth below the inner shell radius, ||x||∞≤M, ||Dx||∞=ε→0. Then P_H x³=P_H|Dx|²=P_H x²=0 exactly. This last condition matters for the thermal shell zero-mode source.
The true clamped high SDE is the exact original projection
$$
 dy=(-A_Hy-P_H(x+y)^3/18+aP_H|D(x+y)|^2)ds+\sqrt{2/V}dB_H .
$$
Choose comparison OU with positive self-adjoint B_x=A_H+P_H M_{x²}P_H/6, same noise; its true covariance is (V B_x)^−1, not the actual active law. Uniform c≤B_x≤9+M²/6, c=2.016, gives comparison pointwise variance and derivative variance O(n) from original Fourier evaluation vector squared norms ≤dim H (per derivative). Thus Gaussian comparison E||Y||_p^p and gradient moments scale as n^(p/2).

## 2. Exact joint active comparison without sharp Lp projection approximation
With w=y−Y, cubic secant and common noise as in 5e34b730:
$$
 dw= -A_Hw-P_H[(x+y)^3-(x+Y)^3]/18
 -P_H[xY^2/6+Y^3/18]
 +aP_H[2Dx\cdot Dw+2Dx\cdot DY+|Dy|^2].
$$
The first mixed background term costs at most 2aε||w||², reduce c to c'=1.8 for sufficiently small ε. Comparison forcing now additionally includes 2aDx·DY with L²² expectation O(ε² n). All other terms use the previous exact quartic energy budget with c' replacing c; 1/72−1/288−a²/(8c')>0.00366. Joint invariant coupling exists at finite R as before. Consequently
$$
 E\|w\|^2+E\|w\|_4^4\le C_M(n^2+\epsilon^2 n).
$$
Even moment differences, including with bounded weight x, are O_M(n^1.5+ε n) via Cauchy. The hidden cubic comparison expectation vanishes by Gaussian symmetry and its actual mean is O_M(n²+ε²n). None of these statements assumes the actual high conditional law of the full model equals this subsystem.

## 3. Positive even component of the actual uniform generated source
The exact shell contribution to the uniform drift for this slow background is
$$
 F_H(x)=a E G_y-\tfrac16 E\int x y^2-\tfrac1{18} E C_y,
$$
since ∫Dx·Dy=0 and ∫x²y=0 by support. It follows that
$$
 F_H(x)=\frac{a}{V}\operatorname{Tr}[(-D^2) B_x^{-1}]
 -\tfrac16\int x(r) E Y(r)^2 dr+O_M(n^{3/2}+\epsilon n).
$$
B_x=B_{-x}, so the comparison thermal term is exactly odd under x→−x. The active term is even, and since −D²≥1/4 on H and B_x≤(9+M²/6)I,
$$
 \boxed{\tfrac12[F_H(x)+F_H(-x)]
 \ge \frac{a n}{4(9+M^2/6)}-C_M(n^{3/2}+\epsilon n).}
$$
For sufficiently small n and ε this is strictly positive order n for the **true clamped active interacting shell**, uniformly over bounded slow x. Unlike a Gaussian closure, this estimate pays its nonlinear and active errors through the joint dynamical coupling. If x itself has a spatial isometry sending x→−x, the two clamped sources coincide by covariance of the original Laplacian, projection and noise; the sign applies to F_H(x) directly. For a generic background the signed even combination is what is controlled.

## 4. Relevance and missing first-gate step
At a proposed symmetric slow critical fixed point (centered physical order parameter), the leading even field component from a genuinely slow UV-clamped shell cannot self-cancel via its own quartic skewness. To transfer it to the original stationary M1 one must control the actual complement forcing and cross-cubic terms, and account for the critical mean shift and the generated effective interactions under elimination. Slow x sampling from the actual full invariant law is not by itself permission to use the clamped conditional law; full-state transfer was isolated separately. This proves the precise even-source mechanism, not original zero-field nonexistence, fixed-point existence or Gate D.
