# Deep J0 window certificate for actual scalar-history reconstruction
Original continuous M1, zero external field, fixed drive. The earlier deepest window −.234≤τ≤0 controls K_m for the fixed actual mean m; it cannot be used for arbitrary copy u. For the path reconstruction we need the uniform-in-u restoring lower J0=τ+A/6+q²/24. POWER established this to τ≥−.21. This independent conservative modification extends J0 to τ≥−.222, with any fixed polynomial rare-tail exponent and d=.00005.

## 1. Same rare-path score inequalities, altered rare event only
In POWER_ZH.md the low-window test weight is already based on bar J0. Keep that test. Add the q²/2 Itô equation and nonzero-mode q e_i score tests of AUDIT_DEEP_ZH.md §2. They do not depend on using K_m rather than J0: both cutoffs are quadratic and have the same bounded weighted-path derivative argument. Under the hypothetical low-window cutoff at D0, let μ=E_*q, p=E_*q², X=E_*A, z=X+p, Λ=τ+z/6. In place of (A), use the exact J0 constraint:
$$
 X\le6(t+D_0)-p/4,\qquad z\le6(t+D_0)+3p/4,\qquad
 \Lambda\le D_0+p/8,\qquad p\le24(t+D_0),\quad \mu^2\le p.
$$
The actual score lower traces j,b_* and (B),(C) from the deeper audit remain unchanged because they use the true q² and radial equations, not the defining weight other than its admissible regularity.

When μ≥0, j≤X and the J0 inequality give
$$
 p+18\tau+3j \le18 D_0+p/4.
$$
When μ≤0 use the earlier negative-mean upper bound 18t−p−3j. For boxes |μ|∈[l,h], p∈[v,w] use the substitutions X_upper=6(t+D0)−v/4; z_upper=6(t+D0)+3w/4 (clamp the quadratic at 9t); Λ_upper=D0+w/8; positive-mean coefficient upper 18D0+w/4. No use of μ² instead of p is permissible. The rest of the deep.py outward-rational certificate is unchanged.

## 2. Exact calculation
Run check.py with two command-line rational arguments. Output body is archived in RESULT.txt. All accepted leaves have strictly positive gap and upper bounds are outward-rational/integer (same integer spherical-grid and square-root machinery as deep.py). In particular:
- t=.221,D0=.001: 1024 nodes, maximum depth26, lower gap 4×10^-6.
- t=.222,D0=.0001: 776 nodes, maximum depth23, lower gap 68×10^-6.
- t=.2221,D0=.00005: 934 nodes, maximum depth23, lower gap 12×10^-6 (extra numerical margin is small; not needed).
- t=.2222,D0=.00005: certificate fails to close; not a physical counterexample.
Thus the conservative t=.222,D0=.0001 test excludes all low-window limiting moments. As in worker POWER, insert 24 adjacent cutoff thresholds in [.00005,.0001], take the rare sequence ratio method, and choose fixed sufficiently long T then V large. It establishes P(T^-1∫J0≤.00005)≤V^-p for any fixed p. No exchange of T,V and no claim about the τ interval beyond the verified lattice certificate.

## 3. Consequence
The reconstruction theorem in B06_ACTUAL_HIDDEN_HISTORY_SCALAR_RECONSTRUCTION.md now holds with d=.00005 on −.222≤τ≤0. The older stronger d=.001 remains available on −.21≤τ≤0. The fixed-m K_m theorem remains −.234≤τ≤0, separate from this J0 result. This does NOT bound the current variogram or settle original fixed-drive criticality; it establishes the causal reconstruction/observable reduction on a deeper genuine mass window.

Upstream code and proof are pinned to a27605f168881a6725614e34f54bdbd9035225f5, round5/power/deep.py, POWER_ZH.md and AUDIT_DEEP_ZH.md. No new physical acquisition, confirmation set or changed protocol.
