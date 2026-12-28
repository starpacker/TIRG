# 原 M1：任意固定其余模式时 exact eigenshell 梯度性，真实条件流/Fisher 及 R3 数值价

Pure mathematics; actual physical normalized generator L=D Δ+b·∇ with D=1/V, original engineering R3 D=1 when computing original current certificate. No physical acquisitions, paths, confirmation or calibrated branch transfer. E exact Laplacian eigenshell K=K*I, x all other retained Fourier modes, y shell E, φ=x+y. Unlike prior finite bounded low background assumptions, x arbitrary fixed rest including high-ish modes. Shell clamped gradient does not imply actual true conditional invariant. This directly identifies inter-shell curl as the only source exchange, not aggregate Jp proof.

## 1. Exact clamped reversible shell, arbitrary fixed rest

Original active vertex B=g P|∇φ|², K=−Δ_phys (or engineering with corresponding g). Real basis e_i and derivatives:
    ∂_j b_i−∂_i b_j = 2g(K_j−K_i) ∫ φ e_i e_j,
(passive gradient curl zero, active computed by real spatial IBP). All equal-K pairs have zero curl. At fixed x, exact shell drift gradient of
    U_E(x,y)=U_pass(x,y)−g K*/6 ∫ y³−g/2 ∫(Kx)y²−g〈P_E|∇x|²,y〉.
Self y active gK*/2 P_E y² (product rule); cross g P_E(y Kx) since [P_E M_x P_E,K_E]=0 for constant K*; pure-rest forcing constant in y, exact linear potential. No truncation of x³ needed (included original U_pass), no assumption pure-rest sums avoid H. Fixed arbitrary x, finite-R quartic confining yields finite clamped Gibbs ν_E(y|x)∝e^{−U_E/D}, reversible. Hess lower conditional c_E(x)≥K*+r−g²K*²/(2u)−|g| ||(K−K*)x||∞ where useful, but may fail positivity for arbitrary x; reversibility doesn't require this gap. Full active model retains curl between different K shells, not globally gradient.

## 2. Exact true conditional density equation and signed inter-shell Fisher

True stationary joint ρ(x,y)=ρ_X(x) ν_E(y|x) h(x,y), ∫ν_E h=1. Actual stationary current v=b−D ∇logρ is divergence free. Since shell b_E=−∇_E U_E,
    v_E=−D ∇_E log h.
Full stationarity div_X(ρ v_X)+div_E(ρ v_E)=0 gives exact conditional nonhomogeneous reversible elliptic equation
    L_E^ν h=F_x := div_X(ρ v_X)/(ρ_X ν_E),
    ∫ν_E F_x=0,
where L_E^ν=D ν_E^-1 div_E(ν_E∇_E). The last compatibility is rest marginal stationary divergence of ρ_X Eρ(v_X|x). In particular clamped ν_E equals actual conditional only when true rest flux divergence identically zero (at least as conditional distribution). No neglect of cross term.

For fixed x and compact tests f, D∫ν_E ∇h·∇f=−∫ν_E f F_x. With log h, localize and use finite-R true quartic tails/score regularity as previous actual proof (or keep identity in form sense if integrability missing). Then global integration yields
    D Eρ |∇_E log h|²=Eρ v_X·∇_X log h,
    Eρ||v_E||²=D Eρ v_X·∇_X log h.
Thus conditional high Fisher exactly paid by real signed rest probability flux. If testing h−1 legitimate, D||∇(h−1)||²_ν=−〈h−1,F_x〉_ν; otherwise truncated weak form. This identifies conditional H^-1 relative flux (need density ν, not full field gap). A positive conditional spectral gap yields corresponding centered χ² control of h−1 via inverse, never by clamping alone. Finite-R comparison ν common quartic tails for each x; no uniform high conditional weighted Fisher integral asserted.

## 3. Isolate only true mixed-shell curl in covariance; exact mean force discrepancy

Let β_X=b_X+∇_X U_E. For derivatives in y, since ∇_E U_E=−b_E,
    D_y β_X=∂_y b_X−∂_X b_E=2g(K*−K_X)P_X M_φ|_E.
Therefore exact finite polynomial
    β_X(x,y)−β_X(x,0)=2g(K*−K_X)P_X(x y+y²/2).
Any rest-only β_X(x,0) cancels in conditional covariance; not claimed to be globally gradient (rest may contain further inter-shell circulation). Conditional score derivative
    D∇_X log h=β_X−v_X−D∇_X logρ_X+D∇_X log Z_E,
Z_E(x)=∫e^{−U_E/D}dy, ∇ log Z_E=−D^-1 Eν ∇_X U_E. Conditional mean ∇_X log h=D^-1(Eρ_E∇_X U_E−Eν∇_X U_E). In terms bar v_X=E[v_X|x], split covariance:

    **E||v_E||²+E Var(v_X|x)
      =E Cov(v_X,β_X|x)
        +E_x[bar v_X·(Eρ_E ∇_X U_E−Eν_E ∇_X U_E)].**

This is exact consequence of previous signed Fisher identity, and gives ≤.5 Varβ_X + mean-force discrepancy after absorb .5 Var v_X. Explicit beta variance contains true inter-shell spectral factor (K*−K_X), high-rest product x y and y². Same-K terms vanish exactly; nearby bands suppressed only in those coefficients, not whole sums (far rest modes remain). No automatic small conditional variance using K* shell density; need actual conditional weighted high-rest moments and mean-force discrepancy actual ρ−ν. In particular static mean calibration doesn't set bar v_X=0. This is a concrete exact conditional intershell payment rather than global generic norm or assuming clamped stationary conditional. It can be specialized to directional tests, but current equation alone does not establish critical K_t/hidden sign cancellations.

## 4. Existing original R3 actual shellwise conditional KL/Fisher prices

Original H0 r=u=1,g=.02,123 modes, engineering D=1. Exact archived univariate weighted Bernstein38 certificate `starpacker/TIRG` commit 2f1f0611 (`goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/weighted_bernstein_contraction/ACTUAL_R3_STRONG_CONTRACTION_AND_FIELD_CALIBRATION_ZH.md`) proves actual Db_sym≤−rI−.1792 K, after complete square (ε→1 limit of verified .8208 coefficient). This algebra independent of H and valid same original R3 g,u,r. Restrict real increment to any exact eigenshell, where actual clamped b_E is gradient, so for **all fixed arbitrary rest x** ν_E Hess≥η_E=1+.1792 K*. Therefore true clamped conditional LSI (not actual conditional gap) prices
    E_x KL(ρ_E|x || ν_E|x)≤ (1/(2η_E)) Eρ ||∇_E log h||²
                          =(1/(2η_E)) Eρ ||v_E||².
All density comparisons use actual old original H0 source certificates: v_k=U_k+T_k. Exact small Wick U_k² (complex norm squared), true g4 center/radius intersect sigma, actual T_k L2 from recovered density_odd_center center.json shell μ2 and global nonlinear correction .015918660718898639245/√n_K, same as original prior transfer proof. Cubic symmetry maps each relevant lattice shell orbit (K9/18/45 one orbit each); sum over oriented complex ±k equals real Parseval shell dimension n_K. No extra factor2. T norms not assumed independent, triangle squared valid. Exact directed results:

| exact K shell | real dim | η_E | U row L2 upper | T row upper | mean cond Fisher / E||v_E||² upper | mean conditional KL upper |
|---|---:|---:|---:|---:|---:|---:|
|9|6|2.6128|.211688242548|.017407214507|.314908370658|.060262624514|
|18|12|4.2256|.150934226617|.010468576304|.312610377486|.036990057920|
|45|24|9.064|.068279101159|.006146373974|.132939632364|.007333386605|

These are genuine actual conditional relative Fisher and averaged KL (with true ρ_X, arbitrary rest). No inference conditionwise small, uniform critical family, hidden sign posterior conditioned camera, or finite-gap arrow KL. High K45 lower numerical average relative discrepancy here, but cannot extrapolate across R or claim sign covariance. Mean force discrepancy in §3 needs conditional expectations of high-weighted ∇_X U and actual bar v, not paid by these mean KL alone. Exact fractions in R3_EIGENSHELL_PRICE.json, reproducible eigenshell_price.py with old original density arithmetic only. No physical acquisition.
