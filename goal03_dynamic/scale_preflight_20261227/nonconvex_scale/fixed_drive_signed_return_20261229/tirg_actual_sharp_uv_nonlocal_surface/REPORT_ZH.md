# Sharp spherical Fourier cutoff: rigorous lattice surface coefficient of the actual Hodge scalar-ledger term

The actual passive high-index Hodge Schur decomposition isolates a scalar Gibbs Schwinger–Dyson term plus true sextic/score-gradient residual. This page makes the geometric surface coefficient of the scalar part precise, without replacing actual Gibbs moments by Wick. It is a contribution to one actual source ledger, not a total current sign or a proof of critical Jp. Fixed integer low charges j,k; B_R={n∈Z³:|n|≤R}, sharp outer Fourier cutoff, H_R={ηR≤|n|≤R}, fixed 0<η<1. Same original spherical geometry.

## 1. Lattice loss under a fixed integer translation, elementary exact asymptotic

For arbitrary fixed nonzero j∈Z³ write j=d v with primitive v and positive integer d. Partition Z³ into lattice lines parallel to v. Their orthogonal projections form a rank-two lattice Λ in v^⊥, covolume 1/|v|: choose an integer unimodular basis v,w1,w2, then volume1=|v| times projected parallelogram area. Projection disks contain πR²|v|+O_v(R) lattice points; the estimate follows by covering with fixed bounded fundamental cells, boundary annulus of width O_v(1), no deep sphere-discrepancy assumption.

On each line the integer intersection B_R is a consecutive integer interval. Shifting by j loses exactly min(d,n_line) points where n_line is its number retained. For projections at distance ≤R−C_v,d from origin, chord length ≥2√(2RC−C²) grows, hence every such line has ≥d points for sufficiently large R regardless of lattice phase. Exceptional projected lines in annulus width C number O_v,d(R). Therefore
    **# {i∈B_R: i+j∉B_R} = πR²|j|+O_j(R).**
The same holds restricted to H_R because all lost points have |i|≥R−|j|>ηR eventually. j=0 has zero loss exactly. Crucially the leading coefficient is Euclidean |j|, not a quadratic |j|² or a cubic lattice orientation-specific prefactor.

## 2. Weighted translated shell difference

Take f_R(x)=R^−2 F_R(x/R) on a neighborhood of fixed annulus η≤|x|/R≤1, with F_R radial and uniformly bounded C² through boundary, no need convergence as long as boundary values tracked. Then
    S_j = Σ_{i∈H_R, i+j∈B_R} f_R(i+j).
For complete symmetric H_R, pairing i↔−i cancels the first-order shift term exactly. Taylor second difference gives Σ_H[f_R(i+j)−f_R(i)]=O_j(R^−1) since D²f_R=O(R^−4), |H_R|=O(R³). All lost points i+j outside ball are within O_j(1) of radius R, so f_R(i+j)=R^−2 F_R(1)+O_j(R^−3). Combining exact lattice loss yields
    **S_j−S_k = −π F_R(1)(|j|−|k|)+O_{j,k}(R^−1).**
This is a genuine finite-shell surface term from the hard outer support. It would disappear at this order for a smooth taper, but the physical original cutoff is sharp and cannot be changed to earn a cancellation.

## 3. Apply to only the scalar actual Gibbs SD piece

Actual mixed high Hodge primitive has leading common radial coefficient
    m0(x)=−2K_x/(2K_x+3 m_R), K_x=9|x|²,
where m_R is analytical comparison stiffness parameter, not actual mass. Actual high x SD scalar term proportional to E[X_q Q_kj]/(K_x+r_R), with q=k+j and arbitrary low antisymmetric Q (including actual score times low trial). In the scalar coefficient product,
    f_R(x)=m0(x)/(K_x+r_R),
F_R(z)=−18 |z|² /[(18|z|²+3m_R/R²)(9|z|²+r_R/R²)].
On safe shell with denominators uniformly away from zero, derivatives bounded if scaled reference/actual mass are bounded. Section 2 gives exact leading deterministic radial mask difference:
    Σ_x [(1_{x−j∈H_R}−1_{x−k∈H_R}) 1_{x∈B_R}] f_R(x)
      = [18π /((18+3m_R/R²)(9+r_R/R²))] (|j|−|k|)+O(R^−1).
This is the *mask-leading radial part*, not the whole coefficient difference: shift-dependence m_{x−j,j}−m0(x) can contribute bulk O(R^-1) under symmetric pairing, and restricted boundary O(R^-1) because each coefficient shift is O(R^-1) times size R^-2 on O(R²) strip, subject to actual safe denominator assumptions. The scalar SD piece itself multiplies actual E[X_q Q_kj] and physical u_R; no uncertain statistical Wick factor. If u_R∼R, leading remaining term can scale as u_R times actual low expectation.

The tensor (|j|−|k|) has exactly the curl-index shape of the nonlocal quadratic vector field −2P(φ |∇| φ), up to constants/physical scaling; for −2P(φ Lφ) with L Fourier multiplier, exterior derivative coefficients 2(L_j−L_k)X_{−j−k}. Therefore this boundary contribution is NOT merely an isotropic scalar mass shift. It is a possible distinct nonlocal operator-mixing ledger contribution. No claim it survives the full actual Hodge Schur/score gradient/sextic SD terms; they may provide essential cancellations. The source-specific true static score Q=s_J P_C produces an additional SD high score derivative, not paid by scalar geometry. This proves why dismissing all high-column terms as isotropic can be incorrect for sharp cutoff, while isolating a concrete functional form to cancel or independently normalize.

The actual high-shell weighted Hodge/source coercivity and exact SD identity are in the companion agent report. No new physical integrations, confirmation untouched, no altered sharp cutoff. Gate D remains NOT PASS. Numerical check.py enumerates exact arithmetic loss counts for fixed low j over multiple R only as a lattice geometry sanity check, not as physical evidence or a proof of asymptotic by fit.

Explicitly, for fixed j and safe annulus:
    m_{x−j,j} = (−2K_x+36 x·j)/(D0−18 x·j+2K_j), D0=2K_x+3m_R.
Uniform rational expansion gives m_j−m0=(36 x·j+18m0 x·j)/D0+O(R^−2), with leading term odd in x. Multiplication by the scalar SD radial denominator (K_x+r_R)^−1 gives O(R^-3) odd term and O(R^-4) residual. Summing odd term over symmetric H_R is exactly zero; the shifted retained set differs from H_R only in inner/outer constant-width boundary shells of O(R²) lattice points (fundamental-cell volume bound), hence total is O(R^-1). This provides a direct bound for the omitted m_j−m0 scalar term itself under the stated safe annulus assumptions, not just the translated radial m0 piece. Actual weighted sextic and score terms are not radial and cannot use this cancellation without further work.
