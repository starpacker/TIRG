# Routed sharp thin-shell intersections: exact leading area with BOTH inner and outer masks

The boundary conditional covariance inverse polynomial expansion in tirg_actual_boundary_toeplitz_reduction requires simultaneous membership of a fixed path of high momenta in a shell of fixed radial thickness, not just union of lost outer caps. This is pure geometry at the original sharp radius, no changing actual cutoff or physical moments.

Let B_{R,w}={n∈Z³: R−w≤|n|≤R}, w>0 fixed (use inclusion convention on endpoints, leading coefficient unaffected). Let S finite fixed integer routed shifts, include 0. For continuous angular weight a,

    **R^-2 Σ_{x: x+s∈B_{R,w} ∀s∈S} a(x/|x|)
       → ∫_{S²} a(ω)[w−(max_{s∈S}s·ω−min_{s∈S}s·ω)]_+ dΩ.**

For additional fixed sharp outer-only constraints, append their lower radial inequalities below (not shell upper ones). The formula shows explicitly that temporary walks can lose thin-strip overlap at leading order; even cyclic loops with same outer union may have different width effects if the full routed sets differ. No fixed-cap approximation for a path shift of magnitude O(R).

## 1. Thin-shell angular/radial weak lattice measure

For smooth angular a and smooth compactly supported radial-window b, define F_R(x)=a(x/|x|) b(|x|−R), smooth compactly supported away origin for large R. Then
    Σ_{n∈Z³} F_R(n) = ∫ F_R(x)dx + O_{a,b}(R),
so normalized leading is ∫ a dΩ ∫ b(t)dt.

Elementary proof by Poisson summation. For nonzero reciprocal integer k, polar Fourier integral at radius r∼R:
    ∫_{S²} a(ω)e^(−2π i r k·ω)dΩ
       = ∫_{−1}¹ A_{hat k}(u)e^(−2π i r|k|u)du,
where A is azimuthal average of a around axis k. Smooth a gives A smooth through u=±1 with uniform derivative bounds in direction: Taylor a in local Cartesian pole coordinates, azimuthal integration cancels odd total transverse powers and even powers are polynomial in 1−u²; take arbitrarily many terms and smooth remainder. Away poles uniform compactness/rotations. Integrate by parts N times in u. Boundary terms are finite expression with coefficients bounded uniformly, phases exp(±2π i r|k|) times powers (r|k|)^−j, j≥1; remainder bounded C_N(r|k|)^−N. Radial integration of each boundary term multiplies by r² b(r−R). Repeated integration by parts in r on fixed support gives O_M(R^{2−j}|k|^{−j−M}) for any desired M (derivatives of r factors only improve R scale). Sum over integer k≠0 for M≥4, N≥4: leading j=1 total O(R), remainder O(R^{2−N})Σ|k|^-N. Poisson identity applies to smooth compact support F_R; k=0 volume term. This proves actual shell weak measure for smooth separable test, not by assuming unproved O(R) lattice ball discrepancy. Approximate continuous angular/radial tests uniformly by finite sums of separable smooth functions on compact window; total normalized mass bounded by same smooth majorant. Weak limit is dΩ dt. Indicator sets with boundary of zero product measure follow from weak convergence/continuous approximation; no uniform rate asserted for arbitrary indicator or weights depending on R.

## 2. Routed constraints translate to radial inequalities

Put δ=R−|x| and ω=x/|x|. Uniformly for bounded δ and fixed s:
    |x+s|−R = −δ + s·ω + O_S(R^-1).
Each shell membership x+s∈B_{R,w} is therefore s·ω+o(1)≤δ≤w+s·ω+o(1). Actual 0∈S makes δ∈[0,w] for retained points. For a finite routed path, common admissible interval is
    max_s s·ω ≤ δ ≤ w+min_s s·ω.
Its length is exactly displayed positive part. The boundary graphs δ=s·ω or w+s·ω have zero dΩ dδ measure, so weak convergence with vanishing error brackets proves the formula. For additional outer-only shifts S_out, lower bound becomes max_{s∈S∪S_out} s·ω, upper still w+min_{s∈S} s·ω. Similarly inner-only constraints add only upper thresholds. This is a full band analogue of the outer lost union cap h_S(ω), derived independently.

## 3. Direct use and limits

Polynomial approximation to actual conditional positive mean Hessian inverse on boundary has finite fixed momentum walks. For each trace term closing in momentum, all intermediate index constraints can now be priced by this correct shell intersection coefficient, with extra actual outer masks as above. This resolves the geometry of an actual reduced deterministic-in-conditional-field operator; coefficients still contain true random conditional f_K Fourier moments and low score weights. It does not prove their signed sum cancels |k|. Conditional mean covariance and actual fixed-drive high–low feedback are outside this geometry. If K or polynomial degree grows with R, above fixed-S limit does not automatically give uniform rates. For directional supports depending on R or p+r=x−q with displacement O(R), separate lens analysis is required.

Exact integer count check.py verifies example paths at increasing R; continuous angular integration (nominal quadrature) printed only for intuition, proof above is analytical. No physical simulation, no altered fixed physical cutoff, Gate D remains open.
