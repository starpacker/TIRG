# Sharp outer cutoff with simultaneous fixed routed shifts: union/overlap surface coefficient

This pure lattice geometry extension is needed before adding actual connected six-point coefficient rows. It is not a physical moment estimate, no change of hard cutoff. B_R integer spherical cutoff, finite fixed shift set S⊂Z³ contains 0. L_S={x∈B_R : ∃j∈S, x+j∉B_R}; h_S(ω)=max_{j∈S} j·ω (nonnegative). For any fixed continuous angular weight a on the sphere,

    R^-2 Σ_{x∈L_S} a(x/|x|) → ∫ a(ω) h_S(ω) dΩ.

## Proof
For a single integer j=d v, v primitive, project lattice lines parallel to v. The 2D lattice projected covolume 1/|v|; each line loses its final d points, except lines close to rim (o(R²)), as in the exact unweighted loss proof. On projection disks away from arbitrary thin rim, rescaled last points converge uniformly to the outward hemisphere endpoint. Riemann sums over fixed mesh projected lattice yield the projection disk integral with density |v| d, then projection area Jacobian (v/|v|)·ω gives (j·ω)_+ dΩ. Rim contribution bounded by annulus count, then shrink thickness. The result is weak convergence of angular loss measures for fixed j, not a uniform rate for arbitrary angular weights depending on R.

For finite S, partition sphere by which fixed shift has largest j·ω. Outside neighborhoods of tie great circles the maximizing shift also maximizes |x+j|²−|x|²=2 x·j+|j|² for sufficiently large R on the lost surface. Thus union event there equals the maximizing single-shift cap. Excluded neighborhoods have small total asymptotic mass by sum of the single-shift weak limits; shrink them. Limits yield the integral of max, not sum. Fixed smooth radial weight of scale R^-2 contributes its scaled boundary value as in prior single-shift theorem.

## Two shifts and planar loops
For a fixed EVEN angular weight a (not necessarily isotropic), define C_a(v)=∫ a(ω)(v·ω)_+ dΩ. Using reflection and max(0,x,y)−min(0,x,y)=(|x|+|y|+|x−y|)/2, exact union and intersection coefficients:
    C_union(j,k) = [C_a(j)+C_a(k)+C_a(j−k)]/2,
    C_overlap(j,k) = [C_a(j)+C_a(k)−C_a(j−k)]/2.
For unweighted a=1, C(v)=π|v|. The overlap is generally leading order R², not negligible. For an unweighted finite planar set S, choose plane containing S; integrate sphere by in-plane angle and out-of-plane polar angle, yielding (π/2) ∫ h_{conv S}(angle) dangle. Cauchy's perimeter identity (valid polygons by edge-length projected-width integration) gives π/2 times planar convex-hull perimeter, with degenerate segment perimeter twice length. Thus closed three-edge loop {0,j,j+k} has scalar surface π/2 (|j|+|k|+|j+k|), invariant under cyclic/reversal reorder of fixed triangle edges. Equal scalar weights are necessary to transfer this identity to signed source rows.

Original A neutral four-edge multiset a,c,−b,−b, a=(1,0), b=(1,1), c=(1,2), a+c=2b. Two distinct cumulative loops:
    (a,c,−b,−b): {0,a,2b,b}, hull perimeter 1+sqrt5+2sqrt2.
    (a,−b,c,−b): {0,a,a−b,b}, hull perimeter 2+2sqrt2.
Leading union losses differ by π/2(sqrt5−1) R². Hence even equal scalar amplitudes do not give an automatic common geometric coefficient across all four-edge time placements. This does not assert the actual connected dynamic moment reduces to these loops; first extract actual routed mask incidence. Exact lattice checks of fixed shift union/overlap and loop examples are deterministic geometry sanity checks only.

## Actual use and limits
Direct high mixed Hodge scalar row after antisym is difference of TWO separate single-mask branches {0,j} and {0,k}, not a simultaneous union. Do not introduce nonexistent retention of ambient φ² output (product can reach 2R). Connected radial paired class p+r=x−q generally has variable shift O(R) and lens volume O(R³), outside fixed-shift formula for that internal p. The weighted actual high score/connected six-point source is not automatically an even angular weight at fixed q: spatial conjugation changes q too. To attach leading surface amplitudes, need actual regularity/profile or signed sector moment envelopes; the geometric lemma alone cannot show full nonlocal |k| cancellation. It gives exact incidence rules and explains why common-perimeter cyclic cancellations cannot be assumed for different four-edge classes. Gate D remains open, no physical inputs changed.
