# Retaining the internal Fourier momentum in the fourth Hodge price

The true original continuous stationary law, score ball, cameras and protocol are unchanged. The remaining obstacle in the fourth Hodge construction is the action of its degree-four/five two-form T4 on the known polynomial gradient G. Earlier transfer priced the whole tensor product, incurring a much larger cost than the actual contraction. We now retain the internal momentum along with the contracted Gaussian input legs. This is an auxiliary analytic bound; no new physical observation or acceptance.

## Shifted contraction lemma

Work in standard Gaussian coordinates after whitening each Wick leg by q_k^(-1/2). Complex Fourier representations are unitary for the real coordinate Hilbert norms. For a rank-d two-form T and rank-e vector G, let a be the number of Wick contractions. The unsymmetrized tensor with free legs x,z of sizes d-a,e-a is
`A_i(x,z)=sum_{j,y} T_{ij}(x,y) G_j(z,-y)`,
where y contains a contracted legs. Conservation of Fourier momentum is sum(x)+sum(y)=i-j and sum(z)-sum(y)=j. Consequently p=j+sum(y)=sum(z)=i-sum(x). For each p, reorganize T as a matrix with rows (i,x) and columns (j,y), and G as a matrix with rows (j,y) and columns z. Distinct p occupy disjoint blocks. Frobenius submultiplicativity on each block gives

    ||A||_F^2 <= sum_p [sum_(i,j,x,y: j+sum y=p)|T_{ij}(x,y)|²]
                       [sum_(j,z,y: sum z=p)|G_j(z,-y)|²].

The second factor is the previous G subset-momentum distribution for e-a legs; first factor is the new shifted distribution for a legs. For a=0 the internal index is fixed by z, and the bound on the unsymmetrized tensor is an equality if all labels with nonzero coefficients are retained. For a>0 this is a block Cauchy bound, not a signed coefficient result. Symmetrization contracts the norm and the Wick product factor is binom(d,a)binom(e,a)a!. Terms with the same remaining rank combine by the triangle inequality before summing orthogonal rank squares.

## Subset mass and fourth moment

For any b free T and c free G legs, ordinary Cauchy across (j,y) bounds the squared mass at combined subset momentum r by the convolution of their ordinary marginal-momentum masses. Full symmetrization averages all choices, with weights binom(d-a,b)binom(e-a,c)/binom(d+e-2a,b+c). The independent block total bounds each individual subset mass as well. Instead of explicitly forming the expensive full convolution, apply Young/Cauchy pointwise: ||T*G||_infty <= min(||T||_infty||G||_1,||G||_infty||T||_1,||T||_2||G||_2). These maxima and the new total rank masses bound the pairwise subset dot products in the existing exact four-vertex Wick fourth-moment majorant. Both total and subset bounds must use per-oriented-momentum normalization, not orbit totals.

As a secondary route, group T columns and G components by their common physical shell and bound each action via the original subset transfer; sum the shell L2 fees. This intentionally ignores interaction between different shells and may not improve the final price.

Native code reuses the complete signed R0 coefficients and grid allowances from the independent rank-six audit. The shifted and shell bin sums are checked against the previous unshifted form mass and all original orbit counts. Independent integer tensor tests cover 65 small examples, multiple ranks and all contraction counts, the shifted block norm, per-subset convolution, and symmetrization. This tests the algebra, not the original coefficients. If the final true-law upper still exceeds the prior score ball, retain the prior model and report the pricing failure; no effect on KL or Gate D.

## Complete numerical replay (03:56 Shanghai)

Both rank-five and rank-six signed source orbits were enumerated. All new bins sum exactly to the previous outward unshifted mass. The shifted Gaussian action-square upper is 1.129058685663e-6, versus 7.729504825004e-6 under the earlier whole tensor-transfer bound (6.85-fold smaller). This is a genuine auxiliary norm improvement. The fourth moment, however, remains dominated by the old upper 1.24558197482788e-7: the new standalone Young/four-vertex upper 3.412573481725e-6 is weaker. The physical action L2 upper remains .012295949322774 and the candidate score-ball radius .007853947876564, worse than .003277551862012. The separate shell-split action is also worse (.013405117138921). **Fourth Hodge true-law price still FAIL; keep the current strict score ball unchanged.** This is not a new camera KL endpoint. Next step should retain joint (internal shifted momentum, selected free-subset momentum) or exact signed action, rather than repeating the unstructured fourth-moment bound.
