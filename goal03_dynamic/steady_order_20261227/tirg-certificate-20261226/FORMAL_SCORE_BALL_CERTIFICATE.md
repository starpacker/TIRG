# Unchanged stationary comparison law: tighter relative-entropy bound
All numbers below are conditional on the original fixed 123-real-mode continuous stationary model, earlier density radius and moment certificates. No stationary movie upper or B lower is changed by this result alone.

## Gradient orthogonality
Use the original Hodge notation A=T+P, Q*=ι_C K+ι_P(H+K). Let S,T3 be the exact Gaussian Hodge decomposition of the finite **grid-defined** polynomial A3 from third_hodge_rank4.json (rank <=4), i.e. A3=S+δγ T3. Its closeness to the full Q* is not a premise: the complete signed residual below includes Q*−A3. Put F=H+K+T3 and
R0=ι_(C+P+S)(K+T3)+ι_(P+S)H−A3.
Using the old δμ relation directly, v−δμ F=A+S+R0−ι_(A+S)F. All vectors in this identity have finite second moment: the known fourth moment of the physical current and Gaussian polynomial moments bound δμF. A+S is a gradient with finite L²(μ). For any smooth g with finite gradient L²(μ), clip g first to [-M,M], then spatial cutoff at radius R. Gradients converge in L² by dominated convergence and an error ≤const M/R. Divergence-free v−δμF is orthogonal to each compactly supported gradient, hence to A+S. Skew contraction vanishes pointwise. For s=−(A+S) this gives exactly Eμ |s|²=Eμ s·R0. In particular,
||s−R0/2||_{2,μ}²=||R0||_{2,μ}²/4.
This is a ball constraint, not a weighted contraction of the projection. No nonnormalizable reference density is integrated.

## Residual verification
The finite polynomial coefficients of R0 are calculated in euclid_full_residual and entropy_full_residual. For ranks 0–5, each ordered split of input legs and each contracted momentum word is included; factorial[u]factorial[v]/factorial[a] counts ordered Wick contractions. The grid of signed coefficients is 2^-52. A product error including truncation is <6 grid units before contraction; each subsequent 500/q_int rescaling with q_int>=1487 shrinks previous error by <.337 and adds <1. The 12-grid per-product allowance, multiplied by all multiplicities, also absorbs the single nearest-grid subtraction of A3 (at least one product term in ranks0–4). Complete orbit counts are verified against the original independent counting. Prior nine rational multiset word checks cover ranks 2–5 (error/budget <=.01090), ranks 0–4 replay matches archived bins byte-for-byte.
For ranks6/7 only the uncontracted top products C+P+S of field ranks3,4 times K+T3 ranks2,3 contribute. At fixed partition, incoming momentum is determined by the first factor's total input momentum. Jensen over partitions bounds symmetric kernel square by the average of product kernel squares. For subset-size j, the overlap weights are binom(u,i)binom(v,j−i)/binom(u+v,j); convolving unaveraged input subset histograms and dividing by binom(u+v,j) is precisely this bound. Thus no destructive cross term is presumed and no extra incoming-mode Cauchy factor is missing. Independently rebuild the marked external-index orbit and exact one-shot rational masses in audit_euclid_top_independent.py and audit_entropy_top_independent.py. Each verifies all 1,092 momentum bins against the outward archived C result. Independent integer masses are no larger than original sequential upward rounding.
Combined rank6 via Young's inequality, rank7 direct. Four-vertex variance bound and the unchanged L² density radius .4251917227372341 give
||R0||₂,μ <= .008325572125495410659,
||L^-1/2 R0||₂,μ <= .004179756963473831580.
Both bounds use same R0 and same density. No assumption Gaussian law equals μ.

## Actual comparison score and weighted ball
V is the potential for P_high+S. Old actual ν3 comparison score is s+grad V+grad φ. Let W=L^-1, w0=1/.996, w1=1/(.996+.610*9). Exact Gaussian mass/variance calculation formal_score_weighted_cross.py gives V weighted gradient RMS zero ≤.008050342765727540844 and other ≤.005511104306801884853. Write c=grad V+R0/2, e=s−R0/2. Then ||e||₂≤R/2, ||c||_W≤sqrt(v0²+v1²)+Rw/2=:cmax, and ||c_zero||_W≤v0+Rw/2=:c0.
For λ>w0, completing the square gives w(c_i+e_i)²≤λ e_i²+[λ/(λ−w)]w c_i². Summing,
||c+e||_W² ≤ λR²/4 + λ/(λ−w1)cmax² + [λ/(λ−w0)−λ/(λ−w1)]c0².
The radial stabilization score bound .000025373336605667906 is divided by downward sqrt(.996)≥.99799. Choose exact λ=3483/1000. Applying original ν3 anisotropic LSI with constant one and exact rational outward square roots in certify_formal_score_ball.py yields
D(μ||ν3) <= .000122430 nat.
This is 50.48% lower than the preceding .000247239831897283235. All comparison parameters remain unchanged, so the same ν3 density weights and normalization bounds are valid; only the static KL fee can be replaced. Conditional on the same original mathematical assumptions, this is a static entropy improvement, NOT I_A<I_B or a Gate D claim.
