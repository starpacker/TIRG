# True three-residual common tensor trial and complete rank-bounded r1 source preflight

Original actual passive R3, original shifted weak driver V=β−42∇∂0 U, same A camera F=X_a X_-b², G=X_c and h=.004 four nonzero time spans, omega=50. No physical integration. Agent3 source pinned by blobs c3b22ce766cb2c1d802d69621cf88bd0329a0ccc (curvature.md) and c3694d8f0d5fb760e7226983d3aa6f407fff9f8d (probe/README.md). All new computations on exact analytic γ Wick polynomial, actual generator applied to polynomial trials without basis truncation. The actual interacting dynamical remainder remains unpaid; no full weak noncancellation.

## 1. Full actual product identity for all three Peano sources

Write A_g=A−gB, B=V·∇, omitting second-order independently reversible source by Agent3 exact cancellation. Let C_g=Bω(A_g) denote Peano multiplier, defined by true A_g² and four finite semigroup values (not spectrum assumption in nonreversible case). Let P_s^g=exp(−sA_g). Define
```
v(g)=Re∫₀∞[(P_s^g F)(P_s^g C_g G)−(P_s^g G)(P_s^g C_g F)]ds,
N(g)=2Re∫₀∞[Γ(P_s^g F,P_s^g C_g G)−Γ(P_s^g G,P_s^g C_g F)]ds.
```
B is a derivation, so diffusion product correction unchanged: A_g(ab)=a A_g b+b A_g a−2Γ(a,b). Integrating in s proves directly
```
r(g)=Re(F C_g G−G C_g F)=A_g v(g)+N(g).
```
Let v_j,N_j,r_j denote Taylor coefficients (factor 1/j! included). Then exact common trial v=v_0,u=v_1,w=v_2 in Agent3 notation satisfies
```
N=r0−Av=N0,
M=Au−r1−Bv=−N1,
J=r2+Bu−Aw=N2.
```
This retains the actual generator and all its feedback. All three residuals reduce jointly to one gradient-tensor kernel, not separate large neutral polynomial inverses. True residuals have not been bounded.

Domain: finite R3 quartic confining drift, globally contractive for sufficiently small |g| (symmetric Jacobian passive Hess≥I plus quartic growth absorbs linear active derivative with O(g²) constant via finite-R positive quartic Hess on unit sphere). Actual μ_g has translation invariance and all finite moments uniformly locally in g, so the nonzero charged F,G,C_gF,C_gG have zero stationary mean. Synchronous contraction against stationary initial start gives exponential decay of polynomial observables in polynomial weighted norms; finite-order spatial derivatives of flow satisfy variational ODE with highest derivative linear damped, lower terms polynomially bounded in trajectory times products of lower decaying tangents. Induction and moment bounds give e^(−cs) times polynomial weights for each fixed required derivative. At g=0, parameter derivatives through order2 are ordinary time-simplex Duhamel with B insertions, each preserving charge, mapping polynomial weighted smooth classes to lower finite differentiability with larger polynomial weight. P_s decay on the charged class and the finite-order bounds just stated give polynomial-in-s times exponential decay; enough initial smooth derivatives are available. The r=0 polynomial A_g² and finite shifted times obey the same finite parameter coefficient control. Thus integrate coefficientwise; can first integrate over [0,S] then send S→∞ with these weighted bounds. No nonreversible spectral gap at critical negative r invoked.

Check of the large polynomial time-derivative part separately: v_pol=Re(F AG−G AF), u_pol=Re(−F BG+G BF), 
```
r0_pol=A v_pol (actual Hess symmetry and disjoint endpoints),
r1_pol+Bv_pol−A u_pol=−2Re[Γ(F,BG)−Γ(G,BF)],
r2_pol+B u_pol=0.
```
The remaining cubic is actual initial-curvature source, not new information or stand-alone bound on true filtered sum. Do not drop it. Bookkeeping of these terms with exponential contributions retains exact signed cancellation.

## 2. Complete reference raw r1 trial: negative

Use γ mass2.5 exact physical modes and exact B row Wick coefficients. For one insertion the r1γ coefficient is minus divided difference Bω[λ_w,λ_right]; exponential values directed by prior exact rational Taylor+geometric tail (fn_history_R3_A_r0_peano/first_source.py, reused read-only). Midpoint coefficients are explicit rationals, interval error tracked separately. Complete r1γ sd=.1406025238518551 (70 rank5 orbits sd .1397082351, four rank3 orbits sd .0158328379); midpoint coefficient sd fee <7.364e−18.

Select v0=Aγ^-1 r0γ base and u0=Aγ^-1 (r1γ+Bv0) restricted to ranks≤3, then evaluate the full ACTUAL generator A=Aγ+D on u0 with every Wick contraction, no residual truncation. Complete polynomial M_ref=A u0−r1γ−Bv0 has sd .139700165894522, 3125 rank5 orbits plus rank1,3. Including top eight rank5 trial orbits (74.03% of reference target rank5 variance) leaves sd .0710695899163, with 24,517 generated rank7 orbits (rank7 sd .00158472747). Both fail .015 before true r1−r1γ propagation error. These are exact Gaussian polynomial norms of these specific trial residuals, not population errors.

Independently true polynomial M_pol=2Re[Γ(F,BG)−Γ(G,BF)] has two cubic orbits sd1.24276946043; simple additional u_corr=−Aγ^-1 M_pol leaves exact actual generator residual sd .11190266020145 (1221 rank5,35 rank3,1 rank1). This also fails; pricing polynomial part without its exponential cancellation is unattractive.

## 3. Tensor N1 reference is small with explicit exact actual correction

At γ, use signed tensor multiplier Φ(x,y)=(Bω(y)−Bω(x))/(x+y). First coefficient in actual-driver g (not passive interaction) of the common N(g) is
```
N1γ=−2 Re Σ_{w∈B F} B_{w,F} ∂[λ_w,λ_F]Φ(·,λ_G) Γ(w,G)
     +2 Re Σ_{w∈B G} B_{w,G} ∂[λ_w,λ_G]Φ(·,λ_F) Γ(w,F).
```
Here the divided difference equals derivative at repeated nodes; sign minus because A_g perturbation is −B. All cross Wick contractions enumerated. Interval calculation directly brackets Φ and derivative using exact BB and Bprime intervals. Entire reference consists of two cubic orbits,
```
sdγ N1γ=.007119180352553076,
coefficient rounding sd≤4.926e−19,
γ N1γ=0.
```
This is already below .015 reference target, ~20× smaller than raw r1. Add u_corr=Aγ^-1 midpoint N1γ to actual exact tensor u=v1; then true M is
```
M=−(N1_actual−N1γ_mid)+D u_corr.
```
Full actual polynomial D u_corr includes 1221 rank5,35 rank3,1 rank1 orbits, exact Gaussian sd=.0001611966796079281. Actual μ norm of centered this polynomial ≤√9.665 times sd. Sufficient remaining condition in the actual measure is
```
||center_μ(N1_actual−N1γ_mid)||₂ ≤ √9.665(.015−.000161196680) ≈ .04613.
```
With explicit score and second-density trials the user must still include their signed corrections; no assumption that the above true difference vanishes. The additional u_corr also changes J by exact B u_corr, mean −.00389857558722469 and sd .00744767982830683 (70 rank4,3 rank2, one constant), recorded and **not omitted**. Need full N2 actual, as well as N0 and signed Peano center with corrected score/ν; no independent proof of .004 noncancellation.

Reproducible artifacts: check.py/LEDGER.json, top8.py/TOP8_LEDGER.json, tensor.py/TENSOR_LEDGER.json. Exact rational variances, midpoint intervals, complete outside retained basis, all math-only. Gate D remains open.

## 4. Complete second driver coefficient of the same tensor reference

In fixed γ, let Φ(x,y) as above. Two insertions into function A_g=Aγ−gB carry positive product of B coefficients (Taylor factor already included in the ordered divided difference; no extra 2!). For common N2γ sum:
- both on F: 2 Σ_{v,w} B_{w,v}B_{v,F} Φ[λ_F,λ_v,λ_w;λ_G] Γ(w,G);
- both on G: subtract same expression with F↔G (Φ antisymmetric, Γ symmetric);
- one on each: 2 Σ_{v,w} B_{v,F}B_{w,G} Φ[λ_F,λ_v;λ_G,λ_w] Γ(v,w).

Use confluent divided differences for repeated rates. For s=x+y,d=Bω(y)−Bω(x):
```
Φ_x=−Bω'(x)/s−d/s²,
Φ_xx/2=−Bω''(x)/(2s)+Bω'(x)/s²+d/s³,
Φ_xy=(Bω'(x)−Bω'(y))/s²+2d/s³.
```
Agent3 exact Bω'' formula evaluates repeated nodes. All nonconfluent differences by recurrence. tensor2.py computes intervals, quantizes each midpoint to rational 10^-22 with full radius. The product of two first-order source coefficients is deterministic exact rational. Filter only opposite-charge derivative legs (all terms with no such pair vanish exactly), then enumerate all remaining cross Wick contractions; 738 same-arm and 288 cross-arm contraction contributions. Complete result has 70 rank4/3 rank2/1 constant orbits:
```
γ N2γ = +.003851432672344479,
sdγ N2γ = .034460157979467186,
coefficient rounding sd <5.976e−17, mean <1.129e−17.
```
This has no high-degree omission: Γ removes two legs, two B insertions add at most two, so maximal rank4 for endpoints total degree4. Use same original omega50.

For uncorrected tensor trial, Mγ=−N1γ,Jγ=N2γ,N0γ=0. Use explicit physical s_T trial (actual score approximant) to compute signed comparator corrected polynomial Jc=N2γ+s_T N1γ (ν_hat N0γ identically zero). tensor_center.py converts full exact s_T to Wick and multiplies all its terms by the full two-orbit N1γ using cubic orbit sum. Complete rank6/4/2/0: 699/70/3/1 orbits. Exact rational moments:
```
γ Jc = −.00004714291488020981,
sdγ Jc = .07015185332386505.
```
Midpoint uncertainty negligible: Gaussian hypercontractivity ||P||4≤3^(3/2)||P||2 for degree≤3 (whole inhomogeneous score polynomial), gives L2 product rounding ≤27||s_T||2||N1γ−N1_mid||2<1.2e−16 using prior exact ||s_T||2<8.711; together with direct N2 interval error <2e−16 total. No dynamics or extra physical points used.

Thus the *entire Gaussian reference* common tensor residual meets all proposed actual target scales with margins. The actual remaining mathematical task is to bound the interacting difference of the common tensor N(g), including both score/ν-weighted contributions and first/second interaction corrections. Specifically without added u_corr, the actual M error is −(N1_actual−N1γ), while Jc error includes N2_actual−N2γ +s_T(N1_actual−N1γ)+ν_hat N0_actual. These joint errors are not paid; the true target cannot be inferred from the comparator or from the old agent3 projected dynamics. No weak .004 PASS or critical Gate D.

New reproducibility tensor2.py/TENSOR2_LEDGER.json and tensor_center.py/CENTER_LEDGER.json, all exact rational norm and interval coefficients. 
