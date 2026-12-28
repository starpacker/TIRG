# Normal-ordered pure J 的 formal weak g²u 外 cutoff：多位移格点、有效 OU loop、noise-memory 抵消

Original b,c powers, fixed h=.004, physical K=9|k|², positive-m Gaussian reference q=K+m, fixed external charges and m as R→∞. Mathematical Taylor coefficients only, no simulation/integration of actual physical process. Normal-ordered active quadratic (uniform mean compensation) and quartic perturbation at u=0 (mass derivative counterterm r'(0)=−EZ_γ/2) explicitly used. Actual independently calibrated path, finite u=1, critical changes not inferred. This report separates formal **outer sharp-boundary coefficient** from finite bulk, which may also be order1 and signed.

## 1. Exact low vertex sensitivity ledger (partial)

Earlier physical static-score derivative high loop F(a) and passive measure current correction relation:
 v0_low triad coeff c_low=C_a−\bar C, Σ q_i v_i=0. Normal-ordered μ'_u log density r_u=−:∫X⁴:/24. Two high cross contractions of r_u with v0_low gives ordered effective low quadratic coeff
 b_eff,a=−.5 Σ_{high p+q=a} c_low/(q_pq_q)=F(a)/q_a
 (12 high contraction choices /24 and paired Gaussian solenoidal identity). For fixed low current test W, derivative of stationary pairing exactly
 ∂_u〈Π_sol^{μ_u} b_u,W〉_{μ_u}=〈b'_u,Π_sol W〉+〈r_u Π_sol b_u,Π_sol W〉.
Reason differentiate solenoidality against gradient part of W, derivative of discarded gradient orthogonal to solenoidal part. No standalone gradient current correction price. Static score derivative weighted mean of b_eff/3.

Exact low vertex derivative script low_vertex_boundary.py evaluates full closed weak g² triad coefficient Q(a) (all three placements) differentiated wrt ordered output coeff a_b,a_c,a_e; since Q quadratic, exact derivative =Q(a+e_i)−Q(a)−Q(e_i). With protected r_a lattice residual intervals and pure J sign reversal:
 |reference|chart|combined b_eff component|sharp boundary only|
 |---|---|---|---|
 |m=2.974|β|[−5.216302e−6,−4.515172e−6]|[−6.359368e−7,−6.359346e−7]|
 |m=2.974|pure J|[−2.273479e−6,−4.73388e−7]|[−2.079785e−7,−2.079725e−7]|
 |matched m|β|[−5.288896e−6,−4.580235e−6]|[−6.438421e−7,−6.438399e−7]|
 |matched m|pure J|[−2.304488e−6,−4.89991e−7]|[−2.110037e−7,−2.109976e−7]|
These include static gradient and projected low vertex current change, but b_eff is ONLY part of full low marginal effective drift. Do not add earlier static score component independently, would double-count.

A subtle canonical static s'_tri point: Vs^[2]=Π(s β), so derivative explicit s'_tri β vs kernel s'_tri v0 differs Π(s'_tri∇s0). For Gaussian measured b,c power test W=f_b∇P_t f_c, Π_sol W depends only b,c (OU inverse preserves subspace), supported measured components. A nonzero triad low score s'_tri has one hidden b±c leg. Wick integration high hidden must contract this with one ∇s0 leg; other input and output are measured, forcing same triad (not another sign triad or zero). Then s'_tri and s0_tri proportional real triad scalar, product s'_tri∇s0_tri gradient and projection zero. Thus static component kernel indeed applies to nonzero triad score derivative with physical β fixed; measure tilt and true propagator derivatives still separate.

## 2. Exact multishift UV lattice loss and weighted coefficient

Let finite fixed integer shifts s0=0,s1,...,sm. D_R={p∈B_R: p+s_j∈B_R all j}. Lost p in fixed-width radial shell; loss iff max_j[p·s_j+|s_j|²/2]>(R²−|p|²)/2. Partition by cones C_j maximizing p·s_j, ties negligible: constants |s|²/2 change maximizing index only if p in fixed-width slab around tie plane p·(s_j−s_k)=0. Intersect shell and slab; lattice cells enlarge fixed widths, volume O(R) (annulus transverse to fixed plane), hence O(R) exceptional points.

For one maximizing nonzero shift s=d v primitive integer v, count points lost under +s within cone C_j. Along v lattice lines, projected rank2 lattice Λ on v⊥ covol 1/|v|. For each long string inside ball, d top points lost, within O_s(1) of continuous upper hemisphere x(z)=z+vhat√(R²−|z|²). Short strings only near projected rim (annulus width O(R^-1), cell count O(R)). Endpoint cone membership differs from actual p only within fixed-width spherical bands around tie plane intersections. Band area O(R); orthogonal projection area ≤ surface area; boundary projection consists finite ellipse/circle/line arcs length O(R), so projected lattice count O(R) by cell covering. Similarly projected hemisphere cone patch count =|v| ×patch area+O(R), since bounded number projected circle/ellipse boundary arcs length O(R), including near tangent/rim. Projection Jacobian n·vhat, outward hemisphere. Multiplying d gives
 count_j=R² ∫_{S²∩C_j} (n·s_j)_+ dΩ+O(R).
Summing finitely many cones:
 **#(B_R∖D_R)=R²∫_{S²}max_j(n·s_j) dΩ+O(R).**
s0=0 ensures nonnegative. This proof gives fixed-shift O(R) (root independent weaker o(R²) suffices). Weighted by high 1/K_p=1/(9R²)+O(R^-3) on lost strip:
 lost weighted sum = (1/9)∫ support +O(R^-1).

For three shifts (0,s,t), coplanar triangle convex hull. Write n=(sinθ planar_unit,cosθ), support sinθ h_2; ∫ sin²θ dθ=π/2 and planar support integral=perimeter (Cauchy projection formula, degenerate segment perimeter twice length). Hence exact weighted coefficient
 **π/18 (|s|+|t−s|+|t|)+O(R^-1).**
No rotating/rescaling original cutoff. Only fixed external low shifts; no growing shifts assertion.

## 3. High-cycle graph counting at formal Gaussian weak g²u

Use causal OU perturbation trees (actual Gaussian reference only): each drift insertion has one outgoing response and m input fields; OU leaves paired by opposite Fourier charge, producing covariance edges. Power cross-covariance external legs ±b,±c; b,c nonparallel, distinct. Any disconnected neutral grouping must separate ±b from ±c (or pair within power), removed by covariance. Thus connected four-external-leg field graph with 2 trivalent active+1 quartic vertex has (10−4)/2=3 internal lines and 3 internal vertices, one cycle. Momentum on each tree edge outside cycle is fixed sum of bounded external charges; a free far high momentum p necessarily runs around entire cycle, with fixed low shifts. No vertex with one far high leg (charge). Each cycle vertex has exactly two high legs. Cycle length1 normal-ordered tadpole removed (causal response self-loop impossible). Therefore r=2 or3 high cycle.

Each vertex one outgoing response, l low response exits from high cycle ⇒ r−l high response edges and l high covariance edges, l≥1 (strict causal all-response cycle impossible). Fast exponentials integrate r−1 relative times with O(q^{-(r−1)}) by spanning tree; l cov factors q^-l; j_g active vertex coefficients O(q) for far high, quartic O(1). Thus per-high-momentum scaling q^{j_g−(r−1)−l}:
- r2 g,g, l1 drift q^0 (diagonal linear self energy; first retardation q^-1), l2 additive noise q^-1.
- r2 g,u, l1 quadratic drift q^-1, l2 mixed noise q^-2.
- r3 g,g,u, l1 cubic drift q^-1, l2 noise q^-2, l3 cumulant q^-3.
All q~R², outer shell count O(R²). Therefore only q^-1 terms (and retardation of q^0) have order1 outer boundary. A q^0 instantaneous diagonal linear drift itself is gradient, and with true passive low quartic u no power antisym; its mass/rate counterterm separate. High two-loop corrections with only two external low fields cannot create b,c cross at this order without an extra low u interaction; translation makes mode-diagonal. This does not exclude bulk renormalization, only leading outer coefficient classification.

For l1, r−1 response edges form directed tree toward unique low drift output vertex; every other high cycle vertex linear in high field (two high legs including one response), external low fields enter coefficients. Thus quasi-static high OU covariance expansion accounts for all leading l1 causal placements (both response paths and orders). For leading q^-1 cycles, replace low Wick kernel time arguments by common output time. Fixed low OU covariance is Lipschitz, low causal response exponential times Heaviside bounded variation; in integrated low vertex time, shift τ error O(|τ|) (exponential stationary tails integrable; step crossings region length |τ|). Extra fast relative moment O(q^-1) ⇒ per-p error O(q^-2), boundary O(R^-2). This suffices for leading outer mask coefficient, not full bulk/finite-u control. Formal weak expansion domains as earlier source-only proofs.

The r2 g,g linear memory q^0 requires first retardation retained; handle exactly in §5. Its residual time effect on low covariance/response bounded below. This counting argument applies normal-ordered weak diagram coefficient, not claim actual high conditional stationary dynamics approximated by OU at u=1.

## 4. Pure J effective gu drift and true marginal static score matching

Use source coefficient C_a(p,q)=−(K_p+K_q), p+q=a, high p,q. q_p=K_p+m, Q_H=q_p+q_q. Low fixed fields x. At first u, high covariance response from stiffness (u/2)x² has δCov=−u (x²)_a/(2 q_pq_q). Active low force times this gives ordered gu coefficient
 A_a=−.5 Σ C_a/(q_p q_q).
At first g, high active linear response C_p(k,−q) gives δCov=2g x_k [C_p/q_q+C_q/q_p]/Q_H. Quartic low force −u/2 x times covariance gives
 B_k=−Σ [C_p/(q_q Q_H)+C_q/(q_p Q_H)].
For low triad output a, inputs j,k, sym ordered effective quadratic gu coeff δC_a=A_a+.5(B_j+B_k). Pure J A,B each leading S_H^q, outer each −π|a|/9 per corresponding transfer. Thus
 **δC_i^outer=−π/18(|i|+Σ_{triad}|j|)**.
Exact low source derivative at h=.004 (script pureJ_outer_boundary.py):
 m=2.974 total both triads [−1.889491e−6,−1.889466e−6]; matched [−1.912233e−6,−1.912208e−6]. This includes the earlier static high score and low current pieces; no double count.

Exact relation to true **marginal** weak active score (distinguish whole-field score):
 for high neutral triad with one low a, \bar C=weighted mean C, v_a=C_a−\bar C, s0 ordered cubic coeff \bar C/3. ∂_u Eμu[s(u)|low] = E[s'_u|low]+Cov(s0,r_u|low). Two high cross contractions of s0 and quartic log-density (three positions low leg×six high-leg quartic placements×two Wick) yield per-external-slot
 M_a=−.5 Σ \bar C/(q_pq_q),
 with sym average over low triad. b_eff,a=−.5 Σ v_a/(q_pq_q) as §1. Identities
 A_a=M_a+b_eff,a,
 B_a=2M_a+R_a, R_a=Σ q_a v_a/(q_pq_q Q_H),
 because q_p C_p+q_q C_q=Q_H \bar C−q_a v_a. R_a per high q^-2 (fixed low q_a), no order1 outer. Then weighted gradient score coefficient of effective δC:
 Σ_i q_i δC_i/(3Q_L)
 =[Σ q_i b_eff,i]/(3Q_L)+Σ M_i/3+Σ (Q_L−q_i)R_i/(6Q_L).
First two terms exact physical low marginal static score derivative cross contribution; last fast retardation correction summable. For pure J \bar C≈−K, M_a leading +S_H/2, outer −π|a|/18. Static marginal score leading +2 S_H/3 (whole-field s'_J local +S_H/6 only!), outer −π/(54 Q_L)[Σ q_i|i|+Q_L Σ|i|], matches effective A+B gradient projection. For β \bar C high O(1), M summable. This explains why prior whole-field static component was not full effective drift.

## 5. Exact pure J linear g² memory/noise leading cancellation

High active low force F_a=gΣ C_a Y_pY_q, Gaussian OU. Integrated covariance add diffusion:
 D_add=2g² Σ C_a²/(q_pq_q Q_H).
Retarded low linear feedback self-energy transfer
 Σ_a(z)=2g²Σ C_a[C_p/q_q+C_q/q_p]/(Q_H+z).
Define ℓ_a=−Σ'_a(0)=2g²Σ C_a[C_p/q_q+C_q/q_p]/Q_H². Pure J D_add≈4g² S_H, ℓ≈2g² S_H, same outer coefficient ratio. Local linear equation time factor (1+ℓ)dot x=... + noise; diagonal baseline D=1, normalized diffusion correction D_add−2ℓ. Exact
 **D_add−2ℓ=2g² Σ S[(K_p−K_q)^2−2K_a Q_H]/(q_p q_q Q_H²)**,
 S=K_p+K_q. Numerator nonpositive by difference²≤K_a[2S−K_a], per high q^-2. Thus leading divergence and sharp O1 boundary cancel; do not count D_add alone as remaining noise. Linear rate shift conservative for passive quartic at unchanged diffusion. Mobility still scales original low quartic drift, yielding cubic +u ℓ_a :X³:_a/6.

Finite-lag validity for this linear subgraph at positive fixed low rates: per high pair write Σ(z)=M Q/(Q+z), M=O1, local Σ_lin=M−Mz/Q, difference Δ=M z²/[Q(Q+z)]. At z=iω, |Δ|≤C min(ω²/Q²,|ω|/Q). Low Gaussian G0=(iω+q_low)^−1; stationary covariance difference bounded in sup time by spectral L1 ∫|G0|³|Δ| dω=O(logQ/Q²), split |ω|≤Q vs tail. Colored noise spectrum D(ω)=D(0)Q²/(Q²+ω²), D(0)=O(Q^-1); replacing by D(0) covariance error ∫|G0|²|D(ω)−D(0)| dω=O(Q^-2). Low causal response difference G0²Δ=M z²/[Q(Q+z)(z+q_low)^2]; partial fractions fast pole coeff O(Q^-1) times exp(−Qt), slow pole coefficients O(Q^-2) (including t exp), integrated time O(Q^-2). Insertion into remaining low quartic Wick diagrams with bounded fixed rates/time integrals has same outer-negligible q^-2 log error. Effective response amplitude 1/(1+ℓ) therefore multiplies low quartic output by (1−ℓ), not neglectable. No use of actual high equilibrium time scale beyond Gaussian perturbative algebra.

## 6. Direct effective g²u cubic outer coefficient

Leading covariance high symbol for pure J K(I+2g M_x)+(u/2)M_{x²}, low shifted masks retained. Inverse covariance terms:
 gu K^-2(M_x M_{x²}+M_{x²} M_x),
 4g² K^-1 M_x².
High operator commutator O(R) vs K~R² changes leading per-p q^-1 by O(R^-3) (boundary O(R^-1); bulk may remain O1). Active low −2gK times gu yields −2g²u per sequence times 1/K; quartic low −u x/2 ×g² covariance yields −2g²u sequence. Common local gradient cubic instant −6 g²u S_H x³. Boundary: for ordered low inputs r,s,t with output i=r+s+t,
 two active paths singled r and combined s+t, each perimeter |r|+|i−r|+|i|, sym average,
 quartic low x_r outside, high path M_x² perimeter |s|+|t|+|i−r|.
Use §2 weighted loss and coefficient signs:
 **d_i^outer=π/27[4Σ_inputs |r|+3Σ_inputs|i−r|+6|i|]** (ordered cubic drift).
For output b inputs b,c,−c gives π/27[10|b|+8|c|+3(|b−c|+|b+c|)], c swapped. Difference d_c−d_b=2π/27(|c|−|b|). Mobility contribution ℓ_i/6 outer=−π|i|/27; net cubic output difference π/27(|c|−|b|).

First-order arbitrary output cubic drift a_i :X³:_i on Gaussian powers: V f_b projection onto f_c coefficient 12 a_b S_b; stationary covariance and first Dyson combine exactly
 F_bc^[1]=24 I1(2q_b,2q_c) S_b S_c (a_c−a_b)/(q_b+q_c).
At h=.004, pure J direct cubic surface +2.01253e−7, mobility −1.00627e−7, net cubic +1.00627e−7 for m=2.974. Opposes gu low vertex −1.88948e−6, not enough to cancel in these formal outer terms.

## 7. Directed outer arithmetic excluding zero channel (intermediate)

pureJ_outer_boundary.py exact rational intervals:
|m|gu quadratic vertex outer|direct cubic|mobility cubic|sum outer|
|---|---|---|---|---|
|2.974|[−1.889491e−6,−1.889466e−6]|[2.012528e−7,2.012535e−7]|[−1.006268e−7,−1.006264e−7]|[−1.788865e−6,−1.788839e−6]|
|matched|[−1.912233e−6,−1.912208e−6]|[2.026649e−7,2.026657e−7]|[−1.013329e−7,−1.013324e−7]|[−1.810901e−6,−1.810875e−6]|

These are formal Gaussian normal-ordered leading *outer cutoff mask* coefficients from fixed-charge one-loop high diagrams, with graph classification and finite-time relative error routes above. Remaining finite bulk terms (including high symbol subleading terms, convergent low/intermediate modes), independently fixed physical compensation and actual nonperturbative u=1/critical model can still cancel total finite-h response. Especially original r_R,m_R may scale with R; all boundary estimates here assume positive fixed m. No actual population sign or Gate D PASS. No new physical integrations.


## 8. Zero-mediated pure J channel, exact and essential

Original pure J has nonzero zero legs unlike physical β. The two nonzero hidden triads alone are incomplete. For Gaussian real z=X0, measured centered powers f_i=|X_i|²−S_i, notation a_i=C_i(0,i) (ordered), b_i=C_0(i,−i), A_i=2q_i, S0=1/q0:
 V f_i=4 a_i z(f_i+S_i), V z=2Σ_i b_i f_i (normal order).
Stationary first M_i=E[z f_i]^[1]=(2 b_i S_i²+4 a_i S0 S_i)/(q0+A_i).
E[z f_b f_c]^[1]=0 by Gaussian rank5 vs rank3 score. Cross covariance second m2=2(a_b S_b M_c+a_c S_c M_b)/(q_b+q_c).
Three exact lag placements give
 F0=m2[E(A_c)−E(A_b)]
   +4[a_c S_c M_b I1(A_c,q0)−a_b S_b M_c I1(A_b,q0)]
   +8[a_c S_c b_b S_b²−a_b S_b b_c S_c²] I2(A_c,q0,A_b).
The rank3 intermediate z f_c has no projected f_b after second V; rank1 z supplies the last term. Pure J a_i=−K_i,b_i=−2K_i. At m=1 exact zero channel +1.34702300576695e−5; adding short/long gives −.00010919485106325783, matches prior full restricted Gaussian R4. Independent root formula agrees.
Effective gu outer δa_i=−π|i|/6 (output i with 0,i), δb_i=−π|i|/9 (output0 with i,−i). Exact quadratic coefficient derivative in each input (evaluate e_i finite difference and subtract pure e_i) yields extra outer [−4.013378e−8,−4.012680e−8] m=2.974, matched [−3.998266e−8,−3.997561e−8]. Same negative. zero_mediated_kernel.py exact rational Taylor, output ZERO_MEDIATED_KERNEL.json. Root independent arithmetic identical.

Final formal outer total with all three low channels and cubic/mobility:
 |reference|zero-mediated vertex outer|net formal outer|
 |---|---|---|
 |m=2.974|[−4.013378e−8,−4.012680e−8]|**[−1.828999e−6,−1.828966e−6]**|
 |matched m|[−3.998266e−8,−3.997561e−8]|**[−1.850883e−6,−1.850850e−6]**|

PUREJ_OUTER_BOUNDARY.json generated by pureJ_outer_boundary.py now includes zero channel exact intervals. Old intermediate net in §7 preserved for accounting, not total. No extra low zero-mediated direct cubic term from first-order cubic drift (for distinct external b,c only cross output b,c coefficients matter, other zero-index terms contract within source/self). No global finite u or actual p/J claim. Full normal-ordered formal high-cycle graph/time-localization argument above determines leading sharp outer-mask component, while remaining bulk order1, calibration/gradient field redundancy and actual finite-drive model remain independent. No physical integration.
