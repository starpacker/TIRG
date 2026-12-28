# 完整 connected Gaussian normal-ordered pure J²u fixed-h 系数：因果响应树、精确有理区间与 bulk ledger

数学-only。原 Fourier sharp ball, b=(1,1,0), c=(1,2,0), K=9|k|², h=.004=1/250, additive OU D=1, 固定 positive mass r。Pure J source V_J=−2P(φ Kφ), Gaussian Wick normal-order remove uniform field; u source −:φ³:/6 remove Wick mass. 仅计算 Gaussian 基点 formal/analytic weak Taylor coefficient [J²u] of F=E[S_b(0)S_c(h)−S_c(0)S_b(h)], connected 全 bulk。不是 actual u=1, original uncompensated field/mass or critical scaling. No new physical samples. For genuine J derivative near Gaussian, auxiliary conservative κJ² stabilizer as prior proof, its pure gradient tangent and mixed with passive u are arrow-null.

## 1. Exact ordered causal trees and Wick graphs

Expand stationary OU stochastic convolution from −∞: each root X at one exterior charge ±b,±c and time 0,h; J quadratic drift vertex 2 ordered input slots, U cubic vertex3. Generate all ordered forests at exactly 2 J +1 U, with all roots; terminal OU fields Wick-pair by opposite charge. Normal ordering deletes terminal self-contraction at same vertex (equivalent exact tadpole counterterm; doesn't delete arbitrary cross subtree contractions). Four external roots +3 internal vertices=7 nodes, 3 retarded response+4 covariance edges=7, connected graph has one loop. Disconnected components each contain external root and must neutral by translation; only disjoint ±b and ±c powers possible, stationary product cancels in F. Thus connected alone exact. `connected_trees.py` counts:

* 180 ordered forests, 18,900 Wick pairings; 7,212 terminal self contractions removed, 2,952 disconnected removed; 8,736 connected pairings, 412 canonical graphs (swap two identical J labels), exact multiplicities kept.
* Pure J² base:14 forests,210 pairings,54 self,60 disconnected,96 connected,24 canonical; no free momentum (tree).

Every graph momentum solved via spanning tree incidence. Orient response child→parent; covariance orientation arbitrary but opposite input momenta. Select non-tree free edge p, all tree edge momenta affine ±p+fixed external charge sums via tree-cut equation. Implementation asserts incidence polynomial at every vertex (both p coefficient and offset), preserves original sharp mask for EVERY edge. J vertex coefficient −(K_input1+K_input2), U −1/6, covariance 1/q_k. Ordered slot multiplicities counted by forest enumeration, no extra symmetry factor. Zero-mode bridges retained (quadratic pure J permits zero inputs), true terminal self tadpoles only removed.

## 2. Exact stationary+finite-h time integral through cut rates

Each response gives exp(−q(t_parent−t_child)) with causal ordering; covariance gives exp(−q|t_i−t_j|)/q. Enumerate all permutations of 3 internal vertices and split between before0 and (0,h), discard forbidden response order. Gap exponent rate is sum of q over graph edges crossing that time cut; before0 gaps independently ≥0 integrate reciprocal rate; remaining gaps sum h, simplex exponential integral exact symmetric divided-difference convolution. For sorted rates λ, recurrence I(λ_1,…,λ_n)=[I(λ_1,…,λ_{n−1})−I(λ_2,…,λ_n)]/(λ_n−λ_1), all equal h^{n−1}exp(−hλ)/(n−1)!. Includes stationary past and observation placements, not just gap interactions. Exchange external root time assignments, subtract signed pattern multiplicities. Group exact rational prefactors by after-gap rate tuple; evaluate each exponential by rational alternating Taylor degree80 (large symbol arguments range-reduced). Sum intervals outward fixed grid 10^-30, no numerical physical integration. `compute_connected.py` records counts and exact final interval. All r input decimal treated exact rational; matching decimal below is specified anchor 2.9078145815721927, not irrational ideal r* unless separately enclosed. Pure J² base reproduces previous exact Wick values R3−8.896612832246419e−5,R4−.00010919485106325783 at r=1. Mixed J×D2 (`--mixed`, D2=−:φ²:/2) also independently reproduces prior R3−1.3379946710063587e−6,R4−1.4486828740193127e−6. This validates sign, multiplicity, stationary and finite-h conventions, including zero channel.

## 3. Full bulk results (all exact rational intervals in JSON)

|mass r|R|[J²u]F full|
|---|---:|---:|
|1|3|+3.054459021816919e−5|
|1|4|+4.383323950594324e−5|
|2.974|3|+1.4405690528064438e−5|
|2.974|4|+2.306597679722136e−5|
|2.974|5|+3.079361469871061e−5|
|2.974|6|+3.827879458583289e−5|
|2.974|8|+5.057506679718453e−5|
|2.9078145815721927|3|+1.4682481771411825e−5|
|same|4|+2.3453955039928787e−5|
|same|5|+3.1272266857558716e−5|
|same|6|+3.884318744128664e−5|

All strictly positive, opposite pure J² Gaussian base sign; do NOT extrapolate to u=1. Example R3 22,800 loop assignments,227,320 signed time patterns,734 rate groups. R4 66,876,682,460,1,726. R8 704,536,7,206,040,13,263. Exact enclosures ~1e−27 width at small R; R8 also excludes0. All these runs completed, no pending matched R6/R8 (R8 only r2.974 as specified practicality, no matched R8 run). Source code and raw JSON/logs preserved.

## 4. Explicit finite local-gradient subtraction and outer-surface comparison

For zero external transfer, exact local J–u quadratic vertex both orientations each Σ K/(K+r)^2, total +2 S_R^0 φ², S_R^0=Σ_{p∈B_R} K_p/(K_p+r)^2 (zero contributes0). Relative to D2=−:φ²:/2, mixed coefficient local=−4 S_R^0 M, M=[Jε]F(A°,D2°) computed exact `--mixed`. For R≥4 M independent further modes at fixed r (low-charge tree support). This is a stated finite subtraction scheme; alternative Σ_{p≠0}1/(K+r), Σ1/K differ finite bulk, both in `LOCAL_SUBTRACTION.json` exact intervals. r2.974 M_R3≈−9.22910950625e−7,M_R≥4≈−1.011174909866518e−6; matched −9.33806421020e−7/−1.0227214988114923e−6.

|r|R|full raw coefficient ×10^6|local (same ×10^6)|residual (same ×10^6)|full/local|
|---|---:|---:|---:|---:|---:|
|2.974|3|14.40569|9.66133|4.74436|1.4911|
|2.974|4|23.06598|15.22537|7.84061|1.5150|
|2.974|5|30.79361|20.81752|9.97609|1.4792|
|2.974|6|38.27879|26.74588|11.53292|1.4312|
|2.974|8|50.57507|37.39318|13.18188|1.3525|
|matched|3|14.68248|9.81985|4.86263|1.4952|
|matched|4|23.45396|15.45349|8.00046|1.5177|
|matched|5|31.27227|21.11365|10.15862|1.4811|
|matched|6|38.84319|27.11261|11.73058|~1.433|

All displayed values here are raw polynomial response multiplied 10^6, **not KL units**. Full residual positive at all computed R, does not contradict separately proven isolated outer-boundary component d9b9a4f ≈−1.829e−6 (r2.974), matched ≈−1.851e−6: other finite interior and bulk terms positive. F/S_R^0 at r2.974 R4,5,6,8 =6.12760,5.98299,5.78879,5.47054 ×10^-6, versus exact local perS=4.044699639466072e−6. Residual increments decrease (R4→5 2.13548e−6,5→6 1.55682e−6,6→8 total1.64897e−6). Diagnostic least-squares R4/5/6/8 full slope6.84605e−6, residual1.29592e−6; **not asymptotic fit as proof**, finite R only. Previously proved leading local mechanism + o(R) remains compatible.

## 5. Exact topology-resolved residual at r2.974 (R3–6)

Cycle vertices by nonzero free-p slopes, classes record number of covariance legs and whether any fixed-charge bridge zero (zero-mediated). Exact class ledgers `R*_r2974_CLASSES.json`. Sum across zero label for comparison, ×10^6:

|class|R3|R4|R5|R6|
|---|---:|---:|---:|---:|
|JU cov1|6.582996|11.136806|16.279732|21.935191|
|JU cov2|4.366923|6.789760|8.021918|8.892229|
|JJU cov1|−.842777|−1.141875|−1.410759|−1.609466|
|JJU cov2|2.297311|3.572320|4.774847|5.724657|
|JJU cov3|2.150512|2.932440|3.406800|3.654868|
|JJ cov1|−.047293|−.094608|−.143037|−.179369|
|JJ cov2|−.101981|−.128866|−.135888|−.139315|

JU cov1 is the growing local class but below full-mask local subtraction at finite R (cutoff/memory/nonleading). Positive bulk residual primarily comes from JU cov2 and JJU cov2/3 (high symbols summable ~K^-2 or K^-3; finite low/intermediate modes important), not from unremoved huge JJ tadpoles. JJU cov1 negative, JJ memory/noise individually small in F at these boxes. Zero bridge included e.g. R6 JU cov1 +.905492×10^-6, JU cov2 −1.908187×10^-6; no missing zero channel. Do not infer asymptotic sign from finite radii.

## 6. Exact unmasked paired high-symbol diagnostic

`--free-p=p_x,p_y,p_z` bypasses mask only as mathematical high-symbol test, not physical protocol. Still exact graph/causal arithmetic. Along p=±(N,0,0), r2.974, K_p times paired per-loop coefficient:

|N|K_p*(F(p)+F(−p))/2|difference from exact local −4M|
|---|---:|---:|
|8|4.304415909758097e−6|2.59716270292e−7|
|16|4.110788532673208e−6|6.60888932071e−8|
|32|4.061193878474290e−6|1.64942390082e−8|
|64|4.048819630872281e−6|4.11999140621e−9|

Exact local=4.044699639466072e−6; paired error decreases by factor~4 under doubling, consistent O(N^-2) scaled error, not proof. N64 scaled JU cov1 nonzero+zero=3.943268586e−6+.099126805e−6=4.042395391e−6, other classes O(N^-2) scaled as expected. Full `P*_SYMBOL.json` exact intervals and class terms. High argument exponential range reduction squares rigorous intervals with outward 10^-80, final fixed grid 10^-30.

## 7. Scope and next rigorous tail

Existing topology/fast-kernel proof identifies leading local O(R) and reversible scalar corrections. Paired unmasked symbol residual after K^-1 leading has plausible O(|p|^-4 log|p|) via odd O(|p|^-3) term cancellation; to prove use uniform analytic expansion of normalized high rates with fixed shifts and existing exact JJ memory subtraction, not fit. Full masked boundary convergence also has o(1) weighted multi-shift lattice discrepancy (prior theorem does **not** give O(R^-1) for all multi-shifts), so cannot claim full convergence rate O(logR/R) yet. Exact complete finite bulk here is a source-only result, not actual physical integrated dynamics, no extrapolation to fixed u1 or critical. Generated local C2 finite-u redundant with field; independent nonlocal J² competitor still requires actual interacting proof. No physical sampling/confirmation/Gate D PASS.
