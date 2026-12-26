# Independent effective-force screen and prospective R5 matching

Original h_ext=0, physical UV preserved; no confirmation or authorship claim about new critical exponent.

## Fresh local effective source (R4)

Seed594 n24 row-local second-order trapezoid kernel h=.004, physical block lag .016, k1.6/m4.0. All pairs met before base window. Stationary numerical mean estimates and empirical independent-row SE:
- active source gG =4.18182965 ±.00884351;
- high-mode cubic source −u q³/6=+.08925450 ±.00572522;
- sum S=4.27108415 ±.01158335;
- mean z=1.75113166 ±.04641996, restoring−3.99360684 ±.14241272.
Thus this fresh panel confirms old development data: cubic contribution reinforces rather than cancels active UV source. The global total drift residual .27748±.14760 is not zero within small empirical SE; in the **ideal** invariant trapezoid kernel E B=0 exactly by first-moment transformed-preimage identity. Do not hide this sampling/solver-error diagnostic, do not treat all component estimates as validated continuum precision. Reference: F_h(Y)=F_h(X)+β B(X)+cZ+residual, so stationary E B=−β^-1E residual (componentwise), approximate residual O(h³). 

Smooth conditional weights χ=exp[−(z−a)²/(2*.35²)] over a=0,.5,1,1.5,2,2.5. Ratio EχS/Eχ:
| a | Eχ | source | empirical ratio SE |
|---:|---:|---:|---:|
|0|.01334|4.30638|.04555|
|.5|.07913|4.29321|.02168|
|1|.26512|4.30561|.01894|
|1.5|.49544|4.28898|.01485|
|2|.53050|4.25518|.01126|
|2.5|.29602|4.23738|.01168|

At a=0, active4.29198±.05157, cubic+.01439±.02183 (not resolved separately). Source clearly positive in this numerical localization even though χ mass small; cannot call ratio exact conditional at a point. Physical generator null E[B0 χ+χ'] not yet within tight limits (a=2.5: .12536±.03872), so no physical continuum source proof. New theorem of source growth remains exact, empirical absence of *complete* cancellation does not become theorem. 
For a true stationary process, EχS=E[χ(rz+uz³/6+uz q²/2)−χ']; for χ even, this is an odd statistic of (z,q²), not solely zero mode. Exact marginal p'(z)=E[B0|z]p(z), so Gaussian-smoothed log marginal derivative equals E[-χ']/Eχ. That gives a future direct effective-potential check without inferring the conditional drift from a clamped subsystem.

## R5 prospective scan, original zero source

A separate physical development issue: do larger fixed-UV boxes permit the same measured ξ/L on h_ext=0 path? R5 (κ=5/3, 515 modes) old passive calibration suggested r'≈−2.25. Fresh seed595 actual active finite-burn explicit exponential scheme, h=.003, burn6/sample8, four mixed-sign starts, predeclared masses −2.25,−4,−6,−8.
| r' | ξ/L diagnostic | independent-chain jackknife SE | effective source | first-shell τ |
|---:|---:|---:|---:|---:|
|-2.25|.20390|.02266|7.63780|.06741|
|-4|.19428|.02300|7.61410|.06403|
|-6|.17148|.02161|7.48896|.05666|
|-8|.14904|.01985|7.30222|.04856|

Original actual ξ/L strict range [.24676,.31266]. No diagnostic point matched; lower mass decreases connected correlation rather than helping. All four chains in every arm evolved to positive mean, no obvious metastable negative well as in R4 extreme scan. Residual around −.126 to−.132 in mean balance signals discretization/burn uncertainty. These are neither confidence intervals nor a proof R5 cannot match. Crucial test is upper/intermediate mass branch, fresh seed596 at r'−1,0,+1.5,+3, h=.002, burn6/sample8 underway. No field is added. If h_ext=0 cannot match bigger scales, further expensive camera KL at nonmatched scales will not answer the desired critical exponent; critical manifold decision needed rather than changing gates.

Complete source and raw compact statistical receipts (no camera confidence/confirmation) retained. 

## Completed upper/intermediate mass scan (independent)

Seed596 actual active R5 h=.002, four mixed-sign paths, burn6/sample8, r'−1,0,+1.5,+3. Result:
| r' | ξ/L | chain jackknife SE | effective source | first-shell τ |
|---:|---:|---:|---:|---:|
|-1|.22060|.01130|7.60648|.06408|
|0|.21568|.01135|7.56148|.06276|
|1.5|.20417|.01125|7.47771|.05958|
|3|.19158|.01101|7.38641|.05607|

All eight scanned r' values at R5 give connected ξ/L below original actual lower .24676185. Best diagnostic .22060 at -1, gap .02616 (~2.3 nominal chain jackknife SE, **not** certified confidence/continuum and not a uniform mass no-go). Both more positive and deeper negative masses reduce apparent ξ. Actual effective source consistent ~7.3–7.64 throughout; cubic skew reinforces active term. The two distinct panels use different fixed numerical steps and finite burn; new panel total drift residual .282, so integration/sampling not negligible. Four chains' zero mean estimates all positive, difference ~.3 across some runs, no obvious sign-well artifact. Further independent best-region refinement may be justified, but avoid repeatedly moving masses until a lucky match. If user authorizes separate critical manifold calibration, tune mass and physical conjugate source under predeclared matching while preserving original h=0 evidence. Do not substitute either branch into sealed confirmation or original one-box proof.
