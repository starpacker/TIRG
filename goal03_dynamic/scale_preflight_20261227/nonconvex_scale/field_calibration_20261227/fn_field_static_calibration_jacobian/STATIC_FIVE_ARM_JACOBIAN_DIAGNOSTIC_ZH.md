# 已授权独立静态五臂：真实校准 Jacobian 的现有数值证据，不是人口导数证书

## 1. Source and scope

Only existing **independent conjugate field/mass calibration** already explicitly authorized 2026-12-27 Shanghai 12:15. No new physics integration, no time-arrow data, no confirmation, no tuning/change to frozen parameters, never mix original H=0 with this branch. Immutable Git source: `starpacker/TIRG` commit `e38930d0844539b57fa727a937132657a18bc2e6`, path `goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/`. Six JSON files R{3,4,5}_{initial,round2}.json, exact Git blob IDs in JACOBIAN_DIAGNOSTIC.json and STATIC_CHAIN_SEGMENTS.json. Protocol `PROTOCOL_ZH.md`, `DEVELOPMENT_2ROUND_ZH.md`; numerical driver `field_static_preflight.py`, `field_newton_round.py`, pooled candidate `field_pooled_selection.py`; `../active_calibration.py` summary definition independently inspected. Only static segment M,S0,S1 copied, not ACF or time reversal. Original 30 conditions: 2 roots ×3 R ×5 arms. Shared noise across five arms within each root; independent roots across rounds. Round1 6 chains, h=.006,burn3/sample5, steps r_eff±.60,H_eff±.50κ^2.5; round2 8 chains,h=.004,burn4/sample8, steps r_eff±.40,H_eff±.30κ^2.5. Preflight explicit exponential Euler, no stationary/continuum bias bound. These are not final frozen validation points.

C=ξ/L=√max(0,S0/S1−1)/(2π), S0=E[(X0−M)^2], S1=first-shell mean power. Hence C is centered and truly translation invariant under zero-mode shift at population level. Actual M raw mean, not normalized mean M/√S0 used by old tuning Jacobian. We compute raw M needed by exact IFT Ward (`tirg_static_calibrated_source_ward/REPORT_ZH.md`).

## 2. Paired delete-chain reconstruction (no independent arms assumption)

Each row includes 3 chain-segment statistics (mean, within-segment centered variance, first-shell S1). Code summary loops chain first then time split. Reconstruct full and leave-one-chain-out from weighted sum of segment means and raw second moments S0_segment+M_segment², recenter pooled S0 after deletion. Sample lengths T=417 (139,139,139) in round1 and T=1000 (334,333,333) in round2 from stride2; actual full reported M,C reconstructed within 1.7e-16 all arms. Delete same chain index in **all five arms**, respecting common random numbers; recompute central differences, determinant and inverse first column each time. For raw engineering coefficients H_eff,r_eff, A=[[M_H,M_r],[C_H,C_r]], use centered arm differences divided by exact full span. Jackknife SE=√((n−1)/n Σ(θ_{−j}−mean)^2), nominal point±t_{n−1,.975}SE. These are finite-step numerical local secants and small-sample paired diagnostics, **not guaranteed 95% population intervals**, nor simultaneous determinant bound; no bias/taylor or continuous-step certificate. All LOO rows/SEs/coordinate conversions preserved. Reproduction independently checked Python against saved JS arithmetic to 1e−12.

## 3. Results at old five-arm centers (engineering parameter columns H,r)

|R, round| M_H | M_r | C_H | C_r | det A | nominal det t95 | ||A^-1 e1|| |
|---|---:|---:|---:|---:|---:|---|---:|
|3,1| .346449 | .035321 | .004122 | −.042009 | −.014700 | [−.019027,−.010372] |2.872|
|3,2| .292354 |−.051728|−.000628|−.041977|−.012304|[−.014945,−.009664]|3.412|
|4,1|.353632|.017304|.000160|−.033413|−.011819|[−.016037,−.007600]|2.827|
|4,2|.433723|−.069230|−.005774|−.055740|−.024576|[−.029941,−.019210]|2.280|
|5,1|.346635|.047704|.002609|−.047434|−.016567|[−.020578,−.012556]|2.868|
|5,2|.303025|−.073129|−.002473|−.031216|−.009640|[−.012210,−.007070]|3.248|

All nominal determinants and all delete-one-chain determinants negative; local secants numerically nonsingular. M_H positive and C_r negative robust in this saved developmental grid; offdiagonal M_r point sign flips across rounds at all 3 scales, C_H often uncertain; no evidence exact cross directions vanish at calibrated M=0. Initial vs round2 center parameters differ (development trust region) and step/burn/chain differ; don't pool as independent estimates of one true derivative. Physical parameter conversion H_eff=κ^2.5 H_phys,r_eff=κ²r_phys ⇒ multiply Jacobian columns κ^2.5,κ², determinant κ^4.5; inverse column components divide respective factors. Saved outputs include these; don't mistake unit-dependent conditioning for critical scaling.

## 4. Physical Ward implication and limits

Exact IFT local generated source response dF_cal/dε=−(2/u)(F_H,F_r) A^-1 e1 at true differentiable static target. Insert secants *only as numerical diagnostics*, engineering multipliers of F_H,F_r:

|R round| −(2/u)(A^-1 e1)_H | −(2/u)(A^-1 e1)_r |
|---|---:|---:|
|3,1|−5.716|−.561|
|3,2|−6.823|+.102|
|4,1|−4.241|−.020|
|4,2|−3.402|+.352|
|5,1|−3.436|−.189|
|5,2|−3.886|+.308|

No numerical blowup in these old coarse secants, but not negligible or zero, especially actual dynamic field derivative not measured. True final A at qualified target has no local independent field/mass perturbations in these six files. Later final candidate static paired timestep/independent validation is a fixed parameter evaluation, not local susceptibility. Existing `FIELD_STATIC_TANGENT_ZH.md` at commit `69d2a556a12bb1a52748cac5bf78f8f6d346c636` documents exact numerical implicit tangent tool only synthetic short 3 state/5 step audit, explicitly no new static long-chain Jacobian at that commit. Later passive-only response proofs do not establish active calibrated A. The 512 pilot is a different fixed-parameter numerical variance test and doesn't identify dynamic F_H,F_r; not used here. Actual population derivative determinant remains unpaid, so no strict uniform condition number, physical amplification or critical p_R/Jp theorem. No new sampling requested.
