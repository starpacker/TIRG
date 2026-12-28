# 原真实 R3 b,c 静态有号斜率 M_bc 的小型实际证书

2026-12-28。原 ca938c0 continuous stationary M1, R3, r=u=1,H=0,g=.02, 123 real Fourier modes. b=(1,1,0), c=(1,2,0), replacing original sign of b by conjugate leaves powers unchanged. 固定原 h=.004/noise, zero new physical paths, no old graph replay. This is **actual stationary signed interval**, not Gaussian surrogate result, but interval crosses zero and cannot decide finite h sign or critical exponent.

## 1. Exact stationary source: reference center and kinetic covariance cancel

Actual X_t nonzero mode, reference comparison Gaussian γ mean .824 zero mode only, rates q_k=K_k+2.974, centered Wick Y. Recovered original hodge_force/check.py defines e1=2.974−1−(.824²+Σ1/q)/2. Exact polynomial D_k=(L+q_k)X_k for k≠0 is e1 Y_k + Σ_(p+q=k) [ (K_p+K_q−K_k)/100−.824/2 ] :Y_p Y_q: −(1/6)Σ_(p+q+r=k):Y_p Y_q Y_r:. This is true actual drift expansion, Gaussian only for basis/norm, no replacement of steady.

Take reference-centered f_i=S_i−1/q_i, S_i=|X_i|². Using reference constants (not unknown actual E S_i) permissible because E L S_i=0. Lf_i=−2q_i f_i+2 Re(bar X_i D_i). Γ(f_b,f_c)=0. Let A=E_ρ f_b Re(bar X_c D_c), B=E_ρ f_c Re(bar X_b D_b), C=E_ρ f_b f_c. Actual stationary product L(f_b f_c) gives (q_b+q_c)C=A+B. Hence actual M_bc=E f_b L f_c=E f_b L S_c equals
 **M_bc=2(q_b A−q_c B)/(q_b+q_c)**.
No separate giant kinetic covariance term. F_bc′(0)=2 M_bc. The combined signed polynomial Q_bc=2/(q_b+q_c)[q_b f_b Re(bar X_c D_c)−q_c f_c Re(bar X_b D_b)] has exact true expectation M_bc; no Gaussian approximation.

## 2. Actual coarse residual-moment certificate, original source lineage

Exact restored original files:
 density_history_filter/moments.json SHA 7b56b6fecd2d5264d7273095e2f8a70b95a6e17531939e5dd6fbf6b165a3d87f
 density_history_filter/moments.py SHA f3ba737924bb20f2d34927ac1c52a7c6928351e9ab9389eabbeade10970eff6c
 hodge_force/check.py SHA dd7f723ff6c03c9ad4be8187d961cbb0d4db35979dea4939beb1e3253b61b9d7
 code identifies +1 as true forward residual, label d the conjugate b shell, c the K45 camera. Actual norm4_squared=||D||₄² upper by original centered Cauchy γ density price. q_b=20.974,q_c=47.974; D_b L4≤.613330092185, D_c≤.471459611230. Actual stationarity E LS_i=0 ⇒ |q_i P_i−1|≤√P_i ||D_i||4. Directed rational solving gives
 P_b∈[.041706168932,.054505104251], P_c∈[.019473244457,.022312581645].
Original actual R3 strong contraction gives Poincaré≥1 (ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md, prior actual Bernstein proof), so Var S_i≤2P_i. Cauchy on actual-centered A,B gives |A|≤√(2P_b)(2P_c+P_c²)^1/4||D_c||4 etc. Exact Fraction script bc_static_bound.py gives
 **|M_bc|≤.147948340338**, |F_bc′|≤.295896680675, h|F_bc′|≤.001183586723.
This is valid actual interval but much too loose. (Using actual-centered powers instead of reference centers yields same M formula because E LS_i=0; this coarse price uses actual variance, direct Wick next uses fixed reference centers.)

## 3. Exact direct signed Wick source contraction and actual density sigma

Original density radius lineage (all restored and root-confirmed Git bytes): density_prefix/tail.json sigma .425191722737234100 SHA cadf0ca9a2011b02181819ce8482cbfa7a527cabe91bc61b9ed71e762973fe92; density_prefix/tail.py imports sigma directly from density_mark_center/mass_checked.json and uses centered variance price. density_mark_center/mass.py computes sigma_g2=row mass2−1 from original density_adjoint4 reference and mass minimization; mass_check.py run() combines original signed inverse error and total/(4kd) into sigma2, then outward root sigma. Recovered mass_checked.json gives sigma2 .1807880010842570 and sigma .4251917227372341. Thus this is original already-certified centered density ratio L² radius ||ρ/γ−1||₂, same as used in moments.py (price=sqrt(hi+sigma sqrt(v8−lo²))). No new validation of massive original certificate or independent data; only source reuse, root independently checked old source lineage.

bc_direct_wick.py builds Q_bc in rational centered complex Wick coordinates, actual 123 retained Fourier supports (cubic legs projected only at output). Wick products pair opposite momentum only and use exact covariance 1/q with labeled multiplicity. All terms neutral, conjugate symmetric. Reference Gaussian mean cancels exactly **Eγ Q_bc=0**. 3854 distinct nonzero words. Exact Wick norm² sum of coefficient² × multiplicity factorial × ∏1/q:
rank2 <1.669e−9, rank3 <5.60882e−7, rank4 <2.53096e−7, rank5 <6.08734e−7, rank6 <9.80877e−7,
total norm²≤.000002405256, ||Q_bc||₂≤.001550888530 (outward decimals; exact rational JSON). Root independently computed identical direct norm and zero mean, no duplicate large source graph. Actual Cauchy with original certified sigma yields:
 **M_bc∈[−.000659424966,+.000659424966]**
 |F_cb′ or F_bc′|≤.001318849931, h|F′|≤.000005275400.
This is ~224.4-fold tighter than separate Hölder coarse price (ratio .147948/.0006594). Includes zero; not evidence actual M near zero beyond this interval. No finite h total sign because memory remainder unknown. Compare known R3 true |F_bc″(0)|≥.0002227004, h²|F″|≈3.56e−9. Current static slope upper h|F′|~5.3e−6 far exceeds this curvature-derived scale; absolute pricing cannot decide. Even exact single-box M would not establish critical Jp upper.

## 4. Tiny exact stationarity optimization negative

Optional bc_small_stationarity.py reuses direct Q and projects under exact γ Wick norm onto six true stationarity-zero sources:
 L(q_b f_b−q_c f_c), L(f_b f_c), L(f_b²), L(f_c²), L(S_L), L(S_H).
For each candidate subtract exact γ-mean fraction of L f_b (actual stationary mean zero too). Exact 6×6 Fraction Gram solve; verifies residual γ mean0 and orthogonality to all six. Small graph, no degree10 or old 7959 graph, 22775 distinct words, no new physical data. Result norm²≤.000002388835, norm≤.001545585527, **|M_bc|≤.000657170173**, |F′|≤.001314340345, linear h bound .000005257362. Only ~0.342% improvement relative direct norm; stopped. This demonstrates six ordinary low-order control sources do not bridge the critical signed fee. No source sign, no frozen h result; preserve all terms, select no physical outcomes.

Artifacts M_BC_STATIC_PREFLIGHT.json, M_BC_STATIC_DIRECT_WICK.json, M_BC_STATIC_SMALL_STATIONARITY.json contain exact rational bounds and source hashes. No external source fetched, no new physical integration. Gate D NOT PASS.
