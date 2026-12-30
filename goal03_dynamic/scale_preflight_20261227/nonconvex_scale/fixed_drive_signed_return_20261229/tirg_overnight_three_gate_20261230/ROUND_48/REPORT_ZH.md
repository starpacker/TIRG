# 夜间并行轮 48：原 coarse split 精确 martingale 校正，R5 假记忆负号与表面响应增强均被重新核查

**Gate D OPEN。** 本轮只复读原已授权 R4/R5 零场静态开发档案，**0 新物理积分**，严格使用原数值 coarse split 的已记录 Gaussian transition。解决 ROUND47 Euler-residue proxy 尚未精确的问题：R5 负曲率名义符号几乎全部来自有限窗口 martingale realization，不是粗细步长 bias；另外直接删除所有可预测 past 乘未来增量噪声，大幅降低真实有限-lag memory test 的噪声，并复查固定场微扰的 finite-horizon response。保留真实时长、原场化协议、确认集封存，绝不将数值 control 的探索结果宣称 true critical limit。

## 1/3. 原 coarse split transition exact polynomial stationarity audit

原已有 `first_gate_R5_R6_matched_diagnostics_20261230/field_response_posthoc.py` 记录 original fixed split mass m 的确定性求根，以及 scalar q coarse transition:
  q_{i+1}=q_i+β b_i+√v ξ_i, ξ_i~N(0,1) independent of full past,
  β=R²(1−e^{−mH})/m, v=(1−e^{−2mH})/(mR), H=coarse engineering step.
这里 b_i 是原档案 recorded physical b_q(X_i)，V=R³，Vv/(2β)=(1+e^{−mH})/2。
R4/R5 retained coarse physical interval .048, β slightly smaller. Fine retained only every second fine-step，未保存 intermediate b；不把下面 one-step exact identity 错用于 fine。原 coarse split m 求根与既往 field-response script 一致。本次无模拟，无用额外 noise 重跑。

对固定训练 q predictor p，primitive F'=p（多项式），定义 N transitions 上
  J_i= E[F(q_{i+1})−F(q_i)|X_i]
     =Σ_{k=1}^{degF} F^(k)(q_i)/k! · E(β b_i+√v G)^k.
Exact Gaussian moment recurrence m_0=1,m_1=βb_i,m_k=βb_i m_{k−1}+(k−1)v m_{k−2}, G standard. Let
  H_i=J_i−β b_i p_i−v p_i'/2 (includes β²b_i² p_i'/2 and all higher terms),
  M_i=F(q_{i+1})−F(q_i)−J_i.
M_i martingale increments under true coarse-step law even at finite burn; no stationary assumption. Algebra, for left-endpoint empirical average:
  2(V overline{bp}+overline{p'})
   = 2V/(βN)[F(q_N)−F(q_0)] − (2V/β)overline{M}
     +2(1−Vv/(2β))overline{p'} −(2V/β)overline{H}.          (1)
The last two terms = **exact finite-step-to-continuum correction**. At true discrete stationary law E J=0; the remaining step correction is not a statistical fluctuation. At finite window, (1) separates endpoint, exact realized stochastic term, and step correction, not requiring stationarity. All terms computed from previous raw q,b; no fake resampling or innovation assumption beyond documented coarse-step Gaussian law. In code algebra residual <10^-8 on every chain/degree/half, actual typical output near floating zero.

Original continuous q curvature defect upper U_dir=2Λ−2B+V E(b−p)² and U_mom=2Λ−B+V E p²+2E p' (stationarity makes equal). Here B=V E b², Λ=τ+E(q²+A)/6. Empirical discrepancy U_mom−U_dir is (1). Note β is step gain, distinct from B. This is a proof-quality accounting identity for *archived numerical transition*, not confirmation error bound for continuum stationary population.

### Numeric exact split correction on real archived development, degree3 crossfit

R4 and R5 same raw SHA and chronology as ROUND47, 4 training/held-out chains; crossfit predictors trained on other three chains, degrees1/3/5 and independent score matching all retained. Below coarse-step left-endpoint results, 4 chains average:
|R|τ|β|U_dir|U_mom|endpoint|scaled mart|step correction|U_dir−mart|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|−.234|.047576|+.01793|+.04171|+.01787|−.00496|+.00095|+.02289|
|4|−.15625|.047684|+.00727|+.02527|+.02070|+.00340|+.00070|+.00387|
|5|−.234|.047572|**−.10984**|+.04769|+.00130|**−.15423**|+.00200|**+.04438**|
|5|−.15625|.047678|**−.10818**|+.02904|+.00074|**−.13502**|+.00148|**+.02683**|
Correction U_dir−mart subtracts the known realized zero-mean martingale term from the upper estimator (retains endpoint and discretization correction). Positive upper is not evidence of positive true Γ or Markov; just **no negative certificate**. R5 deep corrected 4 chains [.05381,.06632,.04832,.00909] all positive; shallow [.03154,.04139,.03865,−.00425], no consistent negative. This is stronger than ROUND47 heuristic Euler proxy: finite-step correction ~.002, whereas apparent negative ≈.11 arose from exact sample martingale fluctuation ≈−.15. R4 step bias similarly small. Consequently do not blame original coarse/fine resolution for that sign or count their shared noise realization twice.

### Exact conditional bracket / Gaussian first-chaos decomposition

Gaussian Taylor increment M_i has Hermite decomposition in ξ_i:
  M_i=Σ_{k≥1} d_{ik} H_k(ξ_i),
  d_{ik}=v^{k/2}/k! E[F^(k)(q_i+β b_i+√v G)|X_i].
Conditional variance Σ k! d_ik² (also independently recomputed via raw Gaussian moments of squared polynomial). Code verifies both martingale replay and conditional variance identities, every row; no new generated random numbers. For scaled sum c_ik=(2V/(βN))d_ik:
  bracket S=Σ_i Σ_k k! c_ik²,
  first M1=Σ_i c_i1 ξ_i (predictable coefficient, exact conditional Gaussian martingale), S1=Σ_i c_i1².
Actual R5 fine? Here coarse only: deep first-chaos bracket fraction .98585, shallow .98918; average M1=−.14896/−.13130, higher chaos=−.00526/−.00371. Full predictable bracket SD nominal ≈.1590/.1415 per chain. The discrepancy is overwhelmingly ordinary Gaussian innovation, not an exotic rare heavy polynomial remainder. 
For a fixed mixture precision v0=.01, true conditional Gaussian exponential martingale yields e-value:
  e=√[v0/(v0+S1)] exp[M1²/(2(v0+S1))],
conditional on independent training chains, expectation 1. Per-chain displayed mixture reference radius √[(S1+v0)log((S1+v0)/(v0 δ²))] with δ=.05. Not a pre-registered confirmation CI and no combination of crossfit chains as independent tests; it merely correctly prices the realized linear noise. R5 deep log e ranges [−.567,.238], shallow [−.483,.279], all much below log20; linear realized terms sit far inside reference radii (.47–.55 deep/.43–.50 shallow). Predictable bracket is observed, not a population variance estimator without further assumptions. Original sample finite stationary uncertainty remains.

## 1/3. True finite-lag Markov residual test: subtract all future q innovations without changing expectation

ROUND47 population reversible scalar Markov test: arbitrary fixed predictor p(q_n), E[(q_{n−ℓ}−p)(q_{n+ℓ}−p)]≥0 if exact stationary reversible scalar Markov. For continuous stationary scalar diffusion projection, Markov would require reversible zero flux; for discrete numerical projection need NOT automatically assume reversibility. At finite coarse step we use test as a descriptive diagnostic, not a new exact Markov gate.

Original exact split q_{n+ℓ}=q_n+βΣ_{j=0}^{ℓ−1} b_{n+j}+√v Σ ξ_{n+j}. Past centered residual q_{n−ℓ}−p(q_n) is ℱ_n-measurable; each future ξ mean zero given ℱ_{n+j}. So replacing the future q by **q_n+βΣ forward b** has exactly same expectation of cross product, regardless stationary or Markov. This is a genuine martingale control, not a model predictor: use actual stored future b along the same path, no integration. Last-step-only conditional substitution at n+ℓ−1 is also exact but less powerful. Crossfit p from independent other chains (fit average of pair endpoints), all fixed lags retained. Single-pair second moment can be greatly reduced; overlapping-window total variance not assumed independent.

Coarse, degree3, original physical lags .048×(1,2,4,8,16,32,64). Below mean V/s² scaled residual products for selected raw → all-future controlled:
|R|τ|.048|.096|.192|.384|.768|1.536|3.072|
|---:|---:|---|---|---|---|---|---|---|
|4|−.234|.281→.049|−.289→.040|−.171→.039|−.106→.031|−.035→.032|−.023→.018|.015→.003|
|4|−.15625|.267→.042|−.301→.037|−.177→.037|−.105→.032|−.028→.034|−.010→.020|.027→.005|
|5|−.234|−.195→.178|.532→.142|.193→.116|.080→.082|.113→.078|.071→.059|−.008→.017|
|5|−.15625|−.213→.175|.523→.148|.184→.126|.067→.087|.103→.085|.063→.066|−.017→.016|
All pooled previously negative lag estimates became nonnegative under exact control; even individual-chain variability remains and some controlled values negative. At lag1 raw/controlled single-pair second moment ratios ≈1046,1384,264,258 respectively; at larger lag gain falls. This directly shows raw finite-window sign was dominated by future innovation noise. It is NOT proof true memory defect positive, q Markov, or a population lower bound. Useful exact control for later authorized data (if any), without substituting a Gaussian hidden proxy.

Original coarse Gaussian conditional prediction cost diagnostic:
  E D(P(q'|full X)||N(q+β p(q),v))=β²/(2v) E(b−p)²
    = I(q';X|q)+E D(P(q'|q)||proposed kernel).
With frozen p predictor this is exact upper of conditional transfer at one step and includes p misspec/non-Gaussian mixture. Nominal held-out sample costs deep R4 .0003383 vs R5 .0004300 nat/step, shallow .0002217 vs .0002916, not population certified. It is causal prediction information, NOT time reversibility; do not count as GateD Jp term.

## 1. Exact finite-horizon conjugate field response from existing ORIGINAL trajectories, with causal score controls

Previous actual `FIELD_RESPONSE_POSTHOC` used exact coarse transition score for a tiny uniform added physical drift h, keeping original split mass, all other b and initial distribution fixed. No new experiment/intervention. Per step score s_i=β ξ_i/√v; S_j=Σ_{k<j}s_k. For horizon ℓ the derivative of E q_ℓ is R_ℓ=E[q_ℓ S_ℓ]. Use exact q telescoping:
  E q_0 S_ℓ=0;
  E[√v Σ ξ · S_ℓ]=βℓ;
  E b_j S_ℓ=E b_j S_j (future score martingale).
Thus two unbiased controls for the *same finite-horizon discrete response*:
  **R_ℓ=βℓ+β E Σ_{j=0}^{ℓ−1} b_j S_j
       =βℓ+β E Σ_{j=0}^{ℓ−1}(b_j−b_0) S_j.**
The latter subtracts initial predictable baseline; all terms calculated by prefix sums using existing true q,b and Gaussian residuals. Initial distribution is unperturbed; response not measured equilibrium FDT nor independent calibrated static susceptibility. Raw comparison uses held-out training-chain fixed centering (instead of future-contaminating whole validation-chain mean).

Selected coarse actual short horizons: raw estimate / initial-drift baseline control (R4,R5 same τ):
|τ|R|T=1.008|T=2.016|T=3.984|T=8.016|
|---:|---:|---|---|---|---|
|−.234|4|.8485/.8452|1.4547/1.4202|2.1550/2.0599|2.7379/2.4993|
|−.234|5|.9815/.8440|1.7264/1.4248|2.7578/2.0358|3.7863/1.8614|
|−.15625|4|.8743/.8808|1.5531/1.5389|2.4390/2.3933|3.3442/3.2421|
|−.15625|5|1.0354/.8785|1.8816/1.5350|3.1580/2.3235|4.6429/2.4861|
R5 apparent raw early response enhancement over R4 vanishes with same-estimand control. At 1.008 physical, R5 deep control chain [.822,.859], shallow [.857,.893], ranges similar R4 [.831,.858] and [.869,.890]. Single-window second moment improvement ~4-7 at T≈1, but rapidly degrades; at horizons 16–32 control becomes high variance with negative estimates for some chains. All estimates including failed long horizons retained; no claim static response equal, static ξ finite, or theorem of no criticality. FDT comparator V E[(q0−m0)(q0−q_T)] also retained, assuming stationarity to interpret as χ−C(T). It differs from true conditional field response in non-equilibrium and in finite burn.

**判决**：使用 exact split martingale now explains R5 spurious apparent curvature sign and raw finite-horizon response enhancement without new integrations. Actual first gate still needs genuine original stationary thermodynamic critical response and ξ divergence (or strict exclusion), cannot squeeze proof from the same finite-window paired samples. Gate2 same-family fixed observed KL and Gate3 independent z/θ/Jp remain OPEN. This is a real reanalysis of prior authorized development, not new physical data; no confirmation opening.

Reproduce with saved raw archive root: `python split_audit.py --root <root>`, then `python compact_summary.py`. Only derived summary and analysis code committed, raw trajectory SHA matches ROUND47; no raw file upload. 
