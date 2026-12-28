# 原真实 R3 active b,c score calibration 的小型严格数值价

原 continuous stationary M1, R3, H=0,r=u=1,g=.02, 123 real Fourier modes。b=(1,1,0),c=(1,2,0) 代表同共轭壳；仍为原实际 b,c 读出和 h=.004。不新增物理路径、旧高阶图或确认。使用已恢复 exact original source certificate（ca938c0 / collaborator archive SHA verified by root），仅计算小型比较 Wick 源与有理 price。This is actual finite-R diagnostic, not critical-family inference or time-arrow upper.

## 1. Exact physical mode-current trace, using source D rather than full Fisher Cauchy

Real pair q_i=(q_i1,q_i2), complex X_i=(q_i1+iq_i2)/sqrt2. True current v=b−score, v_i real pair, complex v_k. From weighted solenoidality E[v_i·q_i]=0 (test S_i), true weak E div_i v_i=−E[v_i·score_i]. In original comparison rates qrate_k=K_k+2.974, actual D_k=(L+qrate_k)X_k. Thus score complex =−qrate_k X_k+D_k−v_k, and exactly
 **½ E div_i v_i = E(|v_k|²−Re bar v_k D_k).**
No need global Fisher upper. Similarly weighted half trace ½ E[S_i div_i v_i]=E[S_i(|v_k|²−Re bar v_k D_k)] (test S_i²/2). This current correction is signed, not assumed zero.

Existing original reference velocity U_k, actual v=U+T. Exact hodge_force/check.py defines raw quadratic coefficient y_{k,p,q}=(K_p+K_q−K_k)/100−.824/2 and gradient weighted sym g(k,p,q). Then **U_k=Σ(y−g):Y_pY_q:**, pure quadratic. Recovered density_history_filter/moments.py sign −1 indeed residual D−2U; sign +1 true D. All other linear/cubic terms of D retained. Exact
 **½ E div_i v_i = E Q_k+Re E[bar T_k(2U_k−D_k)]+E|T_k|², Q_k=|U_k|²−Re bar U_k D_k.**
Compute small signed polynomial Q_k (degree≤5), exact rational Wick products. No giant source inverse matrix. Price signed expectation with current exact restored Gaussian density radius σ=.4251917227372341 and cubic-average g4 center/radius ε=.345526233362120686. Original true residual T norm from recovered collaborator rg/transfer_check.md / partner/FINITE_GAP_OVERLAP_ZH.md:
 ||T_k||₂≤sqrt(center.json[Kin]['mu2'])+.015918660718898639245/sqrt(n_K),
 n_18=12,n_45=24 directed shell multiplicities.
True D−2U L2 price from exact γ second moment plus σ sqrt(old gamma fourth upper−gamma second²), with old moments.json v4 certified upper gamma fourth. These are actual already-paid residual moments, not assuming Gaussian actual law. All source file hashes in ACTIVE_BC_SCORE_PRICE.json (including root verified original code and collaborator proof locations). Signed trace remainder bounded by ±||T||₂||D−2U||₂ plus [0,||T||₂²].

## 2. Actual directed numeric trace / score intervals

Small exact source Q words b77382,c51863 (ordinary sparse Wick polynomial, no high source graph). Unaveraged sigma comparison already finite; cubic averaging (actual invariant ρ) and exact restored four-degree g4 improve:
| quantity | b K18 | c K45 |
|---|---:|---:|
| γ center Q | .006759047975 | −.002215318896 |
| actual g4 center Q | .006100287182 | −.002020621762 |
| true E Q interval | [.000653093854,.011547480510] | [−.003318245623,−.000722997903] |
| actual ||T||₂ upper | .010468576304 | .006146373974 |
| actual ||D−2U||₂ upper | .391825506508 | .238957341911 |
| half div current interval | [−.003448761359,.015758926812] | [−.004786966810,.000783501197] |

Both reference Q centers and even actual Q intervals opposite in sign, but **total actual half-div interval includes zero** due T remainder. No sign claim for full current correction. q_k residual complex convention consistent with original real pair factor2.

Actual P_i strict intervals from collaborator exact main/price.json:
 b[.04773414532264413481,.04776243956869114311],
 c[.02085181291032279400,.02085483890308803926].
Actual EZ g4/radius lower 3.570139535469, upper use prior tighter 4.37358222603. With r_eff=1+E Z/2 and true
 **δ_i^score=K_i+r_eff−1/P_i+½ E div_i v_i≥0**
 (previous exact active radial score theorem), directed outward:
 **δ_b^score∈[0,.265596043543], δ_c^score∈[0,.237072352028].**
Nonnegativity plus upper current trace and P_i gives independent stronger actual mass consistency lower E Z≥3.899437521974 (already certified true source, not new data). Lower δ remains0. All exact rational source bounds retained.

## 3. Nontrivial genuine original R3 marginal relative Fisher/KL price

Actual C_i^ρ=Tr Cov(full score_i|joint b,c), λ_i = true marginal radial score. Exact previous δ identity yields
 E C_b^ρ≤.531192087085, E C_c^ρ≤.474144704056.
True paired b,c latent marginal ρ_bc relative to independent matched product Gaussian γ_{P_b}⊗γ_{P_c}, real cosine/sine covariance P each, has weighted relative Fisher half norm
 Σ_i P_i E[S_i(λ_i−1/P_i)²]≤Σ_i P_i δ_i^score.
Gaussian tensorized anisotropic LSI (applied to actual marginal, not replacing it) therefore gives
 **KL(ρ_bc || γ_{P_b}⊗γ_{P_c})≤.017629620690**
 with b,c contributions .012685514980 and .004944105710. This is an actual finite-R static marginal closeness result, not full field Gaussian approximation, not an arrow entropy, not high-moment bound or uniform critical control. Gaussian product is only comparison with exact matched second moments. Data processing permits the same static closeness upper after identical independent detector noise if wanted, not movie direction inference.

## 4. Weighted W_i remains unpaid; do not guess T² weighted

For actual radial power criterion W_i^score=M2−2+Pδ_bare+(u/2)Cov(Z,S)+(1/2)E[S div_i v], exact g4 price of static terms S_i² and Z S_i yields only broad:
 b M2∈[1.369116411295,2.629461222557], Cov(Z,S_b)∈[−.053575141045,+.060274610541],
 c M2∈[1.553879597920,2.445860489251], Cov(Z,S_c)∈[−.020546723611,+.021813784702].
Using conservative old EZ interval, static-only W b∈[−.665513618393,+.671531358017], c∈[−.459988429182,+.461695147520]. These are static pieces, not bounds on nonnegative total W^score. Extra weighted current trace requires actual E[S |T|²] or more direct signed source. Recovered T L² alone cannot pay it (S unbounded). No assumed moments, no further weighted high-degree contraction. Hence true symmetric or full active power propagation residual at fixed h remains unpaid; small δ or marginal Gaussian KL alone does not bound fourth/mass-weighted errors.

## 5. Reproduction and scope

active_bc_score_price.py uses exact Fraction Wick contraction (small explicit polynomial source), exact cube averaging and original g4 coefficient convention/rounding. finalize_price.py records actual EZ consistency and relative KL consequences by directed rational arithmetic; ACTIVE_BC_SCORE_PRICE.json stores exact source bounds, all original proof hashes and diagnostics. Decimal displays are outward according to script; exact rational fields retained. No old large certificate replay, no new trajectories or graph. This is a real finite-R calibration bound and specific weighted obstruction, not established Jp scaling or Gate D.
