# Original fixed nonzero g=.02 R3: same B c-leg finite-gap signed witness, direct nonperturbative certificate

Original continuous active stationary M1 R3 r=u=1,H=0,g=.02, 123 real Fourier modes, original B camera triad k_i=(1,0,0),(1,1,0),(-2,-1,0), fixed h=.004. No new samples, no calibrated branch or protocol change. Companion true passive weak pure-J Hodge and finite-gap proof used same f=X_c,gtest=X_aX_b (c=(2,1,0)); total physical beta weak sign predicts Δ=E[bar f(0)gtest(h)−bar f(h)gtest(0)] positive at small positive physical amplitude. Here actual original fixed drive is certified directly from two already protected aggregate finite-time rows and a NEW exact triple increment bound. This is not a mathematical Taylor remainder bound but a true endpoint sign proof avoiding homotopy. No confirmation or Gate D claim.

## 1. Three exact original legs and protected aggregate rows

For each i, f_i=X_{k_i}, g_i=X_{k_j}X_{k_l}, W_i=Re Eμ[g_i(0) f_i(h)− f_i(0)g_i(h)]. Independent circular readout noises preserve each mean (three distinct modes, no same-camera conjugate pair; independent across frames). In particular W_3 is NEGATIVE of Δ above, since f_3=bar X_c.

Archive `recovery_archives/collab/TIRG_Phase03_mixing/base/density_tri_velocity/PROOF.md`, tight.json certifies t·W/h∈[.004017864638848425287659,.004223367947285670967029], t=(63861/67435,197922/337175,−166227/337175). Independent protected `base/density_tri_sharp/PROOF.md`, bound.json certifies wtilde·W∈[.000011508098131048195,.000012101866714003277], wtilde_i=h w_i/I_i, w=(−.115,−.195,−.92), u_i=(12,21,48), I_i=(e^(−u_i h)−e^(−(81−u_i)h))/(81−2u_i). Both actual original same model, same h. These aggregate statements alone do not prove individual leg sign.

New exact algebraic third relation: write x_i=X_{k_i}(0), y_i=X_{k_i}(h), Δ_i=y_i−x_i. Expansion gives Σ_i(g_i(x)y_i−x_i g_i(y))=−(∏y_i−∏x_i)+∏Δ_i. By actual stationarity
  **Σ W_i=Re E[Δ_1 Δ_2 Δ_3].**
Not asserted zero at finite h. Need |Σ W|≲1.8e−5 to separate c leg.

## 2. Actual OU innovation decomposition and exact integrated Malliavin estimate

Use existing active density comparator γ=N(.824e0,diag(q)^−1), q_i=K_i+2.974, actual χ² radius σ=.4251917227372341. This is mathematical reference for moment bounds/linear variation of constants, not replacing true dynamics. For each nonzero mode actual D_i=b_i+q_i X_i; exact
  Δ_i=A_i X_i(0)+U_i(h)+E_i,
  A_i=e^(−q_i h)−1, U_i=√2∫_0^h e^(−q_i(h-t))dB_i(t), E_i=∫_0^h e^(−q_i(h-t))D_i(X_t)dt.
Here B_i circular complex unitary transform of true independent real Brownian, E|U_i|²≤2h, same-frame Gaussian independent initial X0, U_j and U_k have E U_j U_k=0 (distinct charges nonopposite). All hold in original active path. Let V_i=A_i X_i(0)+U_i.

No-E triple expectation = product A times E original stationary neutral triad; |E Re triad|≤.000101134973092449428 from exact archive angle.json. Imaginary reflected part zero. |A|≤qh. 
Terms with two E use Hölder 4,4,2: ≤h² ||D_i||4 ||D_j||4 (|A_k| ||X_k||2+√(2h)), and three-E ≤h³∏||D||4.

For one-E term E[E_i V_j V_k], do NOT take absolute U innovation independently; expand V_j V_k. No U part ≤h |A_j A_k| ||D_i||4||X_j||4||X_k||4. For one U use Gaussian integration by parts conditional initial X0 on original Brownian. For any t, U_j(h) derivatives only times s≤t. Complex nonconjugated noise selects conjugate coordinate direction e_{-k_j}, two √2 factors yield2. Actual physical tangent J_{t,s} (sensitivity w.r.t. state) op≤1 from original R3 global synchronous contraction Db_sym≤−I, certified in earlier true physical response Gram. Duhamel exact fixed-coordinate estimate
  J_{t,s} e_{-k_j}=e^(−q_j(t-s))e_{-k_j}+
      ∫_s^t J_{t,r}(Db(X_r)+diag q)e_{-k_j} e^(−q_j(r-s))dr.
Define C_j=||(D D_full)e_{-k_j}||_{L²μ}; difference L²≤(t-s)C_j. Thus one U integrated price
  h² [|A_j| ||X_j||2 ||∂_{-k_k}D_i||2 + |A_k| ||X_k||2 ||∂_{-k_j}D_i||2]
  +h³/3 ||∇D_i||4 [|A_j| ||X_j||4 C_k+|A_k| ||X_k||4 C_j].
No absolute X-U independence assumption involving D; Malliavin derivative of X0 zero since initial stationary law independent of driving future Brownian. Conditional Gaussian IBP implemented analytically, no path simulation.

For two U, E U_j U_k=0 exactly, so second integration by parts yields Hess D_i term with J_j,J_k and derivative-of-tangent term. Four noise/derivative factors total4. Difference between Hess pairing with true tangents and anchored fixed coordinates bounded by ||Hess D_i||₂[(t-s)C_j+(t-r)C_k] using pathwise J contraction for one factor. Derivative-of-tangent (second Malliavin) via actual second state drift D²b and contraction; L² norm bound by ∫_max(s,r)^t ||D²b||op,L², here safely t B2. Integrated bound is
  4h³/3 ||∂_{-k_j}∂_{-k_k}D_i||2
  +h⁴/2 ||Hess D_i||2(C_j+C_k)
  +h⁴ ||∇ D_i||2 B2.
These coefficients exact from triangle/square integrals, upper bounds drop all exponential dampings. Complex norm unitary, multilinear D²b bound extends directly complex because spatial products Cauchy. No conjugate contraction since distinct triad charges. For fixed R localization and true polynomial stationary moments justify Gaussian IBP and derivative flow existence; actual global contraction pays first tangent, variation formula and L² D²b pays second. No need actual reverse tangent.

## 3. Exact actual moment upper bounds, no new integration

Centered Y=X−.824e0. True D_i normal-order coefficients under γ:
  degree1=(2.974−1−.824²/2−Σ q^-1/2)Y_i,
  degree2 ordered p+q=i: (.01(K_p+K_q−K_i)−.824/2),
  degree3 ordered p+q+r=i: −1/6.
Constant D_0 irrelevant for differentiated column. All retained masks. Exact match archived hodge_force/check.py e1 and density_history_filter/moments.py. For actual D_i L4 use old strict original moments norm4_squared (sqrt): a,d,c (c same cubic orbit as -2,-1). For derivatives exact finite Wick norm by rank, differentiating normal monomials lowers same index; complex conjugation gives factorial multiplicities and q^-1 products. True μ transfer via ||ρ||2≤sqrt(1+σ²). For L² use rank Gaussian L4 constants (1,3^(1/4),15^(1/4) for ranks0,1,2), vector/complex extension by real component Cauchy. L4 actual gradient uses rank Gaussian L8 hypercontractivity 7^(rank/2), density transfer (1+σ²)^(1/8) explicitly (corrected exact replay). True X_i2≤√[(1+σ)/q_i], X_i4≤[(2+σ√20)/q_i²]^(1/4) from exact circular Gaussian moments, center shift zero for observed modes. True E Z bound from centered comparator:
  E Z ≤ Σq^-1+σ√(2Σq^-2)+.824²+2*.824σ√q0^-1.
Physical D²b[v,w]=−u P(φvw)+2g P(∇v·∇w), ||D²b||op≤123√Z+2g*81√123 by Parseval/pointwise complete real Fourier basis; B2≤300.769281 by actual moment bound. All these are source-only exact rational upper bounds with directed integer square roots.

Result total |Σ W| ≤ **1.110613809038e−5** (exact rational in LEDGER.jsonl). No-E 7.79844e−8; one-E without U 5.75024e−6, one-U fixed-direction corrected 1.61224e−6, two-U 1.66089e−6, two/three E about2.005e−6. Crude full-gradient-only version 2.8216e−5 fails, preserved; directional tangent Duhamel is essential.

## 4. Exact finite-g c-leg sign and relation to weak result

Solve 3×3 linear system with two protected aggregate rows and S=ΣW bounded above. For numerical rigor each exponential weight computed by exact alternating rational brackets degrees12,13 (arguments<1), interval determinant separated from zero. Coefficients W_c≈.4585716059(t·W)−1.753826087(wtilde·W)−.6709140277 S. Directed rational exact result:
  **W_c∈[−852236753/(4×10^13),−1246268097/(2.5×10^14)]**
  = [−2.1305918825e−5,−4.985072388e−6].
Therefore actual fixed nonzero g=.02 original B same c-leg antisymmetric pair Δ=−W_c≥4.985072388e−6>0, consistent with true passive weak *total physical β* derivative sign (pure J negative but β=−J−λ, pure gradient first arrow zero). Polynomial expectation preserved by original independent Gaussian detector as above; no changed witness. This establishes actual fixed frame sign directly, not a bound on deviation from first-order weak slope, and does not infer full KL scaling or pJ. Existing original B aggregate KL lower unchanged unless separately using appropriate second moment.

For completeness homotopy Taylor approach: odd parity Δ(−g)=−Δ(g), weak derivative lower gives |g Δ′(0)|≥5.33524e−7. Suffices sup|Δ'''|<.400153 at .02 (or normalized even K=Δ/(2gh), |K''|<16.67264). Available full Neumann norm via radial IBP ||β f||²≤243²*6(N||f||²+||∇f||²) yields g times bound about132, not certifying series. True third path score involves stationary r3+3r2M+3r1(M²−Q)+M³−3MQ; no parity guarantee cubic cancels. Zero-mode shift d leaves measured nonzero camera paths but induces quadratic gradient −ud/2 P Y², mass shift ud²/2, field −rd−ud³/6, not a free cancellation. Thus actual direct certificate above avoids unpaid homotopy remainder entirely.

Reproduction check_triple.py > LEDGER.jsonl; protected source hashes and prior contraction references maintained. No new actual simulations, no calibrated branch, no changes to original protocol or confirmation. Gate D remains open.

Independent peer audit after correcting the L4 density factor to exponent 1/8: fresh no-write script replay exited 0, exact directed interval matched. Checked actual continuous stationary R3 contraction from the previously certified weighted-Bernstein 1026 calculation (Db_sym≤−I with saved positive .1792 stiffness margin at r=u=1,g=.02), Wick centering, derivative unitary norms, Malliavin factors 2/4, tangent/second tangent estimates, and both archived row conventions. No additional error found. The audit does not add coverage to the original conditional archived moment premises.
