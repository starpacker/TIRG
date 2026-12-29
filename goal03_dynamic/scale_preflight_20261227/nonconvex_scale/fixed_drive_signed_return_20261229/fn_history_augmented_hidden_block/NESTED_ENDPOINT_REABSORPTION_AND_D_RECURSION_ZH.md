# Augmented hidden sign saturation audit: covariance reabsorbs physical mismatch; exact between-sign recursion

No new physical integrations. Original stationary M1, fixed h=.004 five frames. This is further audit of REPORT_ZH.md and fn_history_joint_hidden_return_projection, not a new gate claim.

Hidden short-window sign theorem checked in actual report TIRG_Phase03_hidden_return predecessor (Library libfile_fde3_f-8f69d96786dc819198c5c54775b010dc_47b7e4df25f48191bc71c39899f313f8, §1,§2.1): original H_ext=0, continuous active stationary, sharp sphere K=9|k|², u=R/3,g=s .02(R/3)^−1/2, |r_eng|≤CR², retains zero mode. For any predetermined hidden short interval length ℓ R^-2, fixed finite times' zero mode and cubic spatial means provide time-reflection invariant S_I with P(S_I≠s)≤C e^-cR³. Explicitly no extra detector frames, no assumption single-frame magnetization concentration. This exactly fits analytical physical-forward block H of previous report (stationary extension for endpoint frames). No replacement of actual measured p_B by hidden classifier, no relation R~ξ assumed until independently proven.

## 1. Saturation mismatch is exact conditional within-hidden-block covariance

Use previous fixed-cut Z and physical-oriented H; pre/post kernels aσ,bσ for forward physical windows (appropriate playback ordering), adjoint versions aσ†,bσ†. At physical label s, define ACTUAL label-specific even/odd marked kernels
 F_a= s(a_s+a_s†)/2, G_a=s(a_s−a_s†)/2,
 F_b= s(b_s+b_s†)/2, G_b=s(b_s−b_s†)/2.
When conditioning on H, their means over actual s are m_a,n_a and m_b,n_b in prior report. All formulas tensor-valued for arbitrary bounded joint tests.

At fixed Z, direct actual joint complement of s gives
 **C_o+D_o = Cov(F_a,G_b|Z)−Cov(G_a,F_b|Z)** (integrate Z).
Proof pointwise F_a⊗G_b−G_a⊗F_b=(a†⊗b−a⊗b†)/2 (s²=1); conditional full block+sign product uses actual endpoints. Means' product has exactly collaborator V_o and signs. Taking tower covariance over H yields
 Cov_H(m_a,n_b)−Cov_H(n_a,m_b)
 + E_H[Cov(F_a,G_b|H,Z)−Cov(G_a,F_b|H,Z)].
Binary sign covariance at fixed H equals the previous
 **½E_H[(1−d_I²)(δ_a0⊗b0−a0⊗δ_b0)]**.
Thus saturation error bound 8e_R is correct but only bounds this inner conditional sign covariance. It DOES NOT remove physical residual C_o+D_o: all signal not in V_o is carried by outer hidden covariance when sign is known inside H. This precise tower identity prevents falsely interpreting exponentially small mismatch as exponential cancellation of total arrow.

## 2. Opposite endpoints conditionally independent at center: collapse exactly to original single-state C+D

Let I=(full center state X_τ,s,Z). With physical-oriented H, a†,b† depend only physical left endpoint and actual past kernels; a,b physical right endpoint and future kernels. Given center X_τ and drive sign s, two endpoint halves independent by true stationary Markov property. Cut Z only independent noise from center, so conditioning it preserves independence. At endpoints of original movie extend stationary path analytically (no extra measurement).

Pointwise skew F_a⊗G_b−G_a⊗F_b cancels same-side products and leaves ONLY opposite endpoints a†⊗b−a⊗b† over2. Therefore
 E[F_a⊗G_b−G_a⊗F_b|I]
 = E[F_a|I]⊗E[G_b|I]−E[G_a|I]⊗E[F_b|I],
since opposing endpoint products factorize. Equivalently conditioned I covariance difference exactly zero. Conditional means of each endpoint prediction given center are ORIGINAL center-state forward/adjoint window kernels (actual semigroup composition over half-short-block+remaining gaps, not endpoint approximation). Hence

 **Cov(F_a,G_b|Z)−Cov(G_a,F_b|Z)
 =Cov(E[F_a|I],E[G_b|I]|Z)−Cov(E[G_a|I],E[F_b|I]|Z).**

This is exact reabsorption into original center state, no small ℓ needed except cut isolation from other noisy frames. Saturation chooses where the residual lives but not its total. It could still help a source-specific inequality for outer covariance; no such gain from sign error alone.

Now split center law by s. Within-sign covariance of center marked kernels (s constant) is exactly original true C_o (hidden state correlations between past/future predictions). Between-sign covariance for σ=± binary has rank-one factor π+π− and differences of marked conditional means: difference of s-marked means equals SUM of the two raw sign means. Thus between-sign term
 π+π− [(ar a_++ar a_-)⊗(	ilde b_++	ilde b_-)−(	ilde a_++	ilde a_-)⊗(ar b_++ar b_-)]
with ar a=(a+a†)/2 center-conditional on s,Z, 	ilde a=(a−a†)/2, equals original D_o (pre time odd sign−, post+). No hidden covariance in this between-sign rank-one part. Thus original C,D decomposition recovered exactly; hidden block mismatch cannot be advertised as removal of these physical sources.

## 3. Rank-one D_o is actual shorter-window direction plus a measured correction

Audit root new D_o expansion. At full noisy cut Z, let πσ=(1+σ d_Z)/2. For true window conditional kernels L_{σ,ε},R_{σ,ε}, define equal-sign mean and half-difference bar L_ε=(L_{+,ε}+L_{−,ε})/2, L1ε=(L_+−L_-)/2; use actual mixture L̃_ε=Σπ Lσ,ε=bar L_ε+d_Z L1ε and actual sign-mark A_ε=Σσπ Lσ,ε=L1ε+d_Z bar L_ε. R side same B. Subscripts s,o playback half-sum,half-difference. Exact (1−d_Z²)bar L_o=L̃_o−d_Z A_o, same R. Then

 D_o=∫[(bar L_s⊗(R̃_o−d_Z B_o)+(L̃_o−d_Z A_o)⊗bar R_s)]dν
 =∫[L̃_s⊗ R̃_o+L̃_o⊗ R̃_s]dν + Rem,
 Rem=−∫d_Z[L1_s⊗R̃_o+L̃_o⊗R1_s+bar L_s⊗ B_o+A_o⊗bar R_s]dν.

All kernel equal means bar L_s,bar R_s probability, raw sign half-differences L1_s,R1_s TV≤1. d_Z=E[s|Z] has L²≤p_B. Actual mixed playback odd kernel L̃_o is E[ε 1_X∈dx |Z] and thus TV L²≤||E[ε|Y^B]||₂≤J_B (conditional Jensen using original full fixed B movie). R same; marked A_o,B_o bounded by J_B via sε. Four terms each ≤p_B J_B by conditional Cauchy. Hence **||Rem||_var≤4 p_B J_B**. No denominator even if d_Z≈±1, and no hidden norm.

The leading rank-one term uses actual mixture subwindow kernels; TV upper is sum of shorter observed mixed-playback direction TVs with full B cut Z. These subwindows still include third-leg e at cut, so not automatically pure common lower-dimensional direction. Condition out e exactly: Z=(z_c,e), z_c common two-leg cut. Conditional e law given z_c independent playback by stationarity. Then

 E[L̃_s⊗R̃_o|z_c]= E[L̃_s|z_c]⊗E[R̃_o|z_c]+Cov_{e|z_c}(L̃_s,R̃_o),
and same other term. Products of means are actual shorter COMMON subwindow direction kernels. Their TV norms ≤the two shorter common movie TV arrow norms (each includes z_c deterministically only once). Remaining extra-e covariance signed measure
 Cov_{e|z_c}(L̃_s,R̃_o)+Cov_{e|z_c}(L̃_o,R̃_s)
is genuine conditional-prediction covariance, not bounded by observed p_B alone. Indeed combined inversion and half-period translation fixes b,c and flips e, exchanging physical drives. Sign-mixture window kernels L̃ε,R̃ε are EVEN in e (complex phase reversal); so their covariance concerns even conditional e variation, not the odd observed drive mark. This is actual symmetry of original camera, not generic independence.

For common movie of N≥3 frames choose interior cut. With V_o already ≤2p_BJ_B, full directional TV A_N obeys
 **A_N ≤ A_{N_L}+A_{N_R}+6p_BJ_B + ||C_o||_var+||extra-e covariance||_var**, 
 N_L,N_R≥2 shorter common blocks (each includes cut frame; conditioning accounts duplication, full output no duplicate). Same full original five-frame p_B,J_B upper bounds all subset observed posteriors. Repeat down to N=2 base if actual C_o and extra-e covariance at every cut paid. Alternatively choose directly common cut z_c: d=0,A=B=0 by drive invisibility of all common windows, D_o immediately two shorter common products without 6pJ, but V disappears and C_o different (must pay true conditional covariance). Do not assume full B C_o equals common-only cut C_o. This gives actual recursion reduction of between-sign debt, not total bound. For full H quadratic norm still need density/relative tail control; TV recursion alone insufficient unless strengthened at target squared scale via detector smoothing.

## 4. Physical unpaid term, not a gate pass

Within-sign C_o remains conditional covariance of true reached opposite-window predictors given real cut and sign, with true active low feedback. Previous high tangent contraction controls reached high gradients but not active conditional gap; angular/imbalance rank-one and mass cancellation pay specific forward source terms, not general covariance. Extra e conditional even covariance also not paid by odd drive posterior. Saturated hidden short block removes explicit mismatch term in auxiliary representation (8e_R), while covariance necessarily reabsorbs physical residual; no standalone total Jp consequence. Rank-one D_o recursion and fixed visible polynomial component from previous report are real reductions that identify where physical signed proof needed. Original common base two-frame and full A third-mode residual remain. No acquisition, Gate D unchanged.
