# 原 R3 fixed h：高 Hodge 主行与 actual score residual 的联合精确消元

Same original stationary continuous M1 (H=0,r=u=1,g=.02), b,c power, h=.004. No new integration, data, hidden graph or confirmation. Actual density estimates conditional on existing exact original sigma/g4 radius. This complements `tirg_bc_hodge_high_gradient/REPORT_ZH.md` and `fn_field_bc_hodge_cost/ACTUAL_BC_HODGE_DIRECTION_PRICE_ZH.md`.

## 1. Actual score cancels exactly, but kinetic cubic survives

Write s=∇log(ρ/γ), A=H∇f_i, R=T+Hs, true v=δρH+R, δρH=U−Hs. Let Tset denote high output rows (to distinguish residual T velocity). Then exact weak identity for arbitrary u in corresponding domain:

    − Eρ ∇_Tset u·A_Tset − Eρ u s_Tset·A_Tset
     = Eρ u div_γ,Tset A_Tset.                      (1)

Here (Hs)·∇f_i = −s·A. Proof: divγ A=divρ A−s·A and actual weighted IBP. For polynomial A and u=P_t f_j, cutoffs justified by true quartic tail and weighted parabolic energy; alternatively identity with compact tests then approximate using the finite polynomial L² sources and finite gradients. It holds without passive BL or replacing true propagation. If interpreting the two terms separately, score products require the true finite-R log derivative/weighted domain; the combined source uniquely extends polynomially. Insert A_Tset=−g∇_Tset U_i+E_i from root high gradient representation:

    divγ,Tset A_Tset=−g Lγ,Tset U_i+divγ,Tset E_i.

In particular actual ∇s and weighted score are absent; integrating first term in time using actual L†U_i yields precisely boundary plus drift mismatch `(D−2v)·∇U_i` and nonT reference operator. Since L†=Lγ+(D−2v)·∇, with D actual full drift residual and v true current,
    −g∫〈P_t f_j,Lγ,Tset U_i〉dt
    = −g[〈P_h f_j,U_i〉−〈f_j,U_i〉] +g∫〈P_t f_j,[Lγ,nonT+(D−2v)·∇]U_i〉dt.
This is the same boundary+transport debt in a form without relative score. No sign gained without actual transport bound. The e term is now divergence, not automatically as small as E_i gradient norm: kinetic rates multiply it. Pure high λ/J sign cannot follow from this cancellation.

For real Fourier input a=±i, A_k=Σ_a h(a,k)Y_{k−a}X_a/P_i. The real divergence term is zero coefficientwise: each Y_{k−a} derivative with respect to Y_k vanishes (a≠0), and X_a derivative at k=a carries h(a,a)=0. Thus explicit exact polynomial

    Q_Tset = − Σ_{k∈Tset,a=±i} q_k h(a,k)Y_{−k}Y_{k−a}X_a/P_i.

Full-threshold Q_all = U·∇f_i = 2Re X̄_i U_i/P_i, checked exact sparse Wick coefficient by coefficient. Thus joint coexact+score cancellation only returns smooth reference velocity, not a cancellation of the true physical high current. Two high partners k and a−k have same sign for K≫K_i, so one cannot assume their kinetic contributions oppose. This identifies the precise loss in replacing small e gradient by divergence.

## 2. Exact actual R3 directional prices

True squared-source prices are exact small Gaussian Wick contractions of Q_raw² (degree ≤6), cubic orbit averaged g4 radius intersected with sigma density ball; then divide by strict P lower. All source words ≤76/60, exact rational output. This doesn't use the high graph or new physical values.

| threshold K_* | b: actual ||Q_T||₂ upper | c |
|---:|---:|---:|
| all | 1.090856323232 | .703195627574 |
| 54 | .918574290179 | .573239302067 |
| 72 | .750366232160 | .552155548957 |
| 81 | .594003779873 | .455892834396 |

These bound actual propagated pairing by ||Q_T||₂ sqrt(Var f_other) using true stationary L² contraction. They do not certify signed cancellation across shells. Compare much smaller prior H-gradient costs only for coexact form, which are not bounds on these combined source terms.

## 3. Remaining T velocity paid for this specific propagated direction, without weighted T²

For fixed normalized power and u=P_t f_j, stationary L⁴ contraction and Hölder yield exact
    |Eρ u T·∇f_i| ≤ (2/P_i) ||T_i||₂ ||X_i||₄ ||f_j||₄.
Old T_i is complex row norm, old trace and transfer certificates already give it (no new weighted moment). Actual X4 upper uses recovered orbit shell radius formula (2+sigma sqrt(40/n))^(1/4)/sqrt(q_i). For f_j4, parameter 1/P_j lies in independent exact interval; Eρ(S/P−1)^4 convex in 1/P, so price either endpoint via exact exponential Gaussian reference moments Eγ[S^n]=n!q^-n, bound mean_γ + sigma sqrt(var_γ) using n≤8. This is actual moment certificate, not real Gaussian fit. Both signed T pairing bounds per time b→c .344856490223, c→b .299712448473; over h=.004 fees .001379425961/.001198849794. These absolute bounds alone are already larger than known normalized resonance lower and roughly comparable to or larger than more efficient previous signed ODE full skew price. Therefore this approach doesn't improve actual finite-gap bound; retain as negative. It does not control a general H^-1 dual T direction (test L⁴ norm not controlled by generic Dirichlet norm here).

## 4. Specific physical required improvement

Equation (1) removes the entire true high score from this pairing, not merely small relative score hypothesis, but loses high-frequency derivative suppression. To obtain pJ scaling, need signed transfer of the explicit kinetic cubic with propagated opposite power (or actual conditional response of it plus true high-semigroup boundary), and signed cross covariance of T with the same two powers. A generic coexact norm or low-score Fisher bound is insufficient. Even if conditional high active score perturbation itself small, the kinetic source Q_T is not an equal-amplitude error; reference drift mismatch must be transported and cancelled. No critical family lower/upper or change to Gate D.

`joint_price.py` reuses only exact arithmetic prefix from previous source, tests exact full velocity equality, no physical steps. `JOINT_PRICE.json` records exact fractions and directed outputs. Existing source lineage as in `fn_field_active_bc_calibration_price/ACTIVE_BC_SCORE_PRICE.json`.
