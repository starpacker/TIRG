# Actual R3 symmetric finite-gap arm: corrected score error separated from explicit physical trial

Original actual R3 passive r=u=1, physical Vsum=V_J+Vλ, q=2b, F=X_aX_c,G=X_b², h=.004. Uses new direct primitive R=δμM−δγM (tirg_actual_score_weighted_residual), not the older large global score norm. No new physical sampling or altered detector. This only concerns symmetric low-channel arm, not full finite-gap second-order A arrow.

## 1. Exact elimination of unknown scalar score error from bilinear form

Set s_trial=sγ,J+sλ and e=sμ,J−sγ,J. Actual ∇e=−Π_grad R. For every sufficiently smooth actual product f, direct weak form
    〈∇e,∇f〉=−〈R,∇f〉
by actual μ-orthogonal gradient projection. In particular for f=bar q (P_t−e^(−λt))E, where q denotes the complex probe X_q and λ its even endpoint trial rate, no scalar score estimate needed:
    B_{D_e}(q,δ_E(t))=−(1/2) Eμ[R·∇(bar X_q δ_E(t))].
Thus total source uses Vtrial=Vsum−δγM explicit quadratic+constant and −R explicit rank≤4 residual, because δμM exactly true solenoidal. For shifted trial α X0 replace trial force by Vtrial+αe0 and R by R+αe0, signs as above. Unshifted formula used in quantitative bounds below; no physical parameter shift.

## 2. Direct charge-specific corrected score error bound

The new exact Gaussian full vector chaos energies for R in ranks 0,2,4 have directed upper .249,2.873,2.477. Under γ, multiplication by X_q maps homogeneous chaos n by creation/annihilation operators of norms ≤√s_q √(n+1), √s_q √n respectively (unitary complex coordinates; real and imaginary components combined by complex isometry). The same bounds for vector-valued chaos by summing squared component norms. Triangle across chaos and true μ/γ≤9.665 give
    ||X_q R||_{2,μ} ≤ √(9.665 s_q) Σ_{n=0,2,4}(√(n+1)+√n) ||R_n||_{2,γ} <4.503,
with s_q=1/74.5. Exact q output orbit residual upper ||R_q||_{2,μ}<.483.
For actual P_t, true convex gradient contraction and residual R_E=(A−λ)E give
    ||δ_E(t)||₂≤t||R_E||₂, ||∇δ_E(t)||₂≤t||∇R_E||₂.
Hence normalized integrated unknown-score correction
    (1/h)∫₀ʰ |B_{D_e}(q,δ_E(t))|dt ≤ (h/4)[4.503||∇R_E||₂+.483||R_E||₂].
Using earlier exact residual norms (fn_tail_actual_A_symmetric_bridge) rounded outward: F .219640 and 2.193063, G .320666 and 3.065384 (L² and gradient), error upper **.009982 F, .013959 G**. This is an actual score error contribution to dynamic defect only, not error of entire symmetric source. It is much smaller than direct physical Vsum norm approach but G fee still larger than static G sign margin. These directed arithmetic bounds only use coarse upward decimals of prior exact ledgers.

For correlated difference δ_G−r δ_F at r=.655, exact residual combination at inner time u is R_G−r exp(−18u)R_F. Root's independently audited charge-joint gradient cap 3.216661 applies uniformly. Residual L² ≤.320666+.655*.219640<.464531 by triangle. Same source-error estimate gives normalized joint fee <.01471 (round upward .01472), preserving correlation rather than summing two independent fees.

## 3. Explicit trial dynamic remainder still dominant; exact targeted row

For Vtrial=Vsum−δγM compute exact Gaussian Wick norms of Vtrial X_q and Vtrial·∇X_q, transfer by true density comparator: ∥Vtrial X_q∥₂≤44.032001, ∥Vtrial·∇X_q∥₂≤12.301171 (source expression same Gaussian-current rank2 ledger and prior exact gradient-row script, not empirical). With same full absolute estimate, trial-only normalized one-arm upper ≈.0993 F and .139 G: larger than corrected-score bound and static negative Dsum margins (.01673969 F,.000640942 G). Hence improved scalar score alone cannot close dynamic D sign by absolute estimates.

Target the explicit known trial polynomial A s_trial, even charge q row:
    d_trial,E(t)=e^(−λt)d_trial,E(0)−∫₀ᵗe^(−λu)〈P_{t−u}(Dtrial X_q),R_E〉du.
The first correction at v=0 obeys the exact Gibbs integration identity
    〈Dtrial X_q,R_E〉 = 〈∇(Dtrial X_q),∇E〉−λ〈Dtrial X_q,E〉,
    Dtrial=A s_trial/2.
This reduces source correction to true degree≤6 moments after derivatives of explicit cubic trial and quartic U, plus explicit λ multiple. A combined coefficient ledger (F/G and physical J+λ combined before taking norms) can use true Gibbs degree-six Ward controls; existing actual quartic intervals alone do not determine this moment. Alternatively project Dtrial X_q onto the true 23-dimensional quadratic charge-q block, pay known actual propagator two-sided residual and only remaining off-block symmetric-source row. Do not multiply separately signed full-h D and T integrals to infer a simplex determinant.

The new score norm <2.256 may also be used directly in a time-integrated exact e remainder: let δ=(P_t−e^(−λt))E, so ∂_tδ=−Aδ−e^(−λt)R_E. Then
    ∫₀ʰ B_{D_e}(q,δ(t))dt = 1/2〈e, −bar X_q [δ(h)+∫₀ʰe^(−λt)R_E dt] +∫₀ʰ[(A bar X_q)δ−2∇bar X_q·∇δ]dt〉.
The first bracket is ∫₀ʰ e^(−λu)(I−P_{h−u})R_E du, cancelling its whole first order. This formula keeps score error small without differentiating an unknown score; sharper signed second-order residual bounds or true charge spectral prices can exploit it. Only the absolute bound in §2 is certified here; no claim that the bracket is already small enough.

No Gate D pass. No physical integration, detector changes, confirmation, or git writes.
