# 原真实 R3 的 A/B observation-removal Fisher 流：已有严格 KL 给实际有号积分差

使用原 H=0 continuous active R3, original five frames h=.004, detector noise, previously certified **conditional** true population bounds (原 density/moment/statistical premises不变)：
    IA ∈ [.00289803,45.446646] μnat,
    IB ∈ [51.464739,141.382280] μnat.

A 的 b,c pair 与 B 的 b,d pair由 cubic symmetry identical，including detector/full 5-frame movie；记 I_common。Choose same reversal-invariant Gaussian comparison for both observed movie spaces，block diagonal relative to first observed a-mode history and common pair (arbitrary positive reference). Exact covariance-split flow from full observed movie to retained common pair integrates the removed a block progressively. No physical modification of detector/movie. Earlier thermodynamic information RG identity yields

    L_A=IA−I_common=∫ Tr(Q(t)𝒢_A(t))dt,
    L_B=IB−I_common=∫ Tr(Q(t)𝒢_B(t))dt,

where 𝒢_t=2 E_actual_mixture[∇d_t ∇d_t^T/(1−d_t²)²] is actual posterior directional Fisher, not Gaussian dynamics, and Q(t) same covariance removal path on a history. Finite endpoint limits by actual KL data processing and regularized identity.

Therefore **actual signed directional Fisher loss difference** is strictly

    L_B−L_A=IB−IA ∈ [6.018093,141.37938197] μnat.

L_A≥0, ≤45.446646 μnat; L_B≥6.018093, ≤141.382280 μnat; if L_A>0 then

    L_B/L_A ≥ 1+6.018093/45.446646 >1.1324.

This is a true original finite-box information-flow comparison, not merely formal de Bruijn monotonicity. It is equivalent in strength to prior KL contrast and symmetry (not a new narrower KL bound), but now specifies exactly which observation-removal gradient flow the certified inequality concerns. It does not provide *pointwise t* sign, actual 𝒢_t sample or uniform critical scale; no claim for independent calibration branch or R4–6. It cannot by itself contradict or prove J² vs Jp, because any common pair contribution cancels in this difference.

No new physical integrations, confirmation untouched. Gate D remains NOT PASS.
