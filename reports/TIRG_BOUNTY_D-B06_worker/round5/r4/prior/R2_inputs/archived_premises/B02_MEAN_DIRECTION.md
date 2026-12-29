# D-B02 · 真主动条件均值方向（P0）

**目标：** 把薄壳 centered-quadratic 的已证真实高阶中心控制推广到普通二次 observable 的均值线性部分，给原工程 gain 的 pJ subpower 价。

## 输入

- [真实 active posterior 中心矩](https://github.com/starpacker/TIRG/blob/e369f4af67f49c01e46c95154c118a22f857ada5/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_actual_filter_central_moments/REPORT_ZH.md)：安全薄壳 n_H=O(R²), Λ≥cR²，所有固定阶中心 moments O(1) engineering；不是每方向 Var≤c/R²。
- [full physical quadratic 的保守上端](https://github.com/starpacker/TIRG/blob/f1e01d6a02c230a9dd03ea6dd71d0131be963af3/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_outer_shell_full_pair_upper/REPORT_ZH.md)。
- [实际 active quartic dissipation 与 BMO](https://github.com/starpacker/TIRG/blob/f01b96ed269d5a4741fdc9b43df4115dd3da0463/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_actual_filter_retained_quartic/REPORT_ZH.md)。

## 明确瓶颈 / 目标

真实 low history 下 m=πH, ξ=H−m, Σ=π ξξ^*, G=Covπ(H,b_L)。普通 h_i=H^T M_i H 的条件中心分解：
    h_i−πh_i = 2 m^T M_i ξ + ξ^T M_i ξ−π(ξ^T M_i ξ).
中心项 physical variance 已达 R^-2+o，而普通均值线性项目前全局 m²≤πZ 得 engineering variance O(R)。主攻：
    ∫k_R E[u² m^T M_i Σ M_i m]dt ≤ p_B² R^{o(1)}
（比当前 p² R 强一幂）。同理 p/J mixed mark；这会使 full physical 条件 covariance 对实际 W 的界达到 p_B J_B/R。
第二独立输出（若有）：
    sup_τ E_τ ∫_{τ}^{0∧τ*} exp(2κt)||m^T M_i G||²dt ≤ R^{o(1)}.
则 actual same-film G_Q H¹ pairing 给工程 p_B J_B R^o。目前粗价 R^1/2。

## 路线

1. true active conditional filter covariance matrix，不能用 clamped Gibbs。保留 actual nonlinear observer correction。
2. 可利用薄壳 Jacobian contraction、retained local φ_m²ξ² 耗散、conditional Hodge/BSDE/weighted matrix energy。总 trace contraction 不等于 Loewner covariance upper，须证各向异性或直接 m-weighted signed pairing。
3. 负例挑战：只用 total trace O(1) 和 m norm √R 缺哪个物理条件？构造 exact conditional matrix/controlled dynamics 反例，指出是否需要 charge 或 source-specific averaging。

**验收**：主目标真实可复算，或明确 no-go/精确额外前提。不得以 m≈0、独立 phase、谱隙自动为输入。不能把薄外壳推广整个 broad high 或声称 between-history 已解。

