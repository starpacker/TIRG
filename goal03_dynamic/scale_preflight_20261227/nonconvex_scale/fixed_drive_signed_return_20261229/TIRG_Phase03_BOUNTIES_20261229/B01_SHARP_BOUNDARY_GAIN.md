# D-B01 · 真实 sharp-UV 投影余项（P0）

**目标：** 完成实际 thin-shell anisotropic quadratic gain 的 subpower BMO 证书，避免粗 physical 上界乘回 R 的 engineering 幂损失。

## 最新输入

- [真实 retained quartic 与 anisotropic optimizer](https://github.com/starpacker/TIRG/blob/f01b96ed269d5a4741fdc9b43df4115dd3da0463/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_actual_filter_retained_quartic/REPORT_ZH.md) §5–6。
- 同一 commit [coarse actual gain BMO](https://github.com/starpacker/TIRG/blob/f01b96ed269d5a4741fdc9b43df4115dd3da0463/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_thin_anisotropic_gain_bmo/REPORT_ZH.md)；physical normalized centered gain R^-3/4 pJ，full mean gain R^-1/2 pJ；工程仍未 subpower。
- [Agent3 dressed sharp-boundary counterexample](https://github.com/starpacker/TIRG/blob/6306f2edaeede4d6fa217232fdee5057945942ab/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3_Propagation/dual/feedback.md)。一般逐场 L²/安全谱隙不能证明全高回返消失。
- 真安全薄 outer shell contraction 原 collaborator shell/theorem.md；前提 r_R/R²≥−1 或足够 margin，δ0 充分小。不能泛化 broad box。

## 要证明的明确式

真实 low-history π，z,a 为协作者径向+方向优化器，δ=H−z，R_z=δ^T Mδ，M=P_H M_e P_H（原固定 charge e），B_def=〈(I−P_H)(eδ),b_nonlinear(Φ_z+δ)−b_nonlinear(Φ_z)〉，nonlinear field 在原投影之前；须保留越过原 physical B_R 的部分。证明在原 good-stop 下：
    sup_{低历史停止 τ} E_τ ∫_{τ}^{0∧τ_*} exp(2κt)
          |π[(R_z−a) B_def]| dt ≤ R^{o(1)}
或真正足够的有号 positive-part 版本（给出正确 drift 符号）。κ≈cR²。
已有 local bulk retained dissipation，不必重做。成立则按 Hessian penalty 得 actual centered directional gain BMO=R^o，H¹ product pairing ≤p_B J_B R^o（工程量）。

## 路线与停止条件

- 分开 internal movable interface 与固定 physical UV；内部界面有 nested averaging，但不等同固定边界。尝试固定 shift 的 true projected force signed commutator/条件迹估计；不能假设 sharp sphere L4 multiplier uniform。
- actual projected cubic rare fast energy 只可配原 Π_R 范围；outside forbidden k 的 cubic 未付。不能把全 unprojected L6 当成已证。
- 若只得 R^α, α>0 的 engineering 亏损，报告精确 α 与下一步，不宣布 passing；若反例仅是确定性预条件，明确不等于真实法反例。

**验收：** 一个真实有号/绝对 delta bound 和复算，或明确 no-go proposition。不重复 local optimizer/H¹，不跑新数据。
