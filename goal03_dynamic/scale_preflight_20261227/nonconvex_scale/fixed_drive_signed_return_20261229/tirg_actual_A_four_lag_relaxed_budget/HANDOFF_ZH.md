# 复算与试探文件
新预算引用同一批原 R3 物理模型和冻结 .004。大型中性 Wick 系数以确定性 gzip 保存，解压后可直接使用：
- fn_tail_actual_second_density_hodge/ETA_C.json.gz → ETA_C.json。推荐实际 ν_trial 为 centered_μ(s_T²/2+η_C)，其中 s_T 在 tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json。全实际 ν 误差<668.822（组合两位 agent 独立改进）。
- tirg_actual_second_density_gaussian_trial/LEDGER.json.gz → LEDGER.json。另一个独立直接 Gaussian η 试探，真实误差<738.529；不要混用两种 η 的系数与误差界。
- fn_history_R3_A_r0_peano/FIRST_ROWS.json.gz → FIRST_ROWS.json，先解压，按本目录报告顺序复算。该 tensor 一阶修正只支付 Dv_c，真实高阶传播余项未付。
- 先运行 tirg_actual_score_weighted_residual/check.py > LEDGER_SHIFT.json，score_trial.py 可重建 s_T；再运行 tirg_actual_score_weighted_second_density/check.py、fn_field_score_weighted_density_audit/check.py、fn_tail_actual_second_density_hodge/project.py/check.py 与本目录 check.py。
- 原始 .004 四帧距非零的严格预算，需要真正代入 corrected J_c=r2+B u−s_T M+ν_hat N 的高斯中心/方差以及实际 r_i 的试探误差，预算 PASS 不是实际响应 PASS。无新增数据。
