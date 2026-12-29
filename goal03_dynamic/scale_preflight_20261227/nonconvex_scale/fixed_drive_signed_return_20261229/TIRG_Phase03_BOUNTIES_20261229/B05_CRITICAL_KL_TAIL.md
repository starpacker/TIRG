# D-B05 · Actual fixed-drive KL 尾门（P1）

**目标：** 原 A/B 的 I_C/H_C=ξ^{o(1)}（给定 H_C 独立 finite-power 归一）。与 R3 actual posterior 绝对区间收紧不同，是跨临界族相对尾上界。

## 输入

- [Agent3 真条件路径桥](https://github.com/starpacker/TIRG/blob/6306f2edaeede4d6fa217232fdee5057945942ab/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3_Propagation/scale/bridge.md) (9),(14),(15)：已付 full two-form clip / row / radial band，剩实际 Λ_y(r) 或 V_y。
- [原轨道配准谐和闭合罚](https://github.com/starpacker/TIRG/blob/c2b355ccb9eb092ab6c79b36a1bc8a3fb2b36ef1/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_orbit_closure_harmonic/REPORT_ZH.md)。
- [original movie rare 路径 entropy](https://github.com/starpacker/TIRG/commit/11d267b0c02708de03bf3da086434c47d0f0ec64)；[实际 fast energy](https://github.com/starpacker/TIRG/commit/d91797c0d089df7061723ef81955f04b86d2ac82)；[full rare amplitude for identified pair](https://github.com/starpacker/TIRG/commit/df6e2d71e45154a7300ae1c4f64389c52baea955)；[projected cubic](https://github.com/starpacker/TIRG/commit/3c2e7680291a59e1a4f8de0eee9a18ecbaa4f10c)。
- 真实 posterior center/retained quartic: e369f4a / f01b96e。

## 二选一验收

A. 原条件桥 residual：真同 fixed drive 原相机上证明
    E_{p_C}[w_C² Λ_y(r_remaining)²] ≤ H_C ξ^{o(1)}
（若用 forward-only (15)，对应 V_y）。覆盖未裁剪物理大场和 active score correction 的 joint signed pairing，不假设未投影 cubic L6。
B. 原 orbit coupling：证明
    T_{H_C}(U_C) ≤ H_C ξ^{o(1)},
U_C 为已证等价的实际独立模相位曲率加 harmonic closure 代价最小反射。不要把逐帧绝对功率高矩当必要条件；可用 amplitude increments、角流增量、闭合轻腿；仍须处理 actual active normalization。

若仅付子项标 PARTIAL；若真实尾不满足，给 rigorous physical obstruction。只用授权归档/数学，不重新定义 KL。
