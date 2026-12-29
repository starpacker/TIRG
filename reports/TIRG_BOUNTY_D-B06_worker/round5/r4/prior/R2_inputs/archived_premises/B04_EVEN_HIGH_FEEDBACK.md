# D-B04 · 固定物理驱动临界 J² 非局域竞争项（P0）

**核心科学问题：** 原尖锐 cutoff 高 pair 同阶回返是被对称性消去、重整化到热算符响应，还是留下 even |q| 或 J² 主导？可证明控制，也可给改变故事的真实模型反证（有价值）。

## 输入

- Agent3 [整条等功率 passive 轨道正号/全非对角](https://github.com/starpacker/TIRG/blob/6306f2edaeede4d6fa217232fdee5057945942ab/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3_Propagation/dual/orbit.md) 12组合最低 margin .00155；不同轨道、条件均值/active corrections 未计。
- Agent3 [真实场平方乘子的确定性 relative mask feedback 反例](https://github.com/starpacker/TIRG/blob/6306f2edaeede4d6fa217232fdee5057945942ab/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3_Propagation/dual/feedback.md)：直接跨界为零、完整逆反馈仍正；反演偶平均不消失。
- 主线 [direct relative mask 薄壳/公共 shift](https://github.com/starpacker/TIRG/commit/337efadb1d3ce4e2d1aeb10b01dbb9922ad1febe)；[实际被动高 pair fluctuation/均值拆分](https://github.com/starpacker/TIRG/commit/6df8d9c992a2c01eaa928b65e7e1db9815efd232)；[低场响应](https://github.com/starpacker/TIRG/commit/021682a03e8901074ccf820de157bc1ad182b938)；[active clipped correction](https://github.com/starpacker/TIRG/commit/d20da71eb2687a9f4676e6d56a00d72682b92217)。  
- 同级 tirg_actual_GateD_frontier_20261229、tirg_GateD_acceptance_route_20261229_1007、tirg_actual_sharp_uv_nonlocal_surface、tirg_actual_sharp_uv_joint_masks。

## 明确输出

选一个实际候选 J²/非局域偶源，列完整物理 prefactor 与 matrix route，包含各 cutoff mask、散射 momentum、实际 low weighting、相对 Jp scale。逐项：
1. true weighted nonconstant high pair 的 conditional mean（随机 fluctuation concentration 已有）。
2. relative broad dressed inverse 回返，不得丢掉已知允许的高差频两步。
3. 原固定主动驱动 score / true conditional correction。
4. 真正 signed cancellation 或独立证明偶项次于 Jp；若证明它同阶/更慢并改变 exponent，给出可复算物理反证。

不是单个 R3 观测、也不是只证裸对角符号。只有 actual fixed-drive critical family、独立物理尺度的相对控制才 VERIFIED；若只在被动条件轨道上证新 bound，标 PARTIAL 并说清下一实际 correction。arbitrary multiplier 反例不等于真实 Gibbs/active 反例。建议从大正 margin 的真实 charge route 开始（但不换相机）。

