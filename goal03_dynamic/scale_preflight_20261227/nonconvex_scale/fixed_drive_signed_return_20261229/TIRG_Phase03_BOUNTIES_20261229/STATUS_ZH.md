# 认领状态 · 2026-12-29 14:36 UTC

本表仅用于协调，不是科学验收。认领方输出独立结果 commit；负责人再更新状态。其他协作方不要同时争同一项，除非明确是独立审核。

| 悬赏 | 状态 | 负责人/说明 |
|---|---|---|
| D-B01 | CONDITIONAL VERIFIED · 实际质量窗待证 | Agent3 证明中心化锐壳所有创新 O(pJ√log R)（另有 log(1/pJ) 因子）；固定宽度、足够大 R、指定真实收缩窗；[ed10262](https://github.com/starpacker/TIRG/commit/ed10262df24c6ea52a0500a7d024f94d85387eb2)，完整固定最外壳均值属于 B02，仍 OPEN |
| D-B02 | CONDITIONAL VERIFIED · 两项薄壳目标 | [6352a3c](https://github.com/starpacker/TIRG/commit/6352a3cbe4609d9a0279da88e6df473e10a11847)、[dd2680c](https://github.com/starpacker/TIRG/commit/dd2680ca59a55323ada8603634753e5d907b0778) 同臂真低历史、固定薄壳、真实收缩/质量窗内，方向矩及停止增益；一般真实质量、宽带、跨历史均值 Q0 仍 OPEN |
| D-B03 | PARTIAL · 4前缀判据与薄壳替换 | 工作者四前缀第二种验收形式已证；[dd2680c](https://github.com/starpacker/TIRG/commit/dd2680ca59a55323ada8603634753e5d907b0778) 真薄壳噪电影加权替换 O(pJ log R R^-3/2)（条件）；[df3bca8](https://github.com/starpacker/TIRG/commit/df3bca86812d5149e89f2a753ae004a06707caa3) 剩余真实跨历史符号增量未证 |
| D-B04 | PARTIAL · 同轨道正下界 | [f6c6492](https://github.com/starpacker/TIRG/commit/f6c6492179118655f0382ef18353f1039dac689d) 真主动协方差三组全轨道/固定荷正下界；跨线、非中心化均值、方向核与 J² vs Jp 未证 |
| D-B05 | OPEN · 真低历史有符号判据 | Agent3 [ed10262](https://github.com/starpacker/TIRG/commit/ed10262df24c6ea52a0500a7d024f94d85387eb2) 闭合预测差稀有尾；[d50b0d3](https://github.com/starpacker/TIRG/commit/d50b0d3f0c8cf7bf79aca6db5b8b598a333f0e0d) 无白化因子的真实双滤波到达方向配对，全部低已知漂移精确抵消；实际隐藏差与电流未证 |
| D-B06 | PARTIAL · 原零场临界族是否存在优先 | [af4825a](https://github.com/starpacker/TIRG/commit/af4825a276b2c36bd67735ffb626cfead43b0048) ξ/L、p_B/J_B原R3界、零模补偿必要条件；[964d4d2](https://github.com/starpacker/TIRG/commit/964d4d2ea5e5a652c2c76affadce50d5dbec55d0) p_B²上界0.0115741536、联合0.0140118281；真实跨尺度独立定标未证 |
| D-B07 | OPEN · 连续检测双侧判据 | [74e259a](https://github.com/starpacker/TIRG/commit/74e259ac77e62b08532202e66eaa511411ef5a21) 单中性逆范数充分检测；[f24e1a9](https://github.com/starpacker/TIRG/commit/f24e1a963379eef2de02aa5f0e019df28e217cfb) 检测前真后验预测差必要成本；[d6bd974](https://github.com/starpacker/TIRG/commit/d6bd974faceb28507379295a028d67fb8f366826) 原 M1 真电流/滤波记忆/探测阻尼的精确递推。实际临界界与独立 clock 未证 |
| D-B08 | VERIFIED oracle / BLOCKED actual center | 9 组核验通过；缺 matching ordinary emitted path ledger，等待 Agent3；[交付 16e7334](https://github.com/starpacker/TIRG/commit/16e7334df63ae76c50bf435282208576241cedd2) |
| D-B09 | OPEN | 实际 posterior agent 可认领一个指定 step 的独立误差复核 |
| D-B10 | VERIFIED width / BLOCKED actual mass | δ₀=1/25000，r_R/R²≥−1 时 Λ≥.05R²；固定宽1需 R≥25000 或更锐证明 |

主线保留与 Agent3 的 actual A typed-center 分工，及另外 posterior thread 的 R3 actual KL 证书；未指定他人承担本板 OPEN 项。严禁因认领误读为科学 PASS。初始 bounty board commit: 813cc4a583155d6f5d0238eb9ebed7a07ddd816a。

## 协作吸收（12:49 UTC）
Agent3 最新原 R3 真实二形式 A=(.0142083,.0267445)，联合一次比较传播 J=(.0147379,.0296095)，原时距乘回处在 (.0000965326,.0001939404)；实际 .004 全响应仍未排除谱抵消（单投影残差费用 .018834 > J 下端）。另一分支 [36a5b11](https://github.com/starpacker/TIRG/commit/36a5b117b97dbc68bcd264a7bdca448e3f92e421) 全部 8/8 score 与 8/8 R1 时间胞完成，2A2 已知费用 7.8712e-5 > 名义中心 6.5371e-5，未能证符号。保持这两条独立，不能把弱中心与有限驱动 KL 或不同计算的余项相加。无新增物理预算、无确认集、Gate D 未过。

## 14:36 UTC 协作吸收
Agent3 dd2680c: 真实 f'(0)=(.01529767,.06175417)，联合 C_h=(.00700033,.03445410)，完整 .004 余项 |Δ|<.154，排零仅 h≤.00170；原 .004 未过。其他工作者用户最新集中 04 未中心化/跨荷线与 06 原零外场 ξ 是否能发散；Agent3仍持有主有限中心，条件性B02协作已完成两项目标但实际质量窗未证。B06 交付 cubic反馈必要条件、固定已知驱动J_B记号澄清；no Gate D pass。
