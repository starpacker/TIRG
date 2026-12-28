# R3 固定 h=.004 典型场 A：授权512数值电影 pilot 终报

**完成全部512/512实际数值积分；预注册工程方差门名义通过，真实总体/符号/完整五帧 KL、Jp、Gate D 均未通过。** 不修改原零场模型、确认、不新增 R4–6、不扩增预算。该独立共轭场校准 R3 分支使用固定旧64 anchors、128独立 normal groups、每组两个正负 antithetic signs、两个δ；两对原电影帧 (0,1)+(3,4)，总长 .016。仅在已获明确授权后执行一次，0 重跑、0 失败、0额外积分。后处理冻结源码独立执行一次。

## 预注册方差门（主指标，按每 anchor 两个独立 antithetic group means）

| 旧 root / δ | direct 条件方差 | partial=A+B 条件方差 | full=C+B 条件方差 | direct/partial | direct/full |
|---|---:|---:|---:|---:|---:|
|1131/.001|8.044206e−4|5.860122e−5|2.808578e−7|13.727|2864.156|
|1131/.0005|8.046399e−4|5.868167e−5|1.361191e−7|13.712|5911.291|
|1132/.001|9.513731e−4|5.331704e−5|2.468098e−7|17.844|3854.681|
|1132/.0005|9.506041e−4|5.344221e−5|1.056906e−7|17.788|8994.218|

Both fine full ratios ≥10，远超工程要求。Raw-four secondary fine full ratios 9796.25/9975.78，partial 22.75/27.08，不作为主指标。Partial estimator A+B 对固定 anchor 的数值核期望无偏；full 只在数值恒稳 πδ 下保持期望，不能从旧 anchors 验证真正恒稳；数学积分近似误差另付。两对 frames 来自同一个电影，不独立；四链内 anchors 也不是真独立恒稳样本。

## 真实数值测试的均值、链间 SE，T-scale（×10⁶）

|root/δ|direct|partial|full|C−A|
|---|---:|---:|---:|---:|
|1131/.001|−2212.79 (2983.23)|939.62 (1633.57)|41.659 (90.441)|−897.96 (1549.26)|
|1131/.0005|−2208.35 (2981.69)|950.18 (1632.95)|20.472 (44.872)|−929.71 (1593.46)|
|1132/.001|395.63 (3025.98)|−533.22 (623.28)|−39.368 (32.515)|493.85 (633.71)|
|1132/.0005|391.38 (3023.98)|−513.43 (627.57)|−13.418 (46.960)|500.01 (655.51)|

Full fine 两个 root 名义异号、各自误差包零；真实 Δ=2 E T，不可将 T 点估计误当正总体结果。Stationarity correction C−A 本身名义幅度在约0.5–0.93×10⁻³，且不分辨、远大于 full 名义均值，因此 full 工程降方差虽优异但旧 anchor 真实恒稳偏差尚不付；没有自动扩增或通过科学门的依据。Partial 与 direct 的巨大原启动态 variance 正是降方差设计的原因，而非矛盾总体证明。Fine−coarse paired mean T-scale full root1131 −2.119e−5±4.797e−5、1132 +2.595e−5±2.525e−5；partial +1.056e−5±4.921e−6、+1.979e−5±1.311e−5；direct +4.448e−6±5.594e−6、−4.250e−6±3.488e−6。数值连续极限偏差尚未严格界定；不选择“更好”根或δ。全部7列、四链均值、组内/组间方差、所有细粗 paired 统计保存在 SCORE_SUMMARY.json；SCORES.npz 形状128×2×2×7，全部finite。

## 证据与备份

128 starts /128 completes，ledger 256 rows，实际512 integrations，所有128 raw SHA 与原账目重读一致。两个旧原始 SHA 及固定 SeedSequence 在 PLAN.json。独立 readback 核验：128组 anchor exact、antithetic normals exact、coarse/fine coupled noise exact、predeclared J indices 128/128、Fourier conjugation max 2.22e−16。最大 solver residual coarse 9.9741e−13/fine 9.9921e−13，solver iterations 6/5；没有非有限路径。

- 冻结 protocol SHA `31afcaaf135927a39aee229e0c17dd14f55aec5f03cee017df16e80215f0c004`。
- 执行与 score 原源码 SHA `9b6f93d65d4ecb134c0db3df5870e3f1c5cf3ab21236f20bffaa4ce4fbe05acb`；冻结 seed manifest SHA `3c174a011513b0dbcaa5b8ab9defe44ebb4798c6e0b7e752aa9deaa48a62098a`。
- Raw archive `R3_CV_PILOT_20261228_RAW.tar.xz`, 23,294,376 bytes, SHA `f8e71034590f0da6a2d7aeabdb4ee6cc7319df60de0019cb27cb29b542c31197`；raw manifest SHA `59c5095e609543b31cc70b9793e960897f65a32ba12b435afa5d675500f87501`。
- Library backup saved and independent fresh download byte-for-byte identical; file ID `file_00000000252491fd960f7b072898496b`, Library ID `libfile_fde3_f-7baf51475a688191bcb2a8d7eb2f7c1f_47b7e4df25f48191bc71c39899f313f8`, v0. No external recipient.

**结束条件：** 工程主方差指标名义 PASS；旧 anchor stationarity concern、符号不统一，不自动批准更多物理。若将来独立批准，需预注册真正 stationary starts、独立概率/离散误差/矩控制。即便有严格单 test 非零，也不是 full-movie KL 上界或固定物理驱动 Jp 主导性。
