# R3 典型 A 离散 control-variate pilot 软件预备

**未获批准，0实际轨迹；严禁将数学 fixture 当成物理。** 仅实现已冻结 `../../PREREG_R3_TYPICAL_CV_DEVELOPMENT_20261228_ZH.md`（SHA31afcaaf...）的有限 pilot。512 是数值 full-five-frame movie integration ceiling：128 个固定 anchor/group，2 antithetic signs×2 δ。旧 roots SHA 已在程序固定，所有64 anchors 和128种 SeedSequence entropy、两个独立子流、每 pair 对应 coarse/fine J 在 `SEED_MANIFEST.json`。源未作任何模型/相机修改。

数学 reference Qδ 采用固定 Gaussian mass/rates 与冻结相机标度。原实际 FieldStrang 只在获得明确授权后 `--execute-approved` 中 import/调用；需要独立 OWNER_APPROVAL.json 写入实际 owner approval、protocol/source SHA，默认不存在，还必须 CLI 提供 exact protocol SHA；输出目录必须新建（防止未知重跑）。每组实际开始前 durable COST.jsonl fsync，失败写 partial raw+error 后停止，不重购。存 full physical substeps 和对应 noise 仅作数值数学控制，原 observer stats 仍从五个指定帧。后处理 `--score-existing` 与物理权限分离，不启动新物理。原四链起点仍非独立真稳态。

参考 conditional `H(x,z,remaining)` = 已冻结 detector pair factorization；`A=start_value(x,0)`；`ψhatδ` 是固定八区间 GL4 积分/δ，`Qδψhatδ` 直接同节点 t+δ，故 mathematical residual A−ψhatδ+Qδψhatδ 显式保留，数值 Gaussian 因子积分仍有误差，不能宣称严格机器精确。C+B stationary-only；A+B anchor-conditional；两 pair 平均，无额外 frame。真实 δ=.001/.0005 耦合 coarse noise=(a_f c_f z1+c_f z2)/c_c；每δ下 Q step 复用该 δ marginal 标准正态，reference 不计物理采样。两个 pair 共享同一 movie，fine/coarse/anti/group 不伪装独立 anchors。

数学 tests：`--math-selftest` 固定任意 Gaussian coords 上 T反对称误差0，A vs conditional factor 6.94e−18，纯参考 OU coarse/fine common-normal identity 2.22e−16，128不同entropy=512路径上限。另 `MATH_Q_ONLY_SCORE_FIXTURE.json` 用 **数学 P=Q only** arbitrary Gaussian states 推进 Q（无 actual field、无真实数据），coarse/fine B=0 且 partial=A 精确逐值，全部 score finite。软件 fixture 不验证真实分裂核数值误差或实际 covariance。实际执行前 root 必须审查 source lock、approval，以及明确不通过 gate 的边界。

结果输出：每root/δ direct,partial,full,A,B,C,C−A；4 chain SE、within-anchor path variance、anchor mean variance、antithetic pair group variance、实际同normal fine−coarse difference及 chain SE。预注册工程门两root fine full conditional variance ratio≥10，主比率为每 anchor 两个独立 antithetic group means 的 pooled conditional variance（raw-four 相关路径方差仅次要报告），partial 同样报告两个比率；这不是科学验收。原值、负例及失败均保存。
