# R4 同根严格容差恢复完成；静态中心化响应诊断
原预冻结根850完整保留，root851 软件异常发生在 coarse index5387、观测窗口开始前。原根同种子重放中，在同位置发生唯一一次 fine h=.002 的原严格残差检查触发；确定性同 preimage 修复 7 步，实际残差8.5597301e−13<1e−12，不放宽容差。之后按同一冻结协议完整完成7500/7500，376 time samples，两块总16链。完成根850未重跑，原失败日志不覆盖，也不将重复根计数。恢复根全程 max root residual <1e−12，tangent residual <1e−11。

R4 r0=-.170406427386246, center c=250.7931519592101。fine D_(b−c e0)=-2.74953506±.09063486 nominal SE；D_H=.36330680±.00227938，与独立 Gibbs S0=.36229094及其条件非渐近区间一致。coarse→fine paired delta +.04925549±.01981059 与 +.000002728±.000070417；用原冻结窗24–30，更新的严格解析 horizon g-tail≤2.793e−13，expanded nominal intervals [-3.03419945,-2.46487067] 和 [.35829559,.36831800]。有限步长误差及统计覆盖没有严格定界，所以这些不是连续符号证书。
H′eff(0)=−243.22507（tangent susceptibility）或 −243.20385（独立 Gibbs 方差）；物理 H′≈−102.60162。与早先单块/静态Poisson开发诊断一致，但不把它们合并以获得 CI。R3 H′eff ≈−112.9 at κ=1；不同尺度 c 不能直接搬用。R6 active static held-out remains separate; no camera arrow measurement.

Raw recovered root851 SHA256 3fe73456eb0b8e5fa27fe5f163f744b80f517ebd1cbf2a1feabee1d6e3bff985, Library libfile_fde3_f-0095170ad0bc819184d8944e20f703b6_47b7e4df25f48191bc71c39899f313f8.
Aggregate raw SHA256 ba03dd5bd98e93b0bf9999e864bf806a9f41ddd0ffb1ca2f1c34f52e75859f55, Library libfile_fde3_f-45d7d8b0de6c8191b334dfdfd09c26af_47b7e4df25f48191bc71c39899f313f8.
Replay log SHA256 464295825e7e332f89d6985758f987360079b4c6723f5a48e5ad58443aa8d38e, Library libfile_fde3_f-62789c77b374819180fefdb3390009b8_47b7e4df25f48191bc71c39899f313f8.
