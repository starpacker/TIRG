# R3 第二种独立静态校验通过与真实静态线性响应
root797，冻结 r0=1.3109702761792865、g=H=0，24链，.004/.002, burn8/sample20，ξ/L 扩展区间 [.25910624066,.28912238065] 完整落入原门槛 [.255,.305]，独立有限步长静态等效 PASS。步长差 +2.5123e−6±2.7153e−5，保留与理想 iid root821 不同的点估计，不汇总选择。原始 NPZ SHA256 0ca7e58c812cf6ad53ad8d0be24eceab9246a43edd34bd1b18c44772fc2dc686, Library libfile_fde3_f-3784130ec2e88191ae70e6d220ce16a8_47b7e4df25f48191bc71c39899f313f8.
R4 root798 的静态 bracket 原始 NPZ SHA256 2a06108b66d713f68333de8a3b3340922b3ed4d6e553b56878aad19b6b551bc8, Library libfile_fde3_f-fd0367fa87ac8191b928abb405bed4cd_47b7e4df25f48191bc71c39899f313f8。独立理想 iid root823 规则冻结于本提交。
## R3 静态线性响应独立冻结
令 B0=-∇U，H_eff 与 g_eff 的切向源分别 e0 与 b=Π|∇φ|²。被动平衡初态从新独立 Gibbs 抽样获得（理想法则；数值接受未严格认证），固定初态不依赖 H/g，路径导数初始为零。全物理被动 r0>0，Hess U≥r0 I；对零模观测 z，真实线性响应 Dθ E z=∫_0^∞ E[src·∇P_t z]dt，梯度收缩给剩余时域尾 ≤||src||₂ exp(−r0 T)/r0。
通过 7009 个有序 Fourier 三元 Wick 配对，比较 Gaussian m2 的 E||b||² 严格有理数，μ/γ≤3，||b||₂≤232.641。T=6 时 g 尾≤.06807855，H 尾≤.000292634（精确有理数见 JSON）。静态 H susceptibility 真值 Var X0；独立 root821 仅提供该量的条件静态置信区间。H_eff'(0)=−Dg E z/Var X0，在 R3 κ=1 也是物理 H 的导数。不可用有限 g 的 H/g 或旧零场相机系数替代。
冻结新三块独立路径 roots834–836（初态独立 roots824–826），总24链，配对 .004/.002 同 Brownian，时间6–12平均，输出 g/H 两切向与 H susceptibility 检查。分析尾已定价；步长敏感性/统计 nominal 仍非严格连续误差证明。禁止读取任何时间奇统计；不改变主动 R3/R4/R5 参数或原零场 Gate D。R6 保持封存。
