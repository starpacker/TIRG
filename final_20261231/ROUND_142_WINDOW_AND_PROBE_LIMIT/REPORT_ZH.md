# R142 — 真实固定窗 1/800 的独立复算与深负质量旧方法的必要障碍

19:10 核对独立协作 branch [bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce](https://github.com/starpacker/TIRG/commit/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce)，读 [JOINT_WINDOW_ZH.md](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/JOINT_WINDOW_ZH.md)、[PROBE_LIMIT_ZH.md](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving/PROBE_LIMIT_ZH.md)。采用真实 joint dissipation + 连续降权的新改进：
    0≤β≤1/800=.00125, R≥10⁶ ⇒ C_LS<1000, V Var(X_i)<2000.
centered L² 物理弛豫率至少 1/2000。这是当下明确的保守非临界保证窗；两深固定候选分别仍是端点的125、187.2倍，**端点不是 phase boundary**。无新物理积分或确认集，不合并协作 branch。仍不改变 D 冻结 INCONCLUSIVE。

## 1. 数学结构与确定性核验

joint proof 的 E_s 把扩散与主动项的交叉保留在一个正能量预算内，不分别支付两次；连续权重 z_i=(1−A_i−B_i−ε)_+ 使原三次漂移累计损失的 Stieltjes 积分 W=2[(1−t)_+^{3/2}−z^{3/2}]/3。换元 sqrt(z) 后的上包凸性可逐端点验证，避免突发硬停止造成额外损失。对真实 tangent 的扩散/主动项用共同配方，而 thermal source 和标记路径继续在各自条件律内处理。旧 middle/future marks 身份保留，没有把标记误作独立。

在独立目录读取精确源码并执行 check_joint_window.py 与最新版 check_volume.py，结果：
- retained fraction >.7331289；
- overlap upper <.820213<.836，4095 个预算闭方格有理验证；
- C<1000，β≤1/800；
- separated-cost point test 无法覆盖两个深候选；
- 原 & delay grid 常数 R≥10⁶ 通过。
原输出和源码 hash 见 replay.txt。这是关键算术和结构核验，不替代全面证明审稿。

## 2. 更重要的新结果：不能再仅调优化核与常数

协作 PROBE_LIMIT 对最后 thermal test 继续把代价分别上界再相加的既有方法给出必要条件。允许任意有带宽的时空确定性波形 F(t)，甚至删去全部 selection、三次、比较路径误差。仍需
    |<d_i,F(h)>| > A||Fdot||_2 + B||∇F||_2 + β∫||F||dt,
其中 A²≥3β/(4.2·.7408)，B²≥(.425−o(1))d，d≥15。独立核查：在左边归一1、β固定时，时间积分与导数成本有界，因此
    ||F(h)||^(3/2)≤1.5||Fdot||_2 sqrt(∫||F||dt)
迫使 terminal 零模对点值的贡献 O(1/√N)→0。非零模加权 Cauchy，球内 N^-1Σ|k|^-1→3/2，给 Σ |k||F_k(h)|²≥2/3−o(1)。每模从零初态积分得该和≤2||Fdot||_2||∇F||_2。故成本平方至少 (4/3−o(1))AB；若有成功热噪估计，β 须满足
    β≤(3/2)²·4.2·.7408/(12·.425·d)
       <.091511 (d=15), 甚至 <.152518 (假设 d=9).
两者都严格小于 .15625 和 .234。这个必要性是**证明方法的限制**，不是实际模型无临界，也不是 β≤.091511 已证非临界。它表明当前一天的大量同一路径局部常数优化无法完全回答用户最根本的 shifted critical point 问题。若未来继续，需真实稳态对预算顶点的排除，或对噪声与漂移有号 cross-term 的共同控制，或其他物理策略，而不是再微调时间核。

## 3. 备选稿的简短独立校验

Gaussian readout 的直接 coupling bound给 R137 另一简洁严谨路线：任意 latent forward/reverse coupling U,V，在联合空间保持同一 (U,V) law，两个 conditional readout N(U,I), N(V,I) 的 KL =E||U−V||²/2，取边缘由 DPI，
    I_movie≤W₂²(μ_latent,T_*μ_latent)/2.
若 ν 是真实 reversible Gaussian fluctuation limit，则 ≤2W₂²(μ_latent,ν)。R137 真 weak convergence 与原 LS uniform (2+ε) moments 已保证 W₂→0。该短证与较强的 R138 正幂上界兼容，不将 coupling inequality 当独创或 rate 证书。

通用现象并非新发现：N 个独立三态 stationary rings 顺逆 rates p≠q 的 total EPR=N(p−q)log(p/q)，固定数时刻归一化 scalar sum 由普通 CLT 收敛 scalar stationary Gaussian（covariance even），噪声读数同上 KL→0。故真正增量是**原实际三维相互作用、真非 Gibbs、固定 drive 的显式非临界窗、数值统一 LS 与可证 positive-power noisy IR KL 同时成立**，而非首次发现 coarse graining hides dissipation。

另核实 [Dechant, Garnier-Brun, Sasa, Thermodynamic bounds on correlation times (2023)](https://arxiv.org/abs/2303.13038) 原文已通过 time-symmetric observables 推断耗散 lower bound，即使其轨迹无可见箭头。F2 的增量应限定为原 specified interacting M2 的 compatibility class 内 exact inf=sup 及可达矩阵，而非“用时间偶数据推断耗散”概念本身。

最后仍需二元物理裁决：原深固定负质量处移动临界点**尚未证明存在或彻底排除**。决定结题范围不能靠声称完成百分比。