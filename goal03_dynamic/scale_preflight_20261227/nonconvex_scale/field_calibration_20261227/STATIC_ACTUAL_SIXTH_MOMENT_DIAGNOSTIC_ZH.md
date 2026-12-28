# 实际局域六阶矩与 projected cubic 的无序旧根诊断
使用全部原获准 R3–5 两根 coarse/fine 静态 snapshots（逐一 SHA256 校验，不读取时序、不购买新实验）。对 degree6 polynomial 采用 grid>6R 的 Fourier exact quadrature（不是可能 alias 的 native 4R+1 网格）；独立计算 retained cubic 与实际 native FFT 比对误差<1e−9，逐记录 full sixth≥projected cubic norm²。实际局域 moments 仍为 finite-step/burn nominal，不能作为全尺度总体上界。

| R | Eφ⁶/R³ nominal range | E||Pφ³||²/R³ nominal range | 逐记录 full/projected squared ratio 的平均范围 | 所有观测记录 ratio max |
|---|---|---|---|---|
|3|18.03–18.46|14.47–14.88|1.25830–1.25860|1.41671|
|4|18.87–21.29|15.27–17.36|1.23517–1.24529|1.39802|
|5|22.99–23.48|18.82–19.21|1.22947–1.23013|1.31864|

实际有限尺度局域六阶矩与 projected cubic 同量级，相对投影损失未见增长；但 normalized sixth 本身还在上升，不能凭三个 R 和少量样本宣称 uniform local sixth 或确定 critical limit。上轮现在有真正的 signed L4/3 quartic row bound 和附加 D^-3/8 weighted norm，无需先假设 full sixth。尚需真实 Q2 inverse/dual smoothing，或另证 local sixth；保留旧 static data scope。Gate D NOT PASS。

复算 static_actual_sixth_moment_diagnostic.py（仅原 receipt 文件与无序 NPZ），完整范围/chain nominal SE 在 JSON。
