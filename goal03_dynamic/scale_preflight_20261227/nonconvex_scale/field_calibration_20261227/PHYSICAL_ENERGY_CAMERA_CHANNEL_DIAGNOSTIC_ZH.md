# 从全场静态 p proxy 到相机兼容的物理混合通道
## 1. Gaussian 原 A 最强静态 closure：四个真实 χ triads
将已独立核验的 18 个有号 Wick contractions 按实际 stationary χ 的 neutral triple 分组。四组均为 planar，具有恰好两个 A 可见 Fourier legs；符号以 exact rational m>0 多项式系数逐组核验，不做数值筛选：
| χ triple | K2 contribution at R5 |
|---|---:|
| (-1,-1,0),(0,1,0),(1,0,0) | +1.311896581e−6 |
| (-2,-2,0),(1,0,0),(1,2,0) | +2.704179715e−7 |
| (-1,-1,0),(0,-1,0),(1,2,0) | −1.700030584e−7 |
| (-1,-1,0),(-1,-1,0),(2,2,0) | −3.232242328e−8 |
sum=+1.379989070e−6，exact 恢复旧闭式。三个 Gaussian physical centered-energy overlaps 本身的非零不能代替这些明确有号通道；即使每个 χ triad 的静态物理 skew 严格正，混合系数中仍有正负抵消。核心是哪个 stationary energy-like operator 投影进入具有真正 camera-compatible external momenta 的 J transfer。实际 interacting 传播可引入 hidden channels，不从这四个静态 Gaussian triads 宣称完整五帧或实际主导性。

另一个协作 exact counterexample 要求认真保留：χ=Re(X_(1,0,0) X_(0,0,2) X_(-1,0,-2)) 有两个 nonplanar hidden legs，physical centered-energy overlap>0；在同 camera geometry、同 true Gaussian J 控制中，完整 A mixed Jp score 按 Wick 条件投影严格为0。因此全场 p proxy 非零**不充分**，需要相机兼容的 actual response matrix 与剩余投影的统一控制。这是数学 counterexample，不是原物理真 g 的负判决。

## 2. 已授权真实旧无序静态的 physical energy diagnostics
全三 shell cubic orbit，核验全部六旧 raw SHA256，未读取时序、未采样或打开确认。对物理中心化 energy E=½[(φ−mean φ0)²]，同时拆 E^⊥=½[(φ−instantaneous φ0)²]，后者严格均匀位移不变，不含 (φ0−mean)φ 部分。不是相机新读头，也不把后者当真实完整能量 scaling operator。

F=Re(X_k E_-k)。cross-root mean center c，y=X−c，Gaussian reference A_G with a=K+m。对高-only F^⊥，所有 triads 无零腿或同 monomial contraction，exact ψ_G=½Σ y_k y_p y_q/(a_k+a_p+a_q)。完整 F_c 增加 linear Wick term s_k(1/m−1/(2a_k+m))y0。对实际连续 drift b，δ=b+a y，stationarity 给 E F_c=E δ·∇ψ_G。高-only 用同一控制；hybrid complete 则只控制 F^⊥，原样保留 zero-mode covariance，最后校准 mean c 到该根估计值。实际有限步及有限 burn 可能破坏总体 equality，故不把经验 SE 当总体严格 CI。

fine level 每一根，三个 shell 的 high-only controlled p proxy 如下：
|R|root0|root1|
|---|---|---|
|3| .0112,.0108,.0084 | .0219,.0199,.0122 |
|4| .0075,.0075,.0067 | .0317,.0210,.0133 |
|5| .0362,.0267,.0150 | .0157,.0118,.0109 |
18/18 nominal 正，但 R3/root0 与 R4/root0 部分 chain SE 大于点，且 complete hybrid centered p 有三项负：R3 root0 shell18 −.0148，R4 root0 shell9 −.0297，R5 root1 shell9 −.0089。完整单次 Gaussian control 受零模平衡误差污染，不采用其很大的原始点值。保留负结果：**真实完整 p 未稳健排零，更未得到跨尺度指数；不能由高-only 18/18 nominal 确定主导性。** 两支真实 finite gap/稳态 remainder 需进一步数学证书。所有数值及 SE 在 JSON。

复算 gaussian_A_camera_channel_matching.py、static_physical_energy_matching_diagnostic.py。
