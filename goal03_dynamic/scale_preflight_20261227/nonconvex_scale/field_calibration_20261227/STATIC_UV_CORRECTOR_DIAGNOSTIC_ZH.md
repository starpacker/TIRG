# 原获准无序静态全场的实际 UV corrector 预算诊断
同一 R3–5 两根 coarse/fine 旧静态记录，全部 SHA256 逐一核对；未读电影、未恢复时间顺序、未采新数据。本轮用精确 Fourier quadratic h=A_G^-1β 在真实静态点计算 instantaneous bracket 和实际全漂移 residual。检查直接 pair β 与实际 FFT β 一致（误差<1e−10）。

| R | 4 个模、两根、两时步的 bracket / Gaussian 期望范围 | 实际总 drift-defect 的 instantaneous L² 平方范围 |
|---|---|---|
|3|.986409–.998932|9.0791e−6–4.6458e−4|
|4|.997182–1.009091|6.8395e−5–1.03195e−3|
|5|1.000554–1.002317|2.99159e−4–2.43939e−3|

实际有限步 nominal bracket 与数学参考十分接近（最差约1.36%），但 total residual 随 R 增长，其中保守势漂移差比活动自作用更大。**不证明真实总体、相对时间归一化、bracket concentration 或动态 H^-1 值**，瞬时 residual 不可代替传播价。与 Gaussian UV 理论合并，下一步优先改用真正相互作用的 Poisson corrector 或有号 conditional high-mode inverse；不能删去 `∇h·δb`。无新 physical calls、无确认访问。
