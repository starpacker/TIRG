# 同预算 Jp 机制所需 B 等时三点 p proxy：旧无序静态数据的诊断

只使用 6 套已经授权的 R3/R4/R5 static snapshots，核对原 SHA256，未恢复时间次序、未购真实轨迹、未开启确认。对实际原 B 三复观测，记录 Re E[X_-k1 X_k2 X_k3] / sqrt(∏(E|X_i|²+noise_i))。独立圆噪声对三点期望无影响。此量是条件机制假设中的待证静态 p proxy，不是已经证明 p 本征方向。

1. 原单 orientation，R5 两根 fine raw .10359/−.00571，符号不稳。
2. 全立方 24 不同 orientation 平均：实际源模型群对称下与原观测**同一总体均值**，这里只利用已有静态全场数学诊断减方差，绝非把更多相机资源加进真实观测预算。固定 OU 生成元控制 h+Lh/ω=R_h/ω，名义方差比 138–571（orbit raw）。
3. 用另一根 fine 数据仅按 variance 最小化拟合二阶控制 L R_h 并原样 held-root/coarse/fine 复算，进一步方差降低 2.14–2.70 倍。独立实际 FFT Lr fixture，归一化见 JSON。

|R|两根 fine second control p-proxy|chain jackknife nominal SE|
|--|--|--|
|3| .0004301, .0022762 | .0011555, .0008593 |
|4| −.0001419, .0024428 | .0016340, .0004762 |
|5| .0029946, .0009562 | .0007679, .0007987 |

结论：尽管改进数百倍，仍没有可靠跨尺度斜率或总体非零下界，不能用这些点直接拟合 I_A/(I_B S_B²) 的 plateau。用另外两个 independent roots 评估差异，未按结果筛选。由于为有限步长、有限 burn 的旧静态数据，不将 chain nominal SE 当严格 CI，不从有利一根选择 exponent。机制级 bounded characteristic tests 优先于堆更多 scalar quotient 样本。

复现：static_B_energy_mix_proxy.py; static_B_energy_mix_proxy_control.py; static_B_energy_mix_proxy_orbit.py; static_B_energy_mix_proxy_second.py。旧 raw 数据由原 receipts 追溯，未公开新数据。
