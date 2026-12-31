# R141 / G — 真实耗散的双侧广延性及观测信息保留率上界

原 M1 的 R122/R132 给真实固定物理驱动全态 EPR 率下界，R138 给真实小负质量窗 long-wave movie KL 的正幂上界。这里补齐真实耗散的同阶**上界**，并直接得到观测保留比例；这样不将“至少广延”错误写成 Θ(V)。无任何额外物理积分/确认集、真实 primary model 不变。

令真实有限盒 μ 密度为 ρ，速度 j=b−D∂logρ，原
    b=−∂H + a A, A=P|∇X|², a=.18√3, D=1/V.
由 stationary continuity，j 同任意平方可积的 field-coordinate gradient 在 L²(μ) 正交；因此 j 是 aA 在完整 solenoidal 子空间上的正交分量，精确
    E||j||² = a E j·A ≤ a sqrt(E||j||² E||A||²),
故 E||j||²≤a² E||A||²。任意原保留场物理 band limit |k|≤1，逐坐标 Bernstein inequality ∥∂_i X∥_{L⁴(dy)}≤∥X∥_{L⁴(dy)}（在长度2πR环面最大坐标频率≤1）；P 仅用 L² 合同，不假设尖球 L⁴ multiplier bounded。逐点 Cauchy，
    E||A||² ≤ E∫|∇X|⁴ dy
              ≤3 Σ_i E∫|∂_i X|⁴dy
              ≤9 E∫ X⁴dy <9·149.
最后一式为原 R122 径向稳态矩界，对 0≤β≤.234 所有充分大 R 确切成立。加 R132 lower，
    **2.4×10⁻⁹ < E||j||² < .0972·9·149 = 130.3452**.
所以完整原真实路径每单位物理时间的 time-reversal KL rate
    dot S_R = D^−1 E||j||² = V E||j||² = Θ(V)
在整个质量窗的统一上下界成立。这是真物理 all-even fixed-drive 连续模型，不混用 MH、一般离散扫描或另定义热。

在协作最新 f913483... / R140 的真正非临界子窗 β≤.001、R≥10⁶，R138 已证明固定数目真实线性 long-wave noisy observed rows、允许其 Fourier union m=o(V)，物理时钟匹配的固定有限帧 I_C≤K(m/V)^η，η>0。取固定非退化物理窗口时长 T_w=Θ(1)，full-path KL 正好 dot S_R T_w，因此 retained fraction
    I_C / KL(full forward || full reverse) ≤ K' V^−1 (m/V)^η.
特别固定原三个复模式 m=6 时，保留比例至多 O(V^(−1−η))。同一真实 physical clock、同一实际 noise calibration，非临界，完整 entropy production 广延边界和 finite movie irreversibility 不可见同时成立。此处没有将比率的 upper 改写成相同阶等式；η 为存在的保证衰减指数、未给 actual asymptotic exponent 或匹配 lower。该结果不涉及原未证的 thermodynamic singular EPR 或 ξ critical class。

这一步使备选稿主张可以完全在原实际 M1 的非临界区域表述：没有额外幕后马达、没有独立重启假冒连续路径、没有 Gaussian 代替真实 quartic dynamics，并具有真正同一物理模型 total vs observed 的定量保留成本。