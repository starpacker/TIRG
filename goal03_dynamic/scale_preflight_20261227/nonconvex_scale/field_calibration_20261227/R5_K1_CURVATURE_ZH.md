# R5 实际被动 Gibbs 的弱时域精确曲率证书

对原冻结 B 径向–闭环配对，f=|X_i/S_i|² 与 h=Re(归一化中性三元组)，令实际 weak current A=v_1·∇，K0=〈f,Ah〉，K1=〈L0f,Ah〉+〈f,A L0h〉。注意上一轮完整静态 ledger 的 instantaneous skew 为 **2K0**。本轮 K1 为 half-skew convention，有限 lag weak skew 导数 D1(t)=2tK0+t²K1+O(t³)。

严格 curl 恒等式见 WEAK_TRIAD_SIGNED_CURVATURE_BRIDGE_ZH.md。直接构造全立方 orbit 物理 Fourier 多项式：第一项 ∇f^T curl β ∇h；第二项 2〈v_1,P_i∇h〉/S_i²。用 [P_i−λ_i/Σλ]∇h 替代 P_i∇h（真梯度项消失）；Gaussian 加权散度恒等零，有理 2-form B 完整构造并验证 δνB=W。C 主项 = curl +〈V,W〉以真高模 Gaussian solenoidal V 计算，使用同样 exact rational Wick 及有号混合 rank Poisson 残差。真正 b 的 Hodge 差以精确块正范数 upper、实际 μ 的 density p2/4/6/8 和已核验 Y norm 付清，未使用未验证的有号 cross。两种物理参数的 decimal/binary 漂移余差付清。

| B pair | K1 (half-skew) 严格总体区间 |
|---|---:|
|2| [7.11481120856,9.63245941669] |
|4| [8.46804636658,12.90538324484] |
|5| [−34.38636533606,−23.98798463806] |

绝对数值以 JSON 为准。3/3 排零，且与 K0 方向相反，表示初始时间反对称响应发生衰减，而非随帧距线性增长。原固定帧距 .004 下，curvature 不能忽略；此结果为 signed Duhamel 余项提供约束，**没有把弱 finite-lag 的 O(t³) 余项忽略或宣布 finite-lag KL 非零**。

独立 actual FFT active β 的方向导数 fixture：在确定性完整共轭态上，三个 raw polynomial 与原真实 FFT 实现分别误差 2.67e−16、1.96e−14、4.50e−15。此数值 fixture 非物理采样；adversarial 查验的符号/归一化以 exact 2-form 恒等式为核心。

复现：在先前的 R5 数学证据目录中编译 fn_field_R5_primal/hodge_product_blocks.cpp；运行 python passive_R5_K1_curvature.py 与 python passive_R5_K1_fixture.py。K1_Bi.rational 为精确系数, K1_Bi.txt 为 55 位 decimal 输入，native block 绝对质量 guard 同原 Hodge 证书。无物理数据购入、无确认开启。
