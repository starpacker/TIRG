# R137 — 真非临界 M1 长波白涨落下，正确物理时钟的完整 noisy 电影也渐近可逆

协作独立分支最新 [945d353d06659e12a707c7954a0a080096a177dd](https://github.com/starpacker/TIRG/commit/945d353d06659e12a707c7954a0a080096a177dd) 给出原真小负质量窗的联合红外 Gaussian white fluctuation limit（moving/FLUCTUATION_ZH.md；以 commit 的文件树为准）。这是在真实原非高斯相互作用动力学中推导的涨落极限，不是把原场改成 Gaussian 模型。本轮复核关键证明链，并独立将分布极限升级成**真正含噪完整电影正逆 KL 归零**。这条结论适用于固定物理帧距，故不同于 R132–133 工程帧距拉伸机制。无新增物理积分或确认数据；仅引用不合并协作分支。

## 1. 对协作证明核心机制的独立检查

协作 LIMIT_ZH.md 用真实同噪声度量、有限时 pointwise 矩和薄壳频谱误差 O(ε+1/R) 建立零初态的尖球局部极限；再在真正体积一致 LS 窗以 Ent(λ_t||μ)≤C V exp(−t/C) 和 T2 的场平均二次代价将 stationary 局部极限同零初态长时极限一致。这里不可交换深固定负质量未知 LS 常数的场景。

联合涨落证明中的关键扩大是多模实测试 φ_R（源支持 m_R 个格点，二范数有界）之 Hessian 四迹
    D E tr W^4 ≤ C_L m_R.
单模 R136 的 trace 微分估计中，多模逐点二矩平方积分至多 O(m_R)，通过场 Hessian Poincaré 和非线性漂移既有四迹估计即可反向 Gronwall；固定 L 内同噪声变分的 gradient L² norm 逐路径有界。原真实转移鞅的 bracket 对两个梯度的 covariance 方差，用 Poincaré 得
    Var(<u_i,u_j>) ≤ C_L D E(||W_i||_op²+||W_j||_op²)
                   ≤ C_L (m_R/V)^(1/2).
最后一步由 ||W||_op⁴≤tr W⁴ 和 Cauchy。由于真实红外带 δ_R→0 有 m_R/V=O((δ_R+1/R)³)→0，该 bracket 在固定末端时间 L 上变确定。对连续鞅，M 的有界 bracket 使 E exp(iθ M+θ²[M]/2)=1；以确定极限替代 bracket 合法，给 Gaussian 线性组合特征函数。稳态剩余早历史的 normalized L² 误差以统一 Poincaré 衰减 e^(−cL)，先 R→∞ 再 L→∞；相隔很远的有限个时刻可各自截取末端 L，不需要将总跨度限制在固定值。

协作的谱局部极限 uniqueness 以真实频率等度连续和局部协方差 Fourier 测度弱收敛确定零波数协方差。所得任意固定个实红外测试的真正中心化涨落
    √V <φ_{j,R}, X_{t_j}−EX>
联合收敛 Gaussian，协方差 Q_ij c_β(|t_i−t_j|)，Q 为测试 Gram 极限、c_β(0)>0，|c_β(t)|≤C exp(−ct)。可含随 R 增长的源模数、随 R 改变但具有收敛时差的多时刻。核心尺度与 bracket/薄壳代数经独立复核；长证明的局部极限部分以上明确作为协作定理输入，不冒充整份重证。

## 2. 独立新推论：可逆 Gaussian 长波极限足以使真实含噪 KL 消失

考虑同一 stationary 真非临界窗内原冻结三个复模式（或任意固定有限组红外实模式）及对称物理时间网格，固定通道数、原 g=0 reference noise rule。按 R135，白化 gain 的 D||a_i||² 有体积一致上界。故把全部白化 signal 写成上述归一化 √V 内积码本，每组测试范有界，球内波数→0，且对任意参数序列可取 β_R 和有限 Gram 的收敛子列。噪声 whiten 成独立标准 Gaussian。归一化中心化 signal 具有协作定理的真实联合 Gaussian 极限，协方差形为 Q_spatial c_β(|t_i−t_j|)，所以在对称网格和固定空间相机下，极限 full multi-time Gaussian law 与时间倒放完全一致。这里即使正确按实际物理时钟定帧（Δ=Θ(1)）也成立，而不需要把 Δ 随 R 拉长。

弱收敛通常不能推出 KL→0。对原真正 Gaussian measurement kernel 另加关键步骤。设 p_R(y)=E φ(y−S_R) 是真实 forward movie whitened density，q_R 是 time-reversed counterpart。真实 LS Herbst 及 R135 的固定噪声 gain 给对有限帧、有限维统一 E exp(η||S_R||²)≤M，故 R119 的 Jensen/完成平方严格包络
    |log(p_R/q_R)|≤(||y||²+M_2)/2,   M_2=sup_R E||S_R||²<∞.
对每个收敛子列，两密度在任意 compact y 上一致趋于共同正 Gaussian convolution density p_*（kernel 有界连续且等度 Lipschitz），故 compact 上 log ratio→0。尾部对所有 R 有
    ∫_{||y||>L} p_R |log(p_R/q_R)|dy
       ≤ C exp(−c L²)
由统一平方指数矩和上式包络。先 R→∞ 再 L→∞，得到真实
    I_C(R)=KL(p_R||q_R)→0.                            (A)
任意子列都可再取上述有限 Gram/β 子列，所以 (A) 沿整个固定窗序列成立。无需证明整个 latent path 的强收敛，不用把弱分类能力当 KL 上界。

因此原 M1 真非临界窗口中，**即使正确匹配实际有限物理弛豫时间，真正有限通道/有限帧红外时间箭头仍消失**。对于固定误差独立重启，N_δ≥2(1−2δ)²/I_C→∞。未证 (A) 的幂率、B/A 的比例、连续无限帧率；不可把这个非临界 limit 写成临界 θ。R132–133 给另一工程固定 h⇒物理 Δ∼R² 的更强指数上界和任意稀疏长记录下界；两者严格分开。

## 3. 真耗散与长波信息的非临界分离

R132 独立证原全态 EPR 率 >2.4×10⁻⁹ V，所有 0≤β≤.234 足够大 R，含本窗。协作红外 white fluctuation limit 与 (A) 同时成立。因此在原实际三维固定驱动的非临界窗中，无需临界慢化也能发生常规体积广延耗散与有限资源长波观测时间反演不可见性的分离。严格科学定位是**IR Gaussianization of arrow information away from criticality**，不是提出第二个有限信息临界指数。该结论是原 M1 的实际非平凡结果，可作为最终论文价值保全的候选命题；尚须独立全面查新和验证，不能保证发表。

深固定负质量的移动临界点仍未决。协作对整个质量窗只证明零初态固定物理时段的 Gaussian 涨落极限；这种启动过程本身可能非平稳、不可用于上述 stationary 反序 KL 消失。Gate D 仍未通过。