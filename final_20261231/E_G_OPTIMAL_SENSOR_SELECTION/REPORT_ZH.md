# E/G 增强 — 等资源传感器如何最优选取：真相互作用 M2 的广义特征值准则

本项在原 O(2) 真 interacting M2 的有限格点建立**可执行的测量选择规则**，不改变原 physical drive 或 Hamiltonian。formal Phase04 仍受 D 前提阻断；这里独立延伸 E 的 Fisher selection rule，回答为什么同样通道数、同样信噪比可能产生不同时间方向检测能力。

## 1. 原 Gibbs 相互作用的静态标定

对内部两分量 φ1,φ2，令 S=Cov_μ(φ1)=Cov_μ(φ2)≻0，Cov(φ1,φ2)=0（反射），K=J⊗B，B=Bᵀ。真实 Gibbs 不依赖 g，故原 passive calibration 与 active S 在这个 M2 确切相同；不需要估计真正 NESS 的未知协方差。

给 two-channel observer 同一预先设的 amplitude SNR ρ>0。不论选空间测试 u,v 为何，各自按 σ_u=√(uᵀSu)/ρ，σ_v=√(vᵀSv)/ρ 加 independent Gaussian noise。空间资源固定为两个归一线性读出、时间网格完全相同；这是对 sensor direction 的分析，不改变原已有实际数据。白化后的读数方向 a=ρu/√(uᵀSu)、b=ρv/√(vᵀSv)，allowed observer 读 a·φ1 和 b·φ2（每帧单位 Gaussian 噪声）。令
    q(u,v)=uᵀBv / √[(uᵀSu)(vᵀSv)],
    Ω_C = C K Cᵀ = ρ² q(u,v) J.
真实 zero-window averaged noise 的 readout covariance 为 (ρ²+1/n)I₂，不论 u,v 或非 Gaussian higher moments。E_PREP_M2_CAMERA_FISHER 的精确 (短窗) 系数
    L(u,v)=lim_{h↓0} I_C(h)/h²
          = 2s_t g²T_b² ρ⁴ q(u,v)² tr(F_C),
    s_t=Σ_l(t_l−mean t_l)².
其真实 Fisher 由 Gaussian-convolved static law 给出，不是取 Gaussian latent 值。由于 F_C≽(ρ²+1/n)^−1 I₂，F_C≼n I₂，
    (4s_t g²T_b²ρ⁴)/(ρ²+1/n) · q²
        ≤ L(u,v) ≤ 4n s_t g²T_b²ρ⁴ · q².           (1)

## 2. 通过广义特征值给保证有效率的相机设计

令 M=S^−1/2 B S^−1/2 实对称，u~ =S^1/2 u/√(uᵀSu) 等为单位方向，q=u~ᵀ M v~。故 max_{u,v}|q|=||M||op。取 M 最大绝对本征值的本征方向 e，实际空间测试 w=S^−1/2e；两分量都读这个 w。它使 (1) 的严格 guaranteed lower bound 最大；若 L_opt 是任意同样资源 two-channel camera 的最大真实 short-window coefficient，则
    L(w,w)/L_opt ≥ 1/(1+nρ²).                        (2)
这并不声称有限 ρ 非 Gaussian Fisher 与方向无关，就算实际最优方向不同，最大广义耦合的 design 有明确相对 performance guarantee。特征值几何完全由已知 B 与可一次测得的**时间偶静态** S 决定。高噪声/弱读出極限 ρ↓0 时，(1) 的上下常数比→1，故该 design 确实 asymptotically optimal，并且
    ρ^−4 L_opt → 4n s_t g² T_b² ||S^−1/2 B S^−1/2||op².
这里是先 h↓0 再 ρ↓0 的迭代极限，不要求二者同时一致，也不改变原冻结 ρ=.1 inverse noise 校准参数。对原噪声为参考 std 的 .1 倍即 ρ=10 时 (2) 较弱，不能谎称接近真实最优；它仍是严格最大保证下界选择。

对于任意 chosen u,v，保持全部 noise、gain、两通道/空间 footprint 不变，只将第二读数由 φ2 切换成 φ1，得到 reflection-invariant forbidden 相机。它所有历史完全零 KL，allowed 若 q≠0 则严格 h² coefficient 阳性。因真实 S 内部对称，两个测量的每通道 SNR 完全相同，差异是所观测空间是否具有有效反对称配对，不是更多样本或更多传感器。

## 3. 一个严格限定的精确最优设计子类

若观测对象的 true Gibbs law 在全部参与坐标上 radial（例如 interacting H=h(||Φ||²) 的 confining quartic，不预设 Gaussian），且固定 q 个 ortho-normal 线性传感器、等噪声 variance，所有相同 rank 子空间的静态 noisy density 由 rotation 相同；F 可写 f_0 I_q。于是短窗精确 coefficient 正比于 ||C K Cᵀ||_F²，常数对 C 完全一样。设 K 实反对称的 canonically paired singular values σ1≥σ2≥...（每个非零值以2维 block 出现）；rank q 的投影 P=CᵀC，压缩 PKP 反对称，rank≤2 floor(q/2)。压缩 singular value 逐个≤相应 K 的 singular value，因此
    max ||C K Cᵀ||_F² = 2 Σ_{j=1}^{floor(q/2)} σ_j²
（零 block 按零补足）。选最大若干不变二维反对称平面达到；若多一个奇数通道，它最多提供零块，不增加该 leading term。该最优解不靠 Gaussian approximation，甚至不需要求实际 F 的数值。它仅适用于额外 radial Gibbs 对称子类，不能无条件外推到 original spatial O(2) coupled lattice；后者用 (1)–(2)。

## 4. 真实两格点非高斯示例的可编程标定

沿 E_M2_STATIC_FISHER_REPLAY 的 illustrative true interacting H，B=I，deterministic Gibbs moment 给
    S≈[[.37175664,.06694319],[.06694319,.37175664]],
    s_minus=.30481345, s_plus=.43869983.
故奇空间组合 w_minus=(1,−1)/√2 的 generalized |q|=1/s_minus≈3.28069509，且优于同相 w_plus 的 |q|≈2.27946295。弱读出领先 KL 系数比在相同资源下趋于 (s_plus/s_minus)²≈2.07141284，而不是仅因为一个观测量方差更大（两者标定 SNR 完全相同）。这是旧示例 static moment 计算和精确理论预报，不新增物理轨道或原相机参数优化。

无论这个例子或一般定理，输出的是一个具体 measurement-direction design criterion 和严格 short-window coefficient；没有证明真实临界 θ 差异。意义在于相同动力学的可逆/不可逆信息选择可在测量前从物理矩阵和 time-even static calibration 定量预测。