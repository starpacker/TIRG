# 真稳态符号差 d 的被动 Poisson 对偶：消去未知 d 的可见源定价
沿用 ACTUAL_PARITY_AVERAGED_RAW_TELESCOPE_ZH.md 的真实 raw sign 公式(R)。L0是真被动梯度生成元，B=b1·∇真实主动顶点；ρ_s=(ρ_+ + ρ_-)/2，d=(ρ_+−ρ_-)/(2ρ_s)，ρ0=真实相同参数被动 Gibbs 律。有限驱动不作小 g 替换、不买物理轨迹、不开确认。

真实 odd steady equation in L²(ρ_s) 给 L0*_{ρ_s} d=−B*_{ρ_s}1。因此对任意合法 test ψ
    <d,L0ψ>_{ρ_s}=−<Bψ>_{ρ_s}.
给定实际 test f，通过真实被动 Poisson L0ψ_f=f−E_ρ0 f。因 E_ρs d=0，
    **<d,f>_{ρ_s}=−<b1·∇ψ_f>_{ρ_s}.**
这是 full-order actual duality，不需分辨全场 d 饱和或 parity score 梯度。ρ0 僅用于定义 actual passive Poisson，不把 ρ_s 替成 Gibbs。有限 R 域与积分可用已证真稳态尾/正则与实际 Poisson 方程截断；如果 ψ_f 的 ρ_s 乘法和 derivative domain 未支付，此界留条件，不从 ρ0 的 contraction 转移到 ρ_s。

将 raw formula(R) 中三种 f 逐项取为 f1=q_F−q_R（实际 odd chain endpoint）、f2=b1·P_grad^(ρ_s)W（实际同分布 Hodge）以及 f3=L0Ψ（真实 gap product）：
 Δ_A = −<Bψ_(q_F−q_R)>_{ρ_s}
       + Σ_edges ∫[<Bψ_(b1·P_grad W)>_{ρ_s}+<BΨ>_{ρ_s}]dt.
最后一项可直接取 ψ_(L0Ψ)=Ψ−E_ρ0Ψ。因为 raw q=(f+−f−)/2 由实际 passive L0 和真实 B forcing，从0出发且 detector乘子一致，每项都含独立的物理 B 与至少一个真实 active/history source。这给无需未知 d 的两源精确接口，**不**等同于弱驱动二次展开，B 固定、ρ_s、Ψ、P_grad、q 都含完整真实 interactions 与符号反馈。

若再作物理被动 Hodge B=J_v·∇+∇χ·∇、div_ρ0 J_v=0，则 reversible gradient-only sign laws ρ_σ^0∝ρ0 e^{σχ} 下 div_{ρ_σ^0} J_v=σ J_v·∇χ；实际加 σ J_v 后 stationary adjoint source on 1 is −J_v·∇χ。即独立物理梯度势与不可逆速度乘积是 relative stationary imbalance 的 exact source。χ 是实际被动 Hodge potential，不直接定义成 renormalized p_R。真实 ρ_s 与 ρ0 的 source-specific discrepancy 可能 extensive；不能因 J_v 在 ρ0 无散便把 ρ_s 内的 J_v contribution 删去，也不能默认两次 B 全是 Jp。 
对用户目标 ξ^{o(1)} 而言，本式允许在同相机/噪声/time scaling 下直接估计真实低方向 B·∇ψ_f（或把 ψ_f 用实际物理 mass/field probe 对应 Krylov/Poisson 子空间分解），从而为 d 的 reachable signed overlap 付价，不从 I_A/H_A 反定义 p。需要真正的跨尺度 passive inverse 方向谱、真实 even stationary density comparator、dynamic q reachability 与 observable tail 费用。R3 强收缩只能赋予 passive/active 有限盒能量可控性；R4/5 nonconvex 参数不得沿用其 gap。此为独立可检验的数学入口，未证明统一 source transport、p_R 幂律、K_*²/(1+B_*)=ξ^{o(1)} 或 Gate D。
