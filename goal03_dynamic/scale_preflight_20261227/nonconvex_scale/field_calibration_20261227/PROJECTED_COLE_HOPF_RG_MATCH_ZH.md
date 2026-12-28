# 原物理主动场的非微扰坐标映射：bare p、噪声混合与 UV 边界余项

**目标：** 在原物理 Fourier Galerkin 而非额外 Gaussian 模型中，解释可逆能量型 readout mixing 的微观来源。真实三维临界动态本征值、匹配的非零振幅及 Jp 主导性仍未证明；本页是具体数学接口，不是 Gate D 或 θ PASS，无新数据。

## 1. 有限截断真实可逆坐标变换

令 P=P_R 为正交保留 Fourier 球，φ∈Ran P，原工程场（D=1）：
 dφ=[Δφ+gP|∇φ|²+P L_loc(φ)]dt+√(2D)P dW，
 L_loc=−rφ−uφ³/6+H。
定义 **投影 Cole–Hopf** 坐标 Y=F_g(φ)=P[(e^{gφ}−1)/g]。g=0 连续延拓。Jacobian J_g=P e^{gφ}P 对任何有限 φ 和非零 v∈Ran P 都严格正定：
  〈v,J_g v〉=∫ e^{gφ}v²>0。
沿直线积分得到严格单调映射，故 injective，并在其开 image 上有光滑 inverse（不需要宣称 onto all R^N）。这是原有限物理状态的真实变换，未把非线性函数错误地当作仍完全在 Fourier 球内。

由 Itô，噪声 covariance=2D J_g²。二阶方向导数 D²F_g(v,w)=P[g e^{gφ}vw]；真实正交 Fourier 基的 ∑ e_i(x)^2=N，故 Itô 端项 DgN P(e^{gφ})=DgN(1+gY)。链式 Laplacian：
 ΔY=P[e^{gφ}Δφ+g e^{gφ}|∇φ|²]。
真实变换后 drift **exact**：
 b_Y=ΔY + P[e^{gφ}P L_loc(φ)] + DgN(1+gY)
       − g P[e^{gφ}(I−P)|∇φ|²]。

最后项是 **UV projection commutator**，不是随意忽略的常数。P(I−P)=0，故 linear in g 的 active gradient-square 在有限截断中也精确消掉，残余从 g² 开始（在有限 φ 上）。点态 norm:
 ||gP[e^{gφ}(I−P)|∇φ|²]||₂
 ≤ g² e^{|g| ||φ||∞}||φ||∞ ||∇φ||₄²。
已用 exact rational 多项式 Taylor jet 做 3 个 R ×3 个截断阶数的独立 Fourier identity（9/9，含有限 jet 的 g f'−f'' 项以及 Itô trace）；不是用 Gaussian 近似做证明。

## 2. 真实 readout 非线性与 p 方向

实际相机仍测量 φ 的原低 Fourier，而非 Y，不变三复模式、帧数、噪声。逆变换在 g=0 的 exact tangent：
  φ=Y−g/2 P(Y²)+O(g²)。
这给出 **bare p 的能量型偶 readout mixing 的显式微观来源**，对应协作方 p 冗余本征方向的最低阶场重定义。对任一保留模式 k，有限 g 的 exact remainder 控制可直接用 Fourier Cauchy：
 |φ_k−Y_k+(g/2)[P(Y²)]_k|
 ≤ g² e^{|g|M}[||φ||₃³/6+||φ²||₂(2||φ||₂+(|g|/2)e^{|g|M}||φ²||₂)/4]，
 M=||φ||∞。证法：Taylor exp remainder 的 Fourier L1 bound，加 |(Y²−φ²)_k|≤||Y−φ||₂||Y+φ||₂。没有隐藏读取新的物理量，E 模是在数学坐标重写中出现。

必须同时变换噪声/势，不能将 Y 误当新的平衡 Ising scaling field。精确坐标变换保证原路径 law 和相机 law 一致；并不移除真实不可逆性。非零 bare p=g 也不自动意味着三维固定点的 p amplitude 非零：Y 本身可能有额外的能量重叠，higher even composites 可混合，UV commutator 与噪声/场校准参与 RG。需要证明这些不会相消、没有更慢竞争项，才能推出 θ_A−θ_B=2(Δ_E−Δ_σ)。

## 3. leading UV commutator 的可认证 Gaussian 带宽结构

展开最后项的 g² 首项，对固定低波数 k：
 C₂,k=−g²[P(φ(I−P)|∇φ|²)]_k
     =g² Σ_{l∈K_R, q=k−l∉K_R} Σ_{p+r=q, p,r∈K_R} 9(p·r) X_l X_p X_r。
这里至少一个 l 落在球边界厚度 |k| 内，|l|>R−|k|。Wick 分解产生确定的线性 X_k counterterm（p 或 r 与 l 收缩），留下 normal-ordered cubic。线性项**必须保留/匹配**，不能拿作额外不可逆指数。

对工程 Gaussian covariance s_k=1/(K_k+m), K=9|k|²，g_R²=3/(2500R)。排序、合并同一三元组后：
 Var(:C₂,k:) ≤ 6 g_R^4 N_R Σ_boundary s_l = O(R)。
证明：多项式相同对称词至多6个排列，Cauchy 后 factorial 恰给6；(9 p·r)^2 s_p s_r≤1（零腿系数0），每个 l 至多 N_R 对；固定 k 的边界 lattice cardinality O(R²)，s_l=O(R^-2)，N_R=O(R³)。normal-ordered cube 的 Gaussian OU rate sum ≥9(R−|k|)²+3m=Ω(R²)，因此
 **||A_G^-1/2 :C₂,k:||²_ν=O(R^-1), ||A_G^-1 :C₂,k:||²_ν=O(R^-3)**。
虽然 instantaneous raw source 随 UV 可能增大，Poisson/time-integrated Gaussian projection 却衰减。这把 cutoff 匹配问题定位为需要控制的 high-frequency propagation，而不该按瞬时 norm 判断。精确 rational shell aggregation 脚本另列 R3–8，physical g_R² 同既有工程缩放。

真实 interacting μ 的梯度能量不等于 Gaussian spectral；需要实际 density 与漂移 mismatch 能量 residual。例如 ψ_G=A_G^-1 C₂，C₂=δν∇ψ_G=δμ∇ψ_G+(δν−δμ)∇ψ_G；第二项须真实有号 H^-1/传播费，绝不能把上述 Gaussian O(R^-1) 自动升级成三维 RG exponent。全 finite g commutator 也包括 g³+ 高阶项，仍须一致控制。此处回答了 bare p 的明确来源和一个具体可检验的 UV 桥，而非 nonperturbative 同指数差已经证明。

复算 projected_cole_hopf_exact.py、cole_hopf_boundary_commutator.py。所有计算为数学 Fourier 代数，未买物理轨迹、未开启确认。
