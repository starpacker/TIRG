# 矩形低条件的真实主动低场矩与被动高试探矩：不使用锐球投影 L4 有界性

原 fixed finite drive M1，工程 Fourier 硬球 |k|≤R 不改动。上一页 high Stein-current transfer 的困难之一：被动 high conditional Poisson 等式中需要在**真实主动低场边际**上定价被动条件矩，不可直接使用被动低场的指数尾。本页给一个严格数学条件分块，使该问题得以解决（不把 actual active high conditional 替换为 Gibbs）。

## 1. 数学低块用矩形，而非改变物理 cutoff

物理 ψ=X/√R，V=R³。设原物理安全高质量存在：选择固定 0<a<1，使 9 a²+r_R/R²≥c>0 在考虑的真实参数族上一致（例如已有安全径向包络内）。取
    L={k∈B_R: |k_j|≤floor(a R), j=1,2,3},
    H=B_R\L.
这是证明中对原真实变量重新分块，不新增或移除物理模。高块至少一个分量大于 aR，故原高物理 stiffness ≥c，条件被动 Gibbs Hessian≥cV。低块包含零模与任意固定个数原相机腿（R足够大）。这一分块可按新的矩形 mask 做后续数学估计；不能不加验证地套此前球形或环形 high mask 的几何符号数值。

重要的是物理场本身已支撑于 B_R。因此 P_L 对该场恰是三轴矩形 Fourier partial sums 的乘积，不需要额外锐球投影。该算子在空间 L4 上一致有界。

给一个不依赖外部 multiplier 定理的证明：对一维零均值实三角多项式 f，Hilbert 共轭 h 使 f+ih 只有严格正频。其四次幂零频为0，于是
    ∫(f⁴−6f²h²+h⁴)=0,
    ||h||₄≤(1+sqrt2)||f||₄
由 Cauchy 解二次式得出。非零均值减去均值代价≤2；复函数分实虚再用三角。故一维非负频 Riesz projection P_+=(I+iH+P_0)/2 具有统一 L4 范。任意整数频率区间投影是两个 modulated P_+ 的差（modulation 是 L4 等距）。按三个坐标使用 Fubini，得
    **||ψ_L||₄≤C_box||ψ||₄**
常数独立 R 和矩形边长。没有使用实际锐球投影在 L4 一致有界这一错误命题。

## 2. 任意给定低场上的真实被动条件 Gibbs 矩

固定低场 l=ψ_L，写 high 物理场 h=ψ_H；U_phys 的 high 条件部分为
    V[{1/2}<h,a_H h> + (ũ/24)∫(l+h)^4],
其中 a_H≥c，ũ=O(1) 有正下界，低 kinetic/mass 与零模外场为条件常数。用真正条件径向高分部积分，
    N_H/V= E_H[<h,a_H h> +(ũ/6)∫ h(l+h)^3].
令 ψ=l+h，hψ³=ψ⁴−lψ³，点态 Young |lψ³|≤(1/2)ψ⁴+C l⁴。于是
    **E_H∫ψ⁴ ≤ C(1+∫l⁴).**

还可得到任意条件高矩与指数尾而不假定低场凸性。取纯数学 high Gaussian γ_H，其 covariance=(V a_H)^−1。其 physical pointwise variance≤C N_H/V≤C；故
    E_γ ∫(l+h)^4≤C(1+∫l⁴).
条件非高斯配分 Z(l)=E_γ exp[−V ũ/24 ∫(l+h)^4]≥ exp[−C V(1+∫l⁴)]，Jensen。对固定 0<λ≤ũ_min/24，
    **E_H exp[λ V∫ψ⁴]≤exp[C V(1+∫l⁴)].**
因此若 ||l||₄⁴≤L_*（固定），实际条件 m₄ 及更高固定全场四范矩都统一有界，超过适当固定阈值的条件概率≤e^(−c' V)。比较 Gaussian 只用于下界真实配分，不替换实际条件 law。

## 3. 在真正 active 低边际上也有统一被动试探矩

使用已证的原 actual active 径向能量尾（Agent3 scale/bridge.md 原物理包络）：E_ρ exp[λ₀ V∫ψ⁴]≤ exp[C₀V]（适当固定 λ₀>0）。则由于上面的真实矩形低投影，
    P_{ρ_L}(||l||₄⁴>L_*)≤ exp[(C₀−λ₀ L_*/C_box⁴)V].
选足够大的固定 L_*，得到真实 fixed-drive active *低边际* 指数小坏事件。与第2节合并，给 **实际主动低场抽样、数学被动 high conditional reference** 的全部固定矩及中心高 pair rare-tail 估计可统一支付。比如 E_{ρ_L} E_{μ_H|L}∫ψ⁴≤C，此时条件均值的范数也不需事先假设。若额外有原 movie 条件路径权（density tilt≤e^{S_+}），在 S_+ 适度时低场坏事件可按同一指数尾乘 e^{S_+}；非典型 S_+、具体时间及有号低权仍按原目标价，不声称任意倾斜均自动小。

这填补的是 active transfer 中 **被动高试探矩在 active 低场上的均匀性**。实际 active high 条件分布仍非 Gibbs；真 q-dependent Stein 配对和 D_L u 的 active 传播尚未支付。没有从这个分块重新定义原相机 posterior、修改模型、调用新物理实验或开 confirmation。Gate D 未通过。
