# 真物理尺度 high Gibbs：删除 sharp 边界的压力与平均质量 susceptibility 稳定性

仅数学，actual high conditional at zero low background，按原物理 scale V=R³, ψ=y/√R, ũ=u_R/R, r̃=r_R/R²。safe high band H 中 κ_k=9|k|²/R²+r̃ 在固定 compact interval 内 c≤κ_k≤C，ũ∈[0,C]；允许物理 bare mass 负，只要 high band positive。B⊂H 为 sharp shift lost boundary rank b=O(R²)，I=H\B（取反演对称实正交子集）。本项 comparison 是纯数学删除 reference conditional modes，不改变任何原 physical cutoff、protocol 或实验。

## 1. Uniform true interacting pressure difference

真实 scaled high Gibbs:
    dμ_H ∝ exp[−V(½〈ψ,Aψ〉+ũ ∫ψ⁴/24)] dψ,
A diagonal κ. Γ_H 为 covariance (V A)^−1 的 normalized Gaussian，Z_H^G=EΓ_H exp(−V ũ ∫ψ⁴/24)。相应 I 定义。Γ_H=Γ_I⊗Γ_B。

上界：函数 v_B↦EΓ_I exp(−V ũ ∫(ψ_I+v_B)⁴/24) 为 even logconcave（joint logconcave 积分 Prékopa），最大值在 v_B=0。故 Z_H^G≤Z_I^G。下界：精确比
    Z_H^G/Z_I^G=E_{μ_I,Γ_B} exp[−V ũ/24 ∫((ψ_I+ψ_B)^4−ψ_I^4)].
Jensen gives lower exp of mean。Γ_B centered Fourier complete pairs 使 point variance σ_B²≤b/(cV) constant，奇项均零。真 μ_I high strong convex BL gives E∫ψ_I²≤N_I/(cV)=O(1)。所以

    −C b ≤ log Z_H^G−log Z_I^G ≤0.

真实 pressure 可加去掉 mass-independent normalization，定义
    p_H=(2V)^−1 Σ_{k∈H} log κ_k−V^-1 log Z_H^G.
该 p 的 r̃,ũ derivatives 等同原 unnormalized Gibbs free energy/volume；missing quadratic determinant difference O(b/V)，故 uniform

    |p_H(r̃,ũ)−p_I(r̃,ũ)|≤C b/V=O(R^-1).

这是真相互作用 ũ O(1) 的 physical-scale statement，不依赖 weak quartic、Wick 或空间 clustering。

## 2. 真 mass mean 与 averaged susceptibility

真实 p′_H(r̃)=½E_H Z，Z=∫ψ²；p″_H=−V Var_H(Z)/4。BL 得 Var(Z)≤(cV)^−1 4 E Z，故 p″ 在整个 safe interval 一致有界。同样 I。有限差分 (在 compact subinterval 内) 得

    |E_H Z−E_I Z|=O(sqrt(b/V))=O(R^-1/2).

对任意 smooth compact-in-safe-interval test η(r̃)，积分分部两次给真实 signed susceptibility pressure stability：

    |∫ η (p″_H−p″_I) dr̃|≤ C (b/V) ||η″||_1.

即 averaged normalized connected V Var(Z) 在删除 sharp boundary 时稳定。没有将它当作 at a fixed calibrated r̃ 的 pointwise susceptibility；后者还需统一 Hessian equicontinuity (如 V² cum(Z,Z,Z) 的 uniform bound)。仅 high gap 给 total quadratic variance O(1/V)，第三 cumulant的绝对矩上界暂不能得到所需 O(V^-2)。

## 3. 与真正 Poisson boundary trace 的关系和未解条件

这证明了 physical Gibbs partition function/first mass derivative 对少量模式的真实稳定性，说明粗 boundary count 本身并非必然改变 leading static mean。但 Helffer–Sjöstrand 的具体 high response w=D^-1∇Z、z=D^-1∇O 所需要的 weighted boundary Poisson gradient trace 不是 pressure mean，也不是 averaged susceptibility。不能将此判断为 pointwise locality 或实际 signed cross 消失；请保留先前 exact boundary energy identity 里的 negative quartic cross，继续证明 derivative/Poisson stability。

特别本证明的 Gaussian determinant/Prékopa 只是用于比较真 quartic distributions 的 normalized integrals，并未拿 Gaussian 替换真实相互作用。零新增物理积分，原 Gate D 未通过。
