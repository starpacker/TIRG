# 真物理尺度安全薄壳：extracted 局域 gradient 生成 coefficient 的严格正性

数学-only，actual nonGaussian conditional Gibbs at zero low background，scaled variables V=R³, ψ=y/√R, ũ=u_R/R (原 1/3), r̃=r_R/R²。选 outer safe shell T={αR≤|k|≤R}，n=N_H/V；outer stiffness 9+r̃ uniformly positive and bounded, α sufficiently near1 so c≤K'+r̃≤C fixed, K'=9|k|²/R², δK=9(1−α²) small。可用前述 p>3 Schatten bootstrap k_p<1。这里只处理已经精确抽出的 mean+gradient conditional drift coefficient，不宣称 χ_rem、实际 active 或 full fixed h 都已抵消。

在真 conditional μ，z=∫ψ²，k=∫ψK'ψ，q3=∫ψ³，q4=∫ψ⁴。上一实际物理 scale 恒等式

    C_loc/R² = ũ V Cov(k,z) − (ũ²/18) V² cum(k,q3,q3).

此前仅知两项 possible same order at finite shell density；在**薄 physical shell**可以严格分辨 n 的领先阶。

## 1. 真实 mass variance 有正的体积归一化下界

Strong convex gives per-real-mode E ψ_i²≤1/(cV)；对每 i，真实 Gibbs IBP E[ψ_i ∂_i(VU)]=1，E[(∂_i(VU))²]=E∂_i²(VU)≤V(C+(ũ/2)n/c)，其中 translation invariance Eψ(x)²≤n/c。Cauchy 反给 E ψ_i²≥1/[V(C+ũ n/(2c))]，故 Ez≈n。高 true field pointwise subGaussian ⇒ Eq4≤C_4 (n/c)²。

定义 true virial D_v=ψ·∇(VU)=V(〈ψ,Aψ〉+ũ q4/6)，A=K'+r̃. Gibbs radial IBP 给 E D_v=N_H, Cov(D_v,z)=2Ez，且 Var D_v=E[ψ·∇D_v]=V[2E〈ψ,Aψ〉+(2ũ/3)Eq4]≤C₁ V n for n bounded。于是

    V Var(z) ≥ V(2Ez)²/Var D_v ≥ c₁ n>0.

此处没有用 Gaussian approximation。另由 BL V Var(z)≤4Ez/c=O(n)。

令 k=9z+δk，δk=〈ψ,(K'−9)ψ〉。BL 给 V Var(δk)≤4δK² Ez/c=O(δK² n)，故

    V Cov(k,z)≥9 c₁ n−C₂δK n ≥ c₂ n>0

for sufficiently thin outer shell（uniform outer positive stiffness）。同时 absolute upper O(n)。

## 2. Three-point interaction susceptibility 在 n→0 是二阶

取 fixed p≥4, k_p=ũ(2p−1)n/(2c²)≤1/2 for thin shell，root true Schatten bootstrap 给 w_F=D^-1∇F 的量化 n factors。对 F=z,k (quadratic) source derivative normalized Schatten-p O(n^{1/p})，故 M_p=O(n^{1/p}), spatial Y_p=||w_F||_p=O(n^1/2), X_p=||ψw_F||_p=O(n)。对 F=q3，Hess F=6 P M_ψ P，归一化 source O(n^{1/p+1/2})，故 M_p=O(n^{1/p+1/2}), Y_p=O(n), X_p=O(n^{3/2}). Uniform constants depends c,C,p,ũ bound, no R. Normalized Schatten3 bound when p≥4: M3≤n^(1/3−1/p) Mp; hence quadratic M3=O(n^{1/3}), cubic=O(n^{5/6}).

沿真实 symmetric third cumulant identity

    V² cum(F,G,C)=Σcyc E[Hess F(w_G,w_C)]
                 −ũ E∫ψ w_F w_G w_C+(2/V)E Tr(W_F W_G W_C).

For F=k,G=C=q3: Hess k bounded→Y_C²=O(n²); Hess q3 multiplication ψ→X_k Y_C=O(n²); quartic term X_k Y_C²=O(n³); trace product M3_k M3_C²=O(n²). Thus actual

    |V² cum(k,q3,q3)| ≤ C₃ n² (ũ bounded).

这不是 Gaussian replacement，也不需要 connected space tightness。结合上节，对 ũ>0（原1/3），n sufficiently small，

    C_loc/R² ≥ ũ c₂ n − (ũ²/18) C₃ n² >0,
    C_loc/R²=Θ(ũ n).

真实 high conditional 生成 quadratic gradient 的 extracted coefficient therefore has nonzero sign and leading scale within thin safe shell; 上一 actual HS shift proof already establishes same leading for all fixed low external charges in normalized tensor.

## 3. 严格限制

不能宣称完整 generated response 为正：还存在 χ_rem conditional non-gradient Poisson curvature、pure-high current 等真实贡献；它们可能同阶且有号抵消。p_R 物理 mixing、原实际 λ=J fixed drive、sharp all high band and full h propagation 都不由此证明。这里选 thin band 仅在 proof decomposition，不改 original Fourier cutoff，不以此选择物理 r/H。不新增物理积分，Gate D 未通过。
