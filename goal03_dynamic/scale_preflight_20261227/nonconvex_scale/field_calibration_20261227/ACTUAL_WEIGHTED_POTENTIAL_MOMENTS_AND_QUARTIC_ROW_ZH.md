# 真实相互作用稳态的带权势能矩与部分 quartic row 的统一界
与 ACTUAL_LIE_HODGE_RESIDUAL_AND_UV_MOMENTS 共用同一原真实 fixed physical drive, sharp finite Fourier Galerkin。不采物理轨迹、不假设 Gaussian steady、uniform gap 或全场 LSI。假设有界物理 r,H，u_R=R/3, g_R²=3/(2500R)，Z=||φ||²，Q=∫φ⁴，N≤9R³。上轮已证实际 E Z^p=O(R^p) 任意固定 p。

## 1. 真实加权物理矩（不是仅未加权的总体能量）
从 L Z^(n+1) 的原实际 radial dissipative inequality 保留 Q 而非用 Jensen 替换，
 c u_R E[Z^n Q] ≤ (N+2n) E Z^n+|r|E Z^(n+1)+|H| E Z^(n+1/2).
故任意固定 n≥0（可用插值延伸 fractional），E Z^n Q=O(R^(n+2))。

设 V=½〈X,KX〉≥0。已证
 LV≤Tr K+|r|〈X,KX〉−½||KX||²−(1−11g²Kmax/u)u B∇/2,
 B∇=∫φ²|∇φ|². 对整数 l≥0，stationarity L(V Z^l)，使用 direct product rule
 L(V Z^l)=Z^l LV+V L Z^l+2∇V·∇ Z^l.
V≤Kmax Z/2，∇V·∇ Z^l=2l Z^(l−1)〈X,KX〉≤2l Kmax Z^l。V 非负，LZ^l 的 radial negative Q term 可安全丢掉；剩余各 positive term 用 uniform E Z^s，全部 O(R^(l+5))。因此真实
 E Z^l||KX||²=O(R^(l+5)), u E Z^l B∇=O(R^(l+5)),
 E Z^l||β||²=O(R^(l+5))
（最后用 exact ∫|∇φ|⁴≤11 Kmax B∇）。

再取真实 U=V+rZ/2+uQ/24−H X0，Ũ=U+C R³≥0，存在 C 只依赖物理参数包：负 quadratic 与 H term 可被 quartic Q≥Z² 吸收。上包 Ũ≤C (R²Z+uQ+R³)。stationarity L(Ũ Z^l)：
 LŨ≤Δ_state U−½||∇U||²+½||β||²，
 ΔU=Tr K+rN+(uN/2)Z.
和上一段同理，Ũ LZ^l 的 negative part 可丢，其他项用 E Z^n Q=O(R^(n+2)) 与 E Z^p。cross 2∇U·∇Z^l=4lZ^(l−1)〈∇U,X〉，完整物理 radial gradient
 〈∇U,X〉=〈X,KX〉+rZ+uQ/6−H X0，
其绝对矩已控制。全部正项 O(R^(l+5))，故
 E Z^l||∇U||²=O(R^(l+5)).
实际 ∇U=KX+rX+(u/6)P_Rφ³−H e0，直接平方得
 **E Z^l||P_Rφ³||²=O(R^(l+3))**.
守恒 drift 的这些物理矩无需更改 sharp physical projector。所有 identity 可以在有限 R 以截断 Lyapunov 合法化，再用上述实际固定阶矩。由 deterministic 〈φ,Pφ³〉=Q:
 Q²≤Z||Pφ³||², hence E Q²≤E Z||Pφ³||²=O(R⁴).
另 E Q^(3/2)=O(R³)（interpolation，或者 E[(Q²/Z)^(3/4) Z^(3/4)]≤(E||Pφ³||²)^(3/4)(E Z³)^(1/4)）。这些是实际 local **quartic energy moments**；并非 E∫|φ|⁶（Q^(3/2)≤∫|φ|⁶）。

## 2. 不用完整六阶场矩的固定低 p quartic row 部分付款
考虑未平滑 reference S_G (antisymmetric linear)，S_G D_quartic^T 的固定 p row 在 Fourier 上是 u g 乘 projected cubic：
  Σ_a [R_p(p−a) X_(p−a)] (φ²)_(a−q),
 R_p(l)=(Kp−K_(p−l))/(a_p+a_(p−l)+a_l).
l,a,q 都需原球保留，外输出 l_out=p−q 也可能因 p≠0 跑出球。R_p(l)=-1/2+M_p(l)，其中 M_p 为 shifted elliptic resolvent 的 affine numerator，order −1（p=0 为 −2）。确切分母 18|l−p/2|²+(27/2)|p|²+3m；双周期热核 representation 给 M_p:L4→L∞ bounded（3D 一阶 Riesz potential kernel 局部 ~|x|^-2，L^(4/3) 可积；远端指数/周期 bounded）。m>0，p fixed。 
将未被 shifted ball clip 的 M_p φ 用于 product:
 ||φ² M_pφ||²₂≤C ||φ||₄⁶=C Q^(3/2)，故真实 high output Gaussian-algebraic-preconditioned squared row ≤C(u g/R²)² E Q^(3/2)=O(1)。对 shifted input 被 clip 的薄 shell |l|≥R−|p|，M_p(l)=O(1/R)，shell count O_p(R²)，故 |Fourier clipped M_pφ|∞²≤C_p Z。它与 φ² product 的 L²²≤C_p Z Q，真实 E ZQ=O(R³)，也 O(1) preconditioned。不需 sharp ball L4 bound。

常数 −1/2 部分：在输出 p−q∈W_R 且不计 shifted input missing shell 时，是 explicit P_Rφ³，上一节 E||Pφ³||²=O(R³) 直接给 uniform high row。因此 **p=0 时 S_G D_quartic^T 整条高 row 无 boundary loss，已经由真实矩严格 O(1) preconditioning**。原相机非零 mode p 时，仍需付款：
 (i) shifted input a∉W_R 的常数 −1/2 thin-shell term φ²φ_boundary；
 (ii) output p−q∉W_R 的 thin-shell P_outφ³。
不要用实际投影三次矩冒充这两个 projector error。另一侧 D_quartic S_G 的相依 symbol 也未直接化成 P_Rφ³，仍需 signed convolution 或 true 2-form coercivity；实际 Q2逆、低 shell 与 terminal 另外未证。

该补充说明部分 quartic 价格可不依赖完整 local sixth bound，且将欠款定位到 sharp shifted-boundary 与另一侧矩阵乘积。完整物理 current H^-1 或 τ 仍未完成，Gate D NOT PASS。
