# 真非高斯 b,c 读出：odd Schur 无直接相机返回，但有具体低隐藏通道与定向有限时间度量

原 M1 真被动 quartic Gibbs μ（有限 Galerkin，H=0 对称基点），原 h=.004；不更改 geometry，不采样。接 `tirg_actual_fixed_gap_signed_schur/REPORT_ZH.md`。此处讨论其真实二阶弱系数，不把它移植成固定非零驱动的 uniform Taylor 界。

## 1. b,c 的特殊条件投影恒等式

空间 translation 作用 X_k→e^{ik·t}X_k。两个线性独立的 b,c 存在 t 使 e^{ib·t}=e^{ic·t}=−1。实际被动 μ、L 与全域 Fourier inversion R:X→−X 均对称。对任意 translation-neutral odd scalar F，条件在完整两个复数 X_b,X_c 上，P_bc F=0：组合 R 与上述 t 保持这两个 complex readouts 逐点，但 F 变号；条件分布保持。也保持两个模的全部 histories（被动 law），另加独立 detector noise 不破坏该潜在条件对称。此结论不是假设 Gaussian，也不局限多项式。

f,g 是两模 powers（可取 bounded smooth detector-averaged radial tests），L,P_t preserve neutral/even，实际 s_J,s_p,e 均 neutral/odd，T=j·∇是 neutral parity switching。故 P_bc(e P_t f)=P_bc(T P_t f)=P_bc(D∇e·∇P_t f)=P_bc((Le)P_tf)=0；也适用于任意其它 true neutral odd 卷积 source。对整个 odd neutral scalar Hilbert space，P_bc=0，A_QQ=A_odd：以这个 observer-aligned split 不存在直接 low-return Schur term。注意这里 Q_bc 包含所有不可直接读出的 neutral odd hidden modes，不能套用 safe outer shell 的 R² gap。若改以真实 safe high split，仍有 low-return，见原报告。

## 2. 具体低隐藏返回：可检验低矩，不是全场 Hodge 范数

在上述 odd neutral sector 下必然存在 F0=X0 以及在 d=b+c 或 d=b−c retained 时的复三角 F_+=X_b X_c X_{−(b+c)}、F_−=X_b X_{−c}X_{−(b−c)}，均 P_bc=0。它们并非高壳：原 b=(1,1,0), c=(1,2,0)（符号可反），d−=(0,−1,0) retained at R3，d+=(2,3,0) retained at R≥4。R3 上只有 d−；R4+ 两者。精确 Gaussian reference 低 charge 选择已经证明二阶 JJ full coefficient 只涉及这些及零模（fn_history_original_typical/bc_gaussian_competitor/BC_PURE_J_LOW_TRIAD_SUPPORT_ZH.md）；不证明实际 μ 高阶支持仅这些。

H0=X0, each real/imag triangle H± are odd neutral centered. With normalized complex Fourier Γ(X_k,bar X_k)=1, Dirichlet energy E(H0)=D and complex E(F±,F±)=D E(S_b S_c+S_b S_{d±}+S_c S_{d±}) since all 3 charges are distinct up to sign. The odd sector (or Q_bc) gap is therefore **≤D/Var(X0)**; any real/imag low triangle also gives a Rayleigh upper, or sum both real/imag gives the complex ratio above. No R² high gap can be deduced merely by the two-camera projection. In Gaussian proper static-match r≈2.90781458, D=1, these ratios exactly r, 3r+K_b+K_c+K_d: 2.9078, 80.7234 for d−, 188.7234 for d+ (K=9|k|², b18,c45,d−9,d+117; latter 188.7234 vs former 80.7234). h=.004 gives h r=.0116313, h triangle rates .32289/.75489, respectively. Thus the Gaussian comparator at the actual h has no fast asymptotic damping for these channels. Actual Rayleigh upper numbers require actual passive low moments, not borrowed Gaussian data. A Rayleigh upper is not a spectral weight lower of arbitrary reached source.

For a finite set of actual real odd low probes H_i, define G_ij=〈H_i,H_j〉, E_ij=D〈∇H_i,∇H_j〉. For any actual reached odd F, ℓ_i=〈H_i,F〉. Variational compression gives exact **〈F,(A+h^-1)^−1 F〉 ≥ ℓ^T(E+h^-1 G)^−1 ℓ** (use Moore-Penrose if dependent). This gives a necessary check for any claimed independent smallness of odd arm. In complex triangles take real parts after same normalization. Finite-R full support makes fixed distinct polynomial probes independent except real deterministic aliases; choose independent ones. This is lower not upper; does not claim lower on signed arrow (antisymmetric terms may cancel).

For actual T=j·∇, A_e=D∇e·∇, stationary antisymmetry and integration by parts give exactly

 ℓ_0(Tu)=−〈u,j_0〉,
 ℓ_0(A_eu)=−〈e,X0 Lu+D∂0 u〉,
 ℓ_H(Tu)=−〈u,TH〉,
 ℓ_H(A_eu)=−〈e,H Lu+D∇H·∇u〉.

Here u=P_t f; ℓ_H is a concrete physical response of the independently calibrated residual score e, not calibration by arrow. At t=0, ∂0 f=0 and ∇H·∇f for each monomial triangle reduces exactly to its charge-b or charge-c leg (for f=S_b, derivative Γ(H,S_b)=H if H contains X_b or X_-b once). So these source rows need actual signed static response with X0 Lf, H Lf, H and current pairing, plus their true finite-time continuation. Uniform mass and field means alone do not pay these. Calibration of one field response or one SH triangle does not make the other rows or their reachable histories zero; already protected Gaussian compensated-curvature counterexample has nonzero h response. This is a known precise comparator obstruction, not an actual critical counterexample.

## 3. Exact directional finite-h spectral metric (no uniform gap assumed)

Let A=−L on actual odd neutral scalars and H_t(A)=∫_0^t exp(−sA)ds, on λ=0 defined t. For the signed odd-memory triangle in parent's identity define F_a=A_e P_a f, G_c=T P_c g. On time simplex a,b,c≥0,a+b+c=h, positivity and selfadjointness imply

 |∫_simplex〈F_a,e^(−bA) G_c〉 da db|
 ≤ [∫_0^h 〈F_a,H_{h−a}(A)F_a〉 da]^(1/2)
   [∫_0^h 〈G_c,H_{h−c}(A)G_c〉 dc]^(1/2).

Proof split e^(−bA/2), Cauchy over simplex. Exact time weights fixed h, not short-lag expansion. By scalar spectral calculus, H_t(λ)=(1−e^−tλ)/λ ≤ min(t,1/λ) ≤ 2/(λ+t^-1) ≤ 2/(λ+h^-1); more sharply H_t(λ)≤ 2t/(1+tλ). Thus use actual negative norm of reached source weighted by h−a, not global gradient norm or full gap. Swapped triangle same. Direct safe high isolated piece e^(−b A_QQ) gives H_t≤γ^-1, exactly previous root bound. For the endpoint convolutions with E=e f or e g the same Cauchy has first factor 〈E,H_h(A)E〉, second ∫_0^h〈G_c,e^−(h−c)A G_c〉 dc; also apply one directional spectral projector onto λ≥Λ, first ≤Λ^-1||E||² and second energy/time integral. These are true-operator bounds even when slow odd sectors exist.

One direct useful sufficient criterion for observer-specific weak J² competition at fixed h is: for independently calibrated e=s_J−αs_p, both e-arm weighted time-integrated negative norms above are o(relative target squared divided by corresponding T-arm weighted norm), AND signed endpoint term 〈w_e,fP_hg−gP_hf〉 and true instantaneous current are paid on their actual joint scale. Either use original current form (instantaneous k_e plus two triangle bounds), or use transferred endpoint form (w_e plus endpoint/Le forcing); do not double count the representations. This does not need all Q_bc odd modes fast or global e small. Can further split by actual spectral measure Π_{<Λ},Π_{≥Λ}, triangle bound sums separately, keeping the <Λ exact signed transfer if available; high bound gives Λ^-1. The preceding low-probe variational Gram is a test of any absolute smallness claim on full directional norm, but cannot price complement or signed cross by itself.

For the original critical family, existing safe high coercivity does not control Q_bc, and existing independent static field/mass calibration does not establish these low-probe rows for reached u. The original actual active R3 field derivative bound (`fn_field_bc_field_response`) is coarse and wrong base for the passive weak coefficient; its numerical upper cannot be imported into this negative norm. The calibrated nonconvex roots likewise cannot be merged. No uniform physical low-mode gap or independent Jp directional normalization has been established, so only this exact observer-specific reduction/criterion and concrete low channel obstruction are proved. No fixed-drive Gate D claim; no acquisitions.
