# 真实高壳 thermal Ward 的定向物理响应：非零杠杆、带符号桥及独立标度障碍

固定实际 calibrated 3D Galerkin 生成元 L=Δ+b∇，b=−KX−rX−uPφ³/6+gP|∇φ|²+H e0；不把真实 ρ 换成 Gaussian/passive，不做任何新积分。与 ACTUAL_UV_BRACKET_TIME_CORRECTOR_ZH.md 的时间 Ward 不同，这里微分**独立真实 mass/field 参数**，得到从真实高 thermal power 到响应 score 的有号精确恒等式。它尚不支付 low magnetic overlap 或 K_* 比值的次幂界。

## 1. 真实 charged 高热正确子与校准不敏感的严格响应

取一个原相机低 charge k≠0，f=√2 cos(k·x)（sin 同理），高壳 H={ηR≤|p|≤R}，要求 k∉H。以下采用实正交 Fourier 规范；复 Fourier 是其 unitary complexification，C=E[(X−E X)(X−E X)^T] 在复表示中 diagonal S_p。平移不变 ⇒ E X=m e0。定义真实 multiplication M=P f·P（矩阵对称），B 为唯一高壳对称矩阵，(K B+B K)=H M H，
 B_pq=(H M H)_pq/(Kp+Kq),
 a_f=½ X^T B X, e_f=½ X^T H M H X.
非零 charge 保证 Tr B=0、E a_f=E e_f=0。点态 ∇a=B X 仅高模。对真实空间 mass perturb F_r=−M X，partner-consistent field compensation α F_H=α f，F=F_r+αf，其真实 score s=∂ logρ（已证 finite-R 域）满足 ∇s∈L²ρ 与 stationary derivative
 〈s,L a〉=−〈F·∇a〉=Tr(M B C)=W_f>0
if high shift set nonempty. 均匀 mean 项因 B e0=0 消失，field 补偿项因 f∉H 点态正交；不假定 α 很小，不用实际 gate 极性或 A/B 比值选 α。

W_f=Σ_{p,q∈H} |M_pq|² S_p/(Kp+Kq). 复 Fourier f cosine/sine 的 shift entries modulus 1/√2；S_p=S_-p，I={p∈H:p+k∈H}，
 W_f=Σ_{p∈I} S_p/(Kp+K_{p+k}),
 D_a=E||∇a||²=Σ_{p∈I} S_p/(Kp+K_{p+k})².
Hence Z_I=Σ_{p∈I}S_p,
 Z_I/(18R²)≤W_f≤Z_I/(18η²R²),
 Z_I/(18R²)²≤D_a≤Z_I/(18η²R²)².
Under previously established actual nondegenerate diagonal bracket g_R² Z_I ≍1, g_R²=3/(2500R), these imply W_f ≍R^-1, D_a ≍R^-3, W_f/√D_a≍√R. Thus an independently perturbed physical thermal source has nonzero and quantitatively normalized high-shell leverage, even after uniform mean-derived field compensation. At finite R with k inside H, omit that case or change declared cut; don't assert f∉H when false. No new sampling.

## 2. Physical thermal inverse correction is not the mean Ward correction

Exact L a_f=−e_f + N_f, with
 N_f=−r X^T B X −(u/6)(BX)·Pφ³ +g(BX)·P|∇φ|².
H term and diffusion trace vanish. Hence
 **〈s,e_f〉=−W_f+〈s,N_f〉.**
A negative physical response of true high thermal energy needs the signed derivative correction, e.g. |〈s,N_f〉|<W_f. Scalar diagonal stationary Ward fixes a mean, not this score insertion. In actual stationary law let A=−ρ^-1 div(ρ∇), T=v·∇, centered H⁻¹ norm ||h||_-1=||A^-1/2 h||₂. The proven true score equation (A+T)s=δ^-ρ F gives ||∇s||₂≤||F||₂ by energy, so
 |〈s,N_f〉|≤||F||₂ ||N_f||_-1.
This is one concrete sufficient fee; it remains unpaid at fixed actual nonzero drive and especially across nonconvex scales. A small empirical mean of centered quartic Ward correction is not a bound on this response covariance. In fact charged E N_f=0 by translation identically, regardless of its H⁻¹ norm.

## 3. Exactly what is still needed for the low physical Schur response

Let x=X_f centered, same real Fourier charge. Direct response χ_f=〈s,x〉 is the mass→spin physical response with α fixed by independent uniform calibration. Since ∇x=f and ∇a has only high components, Γ(x,a)=0 pointwise. Integration of L(xa) gives
 **〈x,L a〉=−〈L x,a〉**
which is a signed low/high dynamic transport moment, not a positive power. For every independently chosen scalar γ,
 |χ_f−γ W_f|≤||F||₂ ||x−γ L a||_-1.
This is a quantitative sufficient certificate for signed χ_f: needs |γW_f|>that fee. It can be computed at finite R using the true reversible part A, not a Gaussian replacement or assumed nonconvex gap. The independently optimal H⁻¹ approximation chooses
 γ*=〈A^-1/2 x,A^-1/2 L a〉 / ||L a||_-1²,
 numerator =−〈x,a〉 + 〈A^-1 x,T a〉.
Thus the missing signed numerator consists precisely of physical static spin/thermal covariance plus actual nonreversible inverse cross. Positive W_f and positive Dirichlet probe Gram bound neither its absolute magnitude nor its sign. Norm of the residual (or its projection on actual s) must also be controlled; this is not just an unconstrained correlation coefficient. The same projection can use several high-shell charged correctors with fixed η and rank, Gram controlled independently. Diagonal Ward derivatives in any k≠0 charged perturbation vanish identically by translation; they cannot supply this off-diagonal bridge.

An exact generator-class counterexample to implication from these physical high Ward bounds alone: even true interacting φ⁴ Gibbs at g=H=0 with u>0 and any finite r (including nonconvex). It has positive W_f and strictly positive independent mass/field Dirichlet Gram, but due X→−X, s_r even, x odd, a,L a even, and α=0 from uniform zero-mean field compensation; therefore χ_f=0 and γ*=0 exactly. This does NOT show a cancellation for the actual frozen nonzero g_R. It proves that Ward positivity, thermal Gram and marginal even moment bounds, without quantified signed active transport, are insufficient premises. Also ±g partner pair (H±) has identical W_f, D_a and diagonal powers/mean Ward; χ_f has opposite sign by parity. Even scalar premises alone cannot fix oriented sign.

## 4. Implication for independent p_R and K_*²/(1+B_*) target

The high Ward is an actual physical response certificate, not an observed p definition. Matching p_R requires at least signed mass/spin inverse cross and thermal response correction (above), normalized by independent spin/thermal probe susceptibilities, and control of nonvanishing projection onto the original reachable camera test. Even actual χ_f≠0 does not by itself equal parity overlap 〈d,X s_s〉: stationary partner derivative includes separately 〈d′ X〉. The actual dynamics and metric may yield cancellation in this sum. No argument here identifies the camera current vector W (or multi-frame time test) with L a_f. For subpower K ratio in ξ, a scale-uniform physical bridge must therefore supply signed normalized overlaps, or a controlled residual uniformly smaller than the independent physical signal, plus actual finite-gap observable propagation. Prior exact Ward time-corrector and old calibrated static diagnostics isolate strong kinetic terms and shrinking statewise residual, but don't bound this response correlation. This is a concrete missing condition, not a new claimed exponent. R4–5 nonconvex actual Poincaré/gap is not presumed. No new integration or confirmation access; Gate D not passed.

### Reproducibility/normalization audit
Definitions and signs follow ACTUAL_PHYSICAL_MASS_RESPONSE_MATCHING_ZH.md (actual score (A+T)s=δ^-ρ F) and fn_history_rg_block/ACTUAL_UV_BRACKET_TIME_CORRECTOR_ZH.md (actual stationary high diagonal Ward). Real operator a covariance trace invariant under unitary complexification; cosine multiplication has both shifts 1/√2, two contributions equal by p→−p. Positive W follows pointwise S_p>0 for positive smooth actual density. No hidden true data beyond already declared actual generator.
