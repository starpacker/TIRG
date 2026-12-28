# 独立物理 mass–spin 校准的 exact finite-time FDT：为什么静态 p 不自动控制原固定 h

原 M1 finite cutoff, exact passive μ and weak active g physical V_J, actual stationary ρ_g, generator L_g =L_{s,g}+T_g, T_g=v_g∇ solenoidal. 真实物理局域 mass perturbation C_i=.5∫e_i φ² (在 potential 增加 η C_i), spin X_{−i}. 不是把 p 重新定义为相机符号后验；只用独立物理 source derivative. 以下精确 finite-time 响应是数学恒等式，未改变任何原接受协议。

## 1. True steady FDT from generator, no equilibrium assumption

For scalar physical potential perturbation C, start exact ρ_g steady, switch small η C at t=0, hold till t; observable X. First step response (derivative at η=0):
 R_g(t)=−∫₀ᵗ E_{ρ_g}[∇C·∇P_s^g X]ds
 (stationarity removes left semigroup on initial density).
Since L_{s,g}=Dρ_g^-1 div(ρ_g ∇) selfadjoint and L_g=L_s+T,
 −E∇C·∇P_s X = D^-1〈C,L_s P_s X〉
                  =D^-1[∂_s〈C,P_s X〉+〈T_g C,P_s X〉]
using true T skew. Constants center where necessary. Therefore exact
 **R_g(t)=D^-1[〈C,P_t^g X〉−〈C,X〉+∫₀ᵗ〈T_g C,P_s^g X〉ds].**
For g=0 this reduces usual equilibrium potential FDT. For finite-R steady well-defined response at t→∞, static ∂η mean =−D^-1 Cov(C,X)+D^-1 integral current term. Differentiation g near0 gives true physical p static vs transient:
 d_g R_g(h)|0 =D^-1 [C'_g(h)−C'_g(0)+∫₀ʰ〈j·∇C,P_s X〉_μ ds],
 p_static =D^-1[− C'_g(0)+∫₀∞〈j∇C,P_s X〉ds],
where C'_g means derivative of true connected lag covariance 〈C(0)X(t)〉 under weak active g (not merely stationary score), j=V−D∇s_J. Thus
 **p_h−p_static=D^-1[C'_g(h)−∫_h^∞〈j∇C,P_s X〉ds].**
This is exact full temporal discrepancy, not a missing global mass response norm. In original protocol h=.004 fixed and physical scaling unchanged. Independent physical statically calibrated p can be small by cancellation of static composite + infinite-time current term, without controlling fixed gap.

Agent earlier exact actual parameter score equation L ∂η s_J=−D^-1 j∇C yields same static identity
 p_static=−D^-1 [〈X C s_J〉+〈C,j∇A^-1 X〉] (centered nonzero charge), since j skew and finite-R resolvent. Field/mass compensation via actual independent static derivative path adds its own terms, not selected based on time arrow.

## 2. 真有号 spectral obstruction

Set A=−L passive, signed spectral measure ν(dλ)=〈j∇C,E_A(dλ) X〉.
 Infinite current integral=∫ λ^-1 ν(dλ); finite=∫ (1−e^-hλ)/λ ν(dλ). Actual C'_g(h) also includes true stationary score and propagator shifts. Even if both marginal directional current/score norms finite, ν generally signed (different vectors); zero-frequency signed cancellation cannot imply fixed h cancellation. Needed actual *relative spectral price* or signed matching of these particular physical response kernels (along with b,c movie kernels which are different observables). A full gap alone doesn't restore it.

## 3. Concrete real stable quadratic SDE counterexample to static→finite inference (NOT M1)

Use x,z independent OU with rates1,2 and diffusion1, y rate3 forced by weak quadratic active source:
 dx=−(1+η)xdt+√2 dW_x,
 dz=−(2+η)zdt+√2 dW_z,
 dy=[−3y+g((x²−1)−4(z²−1/2))]dt+√2 dW_y.
This is an actual triangular stable nonreversible diffusion; x,z independent stationary Gaussian, y linear stable driven by their stationary squares, unique steady law, all polynomial moments. Physical potential mass perturbation C=(x²+z²)/2 changes two independently measurable masses η. At η=0 actual mean active forcing0 (normal order). Static weak mass–spin response 
 ∂η∂g E y = (1/3)[−1+4/2²]=0.
Start ρ_g at η=0, switch physical η at t=0. Variance derivative x:−(1−e^-2t), z:−(1−e^-4t)/4. Thus p_h=∂η∂g E y(h) solves
 ẋp=−3p+e^-2t−e^-4t, p(0)=0.
Exact
 **p_h=e^-3h(e^h+e^-h−2)>0 for every h>0**, while p_static=0.
No unphysical signed density construction or label trick: this is one real diffusion with physical mass perturbation and observed spin, exact quadratic weak active source. It does not refute actual M1; it forbids inferring fixed-frame mass–spin suppression merely from static Schur calibration. Similar signed cancellations can arise for actual camera current kernels and must be excluded using their real generator.

No additional integration or protocol redefinition; Gate D remains NOT PASS.
