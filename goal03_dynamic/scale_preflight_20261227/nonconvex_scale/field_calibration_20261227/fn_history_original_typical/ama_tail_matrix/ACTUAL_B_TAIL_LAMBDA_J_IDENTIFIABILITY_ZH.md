# 原 B 读出的真实有限盒 λ/J 静态可辨识性：两条尾射线的精确 2×2 矩阵
2026-12-28。固定物理 Galerkin family、原 B 模式 a=(1,0,0), b=(1,1,0), c=(2,1,0)（共轭后与原 camera 一致），K=9|k|²。这是数学真实 stationary density tail 证据，不是 Gaussian reference、不是新 physical simulation；保留原读头与固定协议，未购买任何新实验。结论只为有限 R 的全 B 静态 law 可辨识性。

## 1. 实际 stationary tail 的独立参数方向
真实数学 drift family
 b = −KX−rX−(u/6)Pφ³ + λ Vλ + J VJ + H e0,
 Vλ=−P|∇φ|²−2P(φΔφ), VJ=2P(φΔφ).
λ=J=−g 恢复真实冻结 +gP|∇φ|²。固定 u>0, cutoff 与 readout 不变。r,H 可以独立改变或任意补偿。此 family 的 quadratic terms 为 smooth finite-dimensional polynomial，四次势 U4 coercive。实际 radial Lyapunov drift 〈X,b〉≤−c_R||X||⁴+C_{R,params}(1+||X||³)（固定u>0），非退化噪声，故每个 fixed finite parameter 的 nonexplosion 与唯一光滑正 stationary law 的基本条件保持。真实 tail 证明的 Kato barrier 与 homogeneous transport 只需 B2 quadratic，不依赖其必须为裸 +g|∇φ|²（此前 actual tail audit: fn_history_tail_b_projection/ACTUAL_TAIL_B_PROJECTED_CURRENT_ZH.md §1–2）。对各 fixed finite params，
 logρ(X)=−U4(X)+χ3(X)+O_R,params(||X||²),   G·∇χ3=B2·G, G=∇U4,
 χ3 homogeneous degree3 且对 B2 线性。r,H 只进入较低 homogeneous order。对 same visible direction e、unique hidden quartic minimizer x*(e)，真实 marginal tail（实际 conditional Laplace）
 logρ_B(t e)=−t⁴ U4(x*(e))+t³ χ3(x*(e))+O(t²)
uniform on compact visible nonzero directions (finite R, fixed params)。x* 只依赖 quartic; λ,J,r,H 补偿不改变 x*。故若两个参数的完整 B marginal laws 相等，则它们的 χ3∘x* 必相等：先消共同 t⁴ 项再除 t³ 取 t→∞。这是**有限差分 identifiability**，不贸然将 O(t²) 对参数微分。维持相同 quartic normalization 是假设；若改变 u 则需先从 t⁴ coefficient 另独立匹配。

## 2. 两条真实 visible quartic rays 的精确矩阵
用实正交 cosine e_k=√2cos(k·x)，其他可见 cosine directions v,w。取 e=e_c, (v,w)=(e_a,e_b)；另取 e=e_b,(v,w)=(e_a,e_c)。R3 与 R4 中 3e 的 Fourier mode 均在截断外，故 hidden quartic minimizer 为零，G(e)=γ e, γ=u/4。unique convex minimizer + spatial inversion 保证在 real cosine directions 上无 hidden sine graph。令 H=D G(e), d=∇χ3(e), C=D²χ3(e)：
 (H+2γ I)d=H B2+γ(DB2)^T e,
 H C+C H+γ C = bilinear [γ e·D²B2 + (DB2)^T H + H DB2 + (B2−d)·D²G].
这是同一个真实 χ3 transport 方程在该纯射线的一/二阶 derivative（Euler homogeneity）。H blocks 只耦合±2e shifts。对可见 v,w, J_v=v−H_hh^-1 H_hv 等，实际隐藏 minimizer 的 second derivative 给
 M_{vw}=J_v^T C J_w−(H_hh^-1 d_h)·D²G(J_v,J_w),
 即 D²(χ3∘x*) cross derivative（不是在 hidden=0 错误固定）。H,d,C 均按 exact symbolic cosine Fourier arithmetic 验证；u=1 不失一般性（H,G,D²G ∝u 同时在 Sylvester 方程两侧消去）。数学 code actual_b_tail_lambda_j.py 和全 root ledger ACTUAL_B_TAIL_LAMBDA_J_MATRIX.json。

行分别 pure c 的 cross(a,b)，pure b 的 cross(a,c)，列为 unit λ,unit J:
 R3:
   [−9√2,       63√2/10]
   [81√2/2,    −1899√2/28]
 det=24867/35 ≠0.
 R4:
   [−45√2,     5301√2/70]
   [−30√2,      22998√2/391]
 det=−2052594/2737 ≠0.
Independent check: bare g column 必为 −(λ+J columns)；pure c R3 bare result 27√2/10、R4 −2151√2/70 与先前 original actual tail calculation exact 一致。No raw trajectory touched. R5+ pure b 的3b可能进入物理截断，不能沿用该两-ray proof，需要新的 visible quartic minimizer。

## 3. 真实 B 静态 law 的 finite identifiability 与严格限制
若在同一 R=3 或4、同一 u>0 与相机 B 的两个数学模型仅改变 (λ,J,r,H)，并假定 σ-noise 与 K 固定，则若 Δλ 或 ΔJ 非零，上述 exact two Hessian matrix rank2 ⇒ χ3_B 不同 ⇒ B latent marginal 真实不相等。Uniform mass/field 任意较低次补偿不能改变这个 leading distinction。因为原 Gaussian detector convolution 的 Fourier factor strictly nonzero，**原 noisy B single-frame law 也不同**，存在有界 smooth observable separating the two laws。两个静态高阶物理方向已在原可见相机、实际非 Gaussian quartic model（有限盒）而非仅 full-state hidden probes 中可辨识。尤其某个非零 pure J 的可见静态影响，不可能对任何 λ 与 r/H 补偿完全消失于整个 B single-frame law。

这不是实际局部 susceptibility 普通响应矩阵 rank 的证明（finite nonidentity does not imply derivative nonzero in arbitrary norm），也不量化典型场或五帧 KL 的概率大小；tail witness 可极罕见，其常数未统一到跨尺度。没有由此推出 pure J² 在 A 主导或目标 exponent 错误。相反，证明 J 的独立静态污染是 actual geometry 下需要真实校准的物理方向，不能仅凭“纯 odd irreversibility”命名将它从全部 B 静态 sector 删去。要达到临界 p_R 仍须给 typical relative score 或 tail-weighted overlap 的 uniform rate、实际 A 条件有号 flux、实际固定 .004 帧距。Gate D 未过，未新增积分。
