# 物理 spin–energy 匹配是否足以控制真实 A 完整电影混合项？

范围：不新增物理采样、确认或改原冻结 camera。实际相互作用命题为 operator criterion；显式反例为同一 engineering Gaussian Galerkin、原 A/B camera 及物理形状的 Gaussian Hodge J current 的数学 tangent，不是实际固定 g、u>0 M1 的反例或 Gate D 结果。

## 1. 有物理意义且去零模平移的 p 规范

以实际偶被动 μ 为 reference，固定原非零 spin Fourier X_k，定义物理 mass source M_f=½∫ fφ²（真实能量 operator 需 renormalized source matching，不能预先等同 bare φ²）。中心化 genuine observable
 E_{−k}(ε)=½(φ²)_{−k}−⟨X0⟩_ε X_{−k}, k≠0.
translation invariance 使非零 mode means=0。令 F_k^0=Re[X_k ½(φ²)_{−k}], s_k=Eμ|X_k|², F_k=F_k^0−s_k X0。对真实物理 stationary odd score χ1，中心化 spin–energy overlap 一阶精确为
 d_ε Re Cov(X_k,E_{−k}(ε))|0=〈χ1,F_k〉.
在真实被动 μ 的 Gibbs IBP 下，〈∂0U,F_k〉=Eμ∂0F_k=Eμ|X_k|²−s_k=0。故物理 p 诊断可取
 p_stat=〈χ1,F_k〉/v_E, v_E=Eμ|E_k(0)|²>0,
或为尺度一致使用 dimensionless cross-correlation p_corr=〈χ1,F_k〉/(sqrt(s_k v_E))。二者均为**物理扰动的** observable response，纯 constant-shift gauge 零。一般 nonlinear coordinate change 时需将物理 X_k,E_k 和 mass source 同时正确拉回，完整 observable derivative 加上 reference score；pure coordinate Ward 仍严格零。若只用 χ1 而不变该物理 observable，p_stat 将成为 coordinate-dependent 假诊断。

真正 RG p 的规范需要固定 renormalized energy operator [E] 作为质量 modulation 的物理导数，在 spin 与 energy sectors 分别控制 operator normalization、其它 operator mixing 与 counterterm，尤其硬 Fourier cutoff boundary term（root Gaussian energy matching 已识别）。归一 Hodge p_stat 即使非零，也可能由 J accompanying reversible field 或其它 nuisance 产生，不能自动成为 p eigencoupling。

## 2. 真实相互作用下 exact p-normalized Hodge factorization shortcut 的条件

固定真实 passive μ 的 A0=−L0，J unit current V (δμV=0)。在 additive Hodge family L_{j,p}=L0+jV·∇+p∇χ·∇、同一 frozen physical camera 下，真实 mixed score 线性于 χ：
 T_{J,R}χ=E0[(I−Π_E){M_J(χ(X0)+χ(XT)−∫L0χ ds)}|Y_A],
 M_J=(1/√2)∫V·dW.
Π_E endpoint additive space projection 真正消除 unknown stationary cross coefficient。将唯一 score p(χ)=〈χ,F_k〉/v_E 规范为 dirichlet dual，若 F_k centered odd、A0^{-1}有相应域，令
 e_R = v_E A0^-1 F_k/〈F_k,A0^-1 F_k〉,  p(e_R)=1.
于是 exact ψ=χ−p(χ)e_R 与 e_R Dirichlet-orthogonal，因为〈∇e_R,∇ψ〉∝〈F_k,ψ〉=0。真实 A score 的恒等分解
 S_A,jp = p(χ) T_J e_R + T_J ψ.
This is no approximation. First lower 需要 actual signed observable witness或 score norm，全 residual 第二项必须实际付款；若 p derivative 同时含 mobility/noise/readout，需将 §2 扩展为先前 finite-lag transition-score tangent 2-jet operator，而非强行压缩成单 χ。

有可执行的 finite-R a priori remainder 界。Itô 给 M_J 的四阶矩微分，Cauchy 得 ||∫_0^T v_s dW_s||_4 ≤sqrt(3T)||v||_{L4(μ)}（stationary，stop/localize，再取极限）。又 χ0+χT−∫Lχ=2χ0+sqrt2∫∇χ dW。所以
 ||T_J ψ||_2 ≤ sqrt(3T/2)||V||_4 [2||ψ||_4+sqrt(6T)||∇ψ||_4].
这是 actual true passive 的严格 bound，不假定 Gaussian。当前 χ Hodge gradient L² bound 不能单独支付 L4，故尚未闭合。也可用真实 signed conditional endpoint dual witness 直接付而避免 crude global norm。若持有真实 K_A static instantaneous identity 〈χ,V·W_s〉，在此静态点 projection 可直接以 odd function V·W_s 对 physically normalized F_k 作 true Gibbs Gram orthogonal decomposition；但不能据此抄到 finite .004 full movie。

代数上，若企图对所有 conservative tangents 建立 exact factor T_Jχ=p(χ)u，必要充分是 ker p ⊂ ker T_J（on declared quotient），且选 e gives u=T_J e。若只要求 ||T_Jχ||≥c|p(χ)|, c>0，则必须 ker T_J ⊂ ker p，还需 quantitative uniform quotient norm bound。下文反例否定后一条的普遍性。

更一般以真实 physical tangent 2-jet η 作为输入，列出 observable calibrators C_R=(centered spin–energy, physical mass modulation derivative, B skew J, mobility-related physical response, other nuisance controls)。需要在 modulo detector-covariant pure coordinate commutators/constant translation 的商空间中，证明真实 RG eigen-directions 被这些 C_R **区分且 uniform well-conditioned**，同时实际 g line 的各方向 amplitude 非零及其 scale exponents。若目标是原实际 full movie witness F_A，可以构造有界 calibrator adjoint：T_J^* F_A 在物理 tangent Hilbert space 的投影到 span(C_R^*)，orthogonal tail norm。只有 adjoint 落入该 span 才 exact factor；否则 tail 和 nuisance 需 signed price. Pure coordinate 2-jet null 是强制 fixture：漏 mixed generator commutator 即不满足该结构。

## 3. Same-camera finite Galerkin counterexample：energy proxy 非零但完整 Jp score 恒零

采用 actual engineering Gaussian reference m=2.9078145815721927，K=9|k|²、实际截断 R=3,4,5、原三复 mode A/B、独立原 Gaussian detector（任意实际 gain/variance）。J 为 root 物理活动形状的 Gaussian solenoidal current：单位 coefficient bar(a)−a_i on neutral triad, Wick-normal-order quadratic, δμV=0。A 只有 planar mode (1,0,0),(1,1,0),(1,2,0)，B 另有闭合三角 (1,0,0),(1,1,0),(−2,−1,0)。取数学 reversible tangent potential
 χ=Re[:X_k X_p X_q:], k=(1,0,0), p=(0,0,2), q=(−1,0,−2).
三腿 distinct nonzero, none antipodal, total charge0，只有一个 A-visible leg；all R≥3 available。χ translation invariant and reflection even, odd under field flip×πe_x shift fixing A. Pure p reversible; p conservative gradient is deliberately not claimed to be actual physical g trajectory. Gaussian cubic tilt may not define globally normalizable finite p, so interpret as rigorously defined weak tangent/Poisson score or stabilize with −(j²+p²)C||X||²X and take weak derivative at0, which changes no jp. Smooth bounded characteristics and Gaussian finite moments give the weak mixed Duhamel/endpoint-polynomial identity; no claim about unregularized finite-p law.

Physical centered energy proxy for spin k has exactly the chosen triad term X_p X_q in E_-k (two ordered terms with ½), no zero-mode shift overlap because χ independent X0. Gaussian Wick orthogonality gives
 〈χ,F_k〉=Eχ²=s_k s_p s_q/2 = 2.252655309776094e−5>0.
V_E exact finite-cutoff sum gives p_stat per unit potential tangent:
 R3 3.2809531550102145e−4
 R4 3.012113898024826e−4
 R5 2.8460227717765643e−4.
Variance sum converges in 3D since a_p^-1 a_q^-1∼|p|^-4, so normalized proxy also has positive nonzero limit. B actual Gaussian J high leg coefficient bar(a)−a_(−2,−1,0)=−12.303641576293051, strictly nonzero, implying standard B finite-gap true Gaussian directional triad (first-order) nonzero.

But full original A mixed score T_J χ =0 for all h>0, any finite frame schedule, after independent Gaussian noise:

Under reference OU real stationary Gaussian path including independent driving W and readout, Fourier modes are independent except exact conjugates. Their linear history labels carry opposite-momentum Wick pairing. M_J=(1/√2)∫V·dW is homogeneous third Wiener chaos: V normal-ordered quadratic adapted, dW Itô integral increases chaos by1; every word has neutral sum of mode charges. χ(X0)+χ(XT)−∫Lχ is pure third chaos with fixed triad labels ±(k,p,q), because diagonal OU action on this Wick triad is scalar −(a_k+a_p+a_q). In product of third-chaos scores, conditional expectation to original A movie can only retain Wick components with all labels in A. Two nonplanar hidden legs p,q of χ must therefore contract across with M_J (no self contractions within either Wick chaos). At least two cross contractions leave at most two external legs. If exactly two, current neutral word must include −p and −q, so remaining J leg is −k; visible remaining pair is k,−k. Three contractions leave constant. Exact discrete label enumeration (generously allows every neutral current monomial even if coefficient0) for R3/4/5 with 7009/31129/124015 ordered current words each gives degree6=0, degree4=0, degree2=12, degree0=12 allowed contractions.

The endpoint projection Π_E does not introduce new observed chaos degrees or remove hidden labels from a Wick component. Reason: endpoint Gaussian linear spans decompose by mutually independent physical Fourier pairs; endpoint-fct spaces are direct orthogonal sums over Wiener chaos degree and mode occupation numbers, and their sum/closure preserves that decomposition. Conditional to original A plus independent detector noise then all hidden occupations vanish. Thus full observed mixed score is in degree≤2 (and only same-mode conjugate quadratic).

Translation invariance forces nonzero mean and cross-mode covariance (nonconjugate) to vanish. Inversion symmetry φ(x)→φ(−x) is preserved by J and Re neutral potential, and by same circular independent detector noise; each scalar complex mode stationary auto-cov is real under inversion and C(−t)=conj C(t) by stationarity. Hence all degree≤2 observed expectations are unchanged under reversal at all parameters, so their mixed signed coefficient is exactly0. Reversal-odd projected score orthogonal to the entire degree≤2 subspace yet lying within it, therefore T_J χ=0. This proof includes whole movie, not just any single quartic witness, and does not care about actual h/gains/noise (positive). It is precise weak Gaussian derivative counterexample, not statement of true interacting full law: interacting μ may mix hidden-mode occupations, so beyond reference OU requires actual estimate.

Consequence: nonzero physically centered spin–energy p overlap, even uniform as R increases, does **not imply** nonzero original A Jp movie coefficient, while B nonzero J can coexist. Thus no universal lower inequality of actual A mixed score solely by p_stat and nonzero J based on this structure. It does not disprove actual specific full physical g's p matching, which may choose a favorable direction.

## 4. Camera-compatible energy subspace and actual constructive next step

Root's genuine Gaussian g closure static K2=f=X_aX_c,h=X_-b² splits into four planar χ triad channels:
 ((−1,−1,0),(0,1,0),(1,0,0)) +1.3118966e−6;
 ((−2,−2,0),(1,0,0),(1,2,0)) +2.70418e−7;
 ((−1,−1,0),(0,−1,0),(1,2,0)) −1.70003e−7;
 ((−1,−1,0),(−1,−1,0),(2,2,0)) −3.23224e−8.
Each has two visible legs; in Gaussian mixed connected four-point response two cubic vertices share only one internal leg. This is why high triad energy p overlap can be large in directions invisible to A, and why the full physical p_stat sum is not enough even within Gaussian algebra. A camera-compatible p diagnostic could project physical spin–energy response onto finite cubic channel basis and jointly use signed A time-dependent operators. But selecting arbitrary channels after looking at interacting outcomes is not allowed; choose by frozen camera geometry/source-independent operator algebra and then verify all. Such projection is a mathematical transfer diagnostic, never by itself a universal RG [E] definition.

At actual interacting passive μ, Cameron–Martin Fourier independence is gone, so this finite Gaussian channel support is not a strict cutoff on true mixed score. Useful construction: define true Gram matrix of candidate energy-spin observables (mass-operator definition, center shift, normalized), and actual Duhamel mixed responses to their Riesz representatives; project full physical stationary χ1 onto this true subspace using actual Poisson and exact signed moments, then bound complement in weighted L4 or dual score. Use both static projection and full five-frame (distinct actual lag) directly; do not replace dynamic coefficients with Gaussian/static. This identifies the actual useful mixing fraction rather than reporting a scalar overlap.

Sufficient conditions for target θ_A−θ_B=2(Δ_E−Δ_σ) at fixed physical drive:
1) physical tangent 2-jet matched to RG operator fields on coordinate quotient; actual nonzero p_R amplitude with ω_p=Δ_E−Δ_σ and J_R with its actual scaling; no hidden gauge or larger nuisance contamination.
2) along physical line, actual normalized full A mixed score =J_R p_R u_R+o(J_R p_R), with ||u_R|| bounded away from0 and∞; B=J_R v_R+o(J_R) similarly. This requires e transfer and residual inequalities in §2 or explicit true operator Gram and full projection. Static p_stat scaling alone neither necessary nor sufficient without actual matching.
3) actual relative lag δ_R =engineering h κ²/τ_phys,R must tend to positive fixed macro gap with true stationary dynamic scale, OR prove same nonzero small-lag leading order for both plus uniform temporal remainder. If h relative shrinks with z>2, unequal q_A,q_B add 2(q_A−q_B)(z−2). Fixed detector SNR/normalized energy amplitude also need true convergence.
4) true stationary relative forward/reverse densities admit scale-uniform L²/KL quadratic expansion and tails; all direct mixed insertions, mobility, J²/JM/Jc, finite physical g and nonlocal memory terms small relative to leading. Only under all terms can original θ difference follow; if any fails potential extra critical exponent or even disappearance of A signal remains undecided.

No physical sample, no new camera, no Gate D claim. The mathematical counterexample narrows next scientific target to actual physical dynamical channel projection rather than static scalar matching.
