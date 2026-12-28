# 真 active φ⁴ 生成元的统一径向指数尾、白化相机 exact 条件刚度及明确障碍

原 fixed physical active Galerkin 模型，u_R=R/3, g_R²=3/(2500R), K_p=9|p|²，D=1。使用已有有界物理参数包 |r_R|/R²≤.17, |H_R|/R^(5/2)≤.15（未来 scale calibration 须保持，不能把 R3–5 数值自动外推为临界匹配）。仅真实生成元推导和有理数代数/格点计数，无新物理样本、无确认集。**所得真 uniform radial tail 强于已有所有固定阶矩；不等同相机低模的所需 uniform tail。**

## 1. 径向 exact stationary exponential tail

Z=||X||², Q=∫φ⁴≥Z². 已有实际径向 drift：
 L Z ≤2N−2c u_R Z²+2|r_R| Z+2|H_R|√Z, c=1/6−81/10000=4757/30000.
(∇Z)^2=4Z. 对真 stationary smooth positive density 的 Z-marginal p_Z>0，测试任意 f(Z) 给 exact
 ∫p_Z [b_R(Z) f′+4Z f″]=0, b_R=E[LZ|Z].
故零径向 stationary probability flux (4Z p_Z)′=b_R p_Z（finite R, Z=0 natural boundary；p_Z~const Z^{N/2−1}, b_R→2N，消去常流常数；也可由积分 cutoff 与已证尾矩）。
于是 ∂_Z log p_Z=(b_R−4)/(4Z). 写 z=Z/R, p_R(z)=R p_Z(Rz)，得真不等式：
 ∂_z log p_R(z) ≤ R³[N/(2R³ z)−c z/6+c_r/2+c_H/(2√z)]−1/z.

格点数进一步严格 N/R³<5 (R≥3)：R3–19 exact sphere integer count checked；R≥20 lattice cube volume bound 4π/3(1+√3/(2R))³ ≤51232093/10752000<5，用有理上界 π<22/7, √3<7/4。
在 z≥19，2.5/z+.085+.075/√z≤c z/12（z=19 以 √19>4 的有理比较 3577/15200<90383/360000，此后左降右增）。故 ∂z log p_R≤−(c/12)R³ z. 由于 p_R 在 [19,20] 递减且总质量1，p_R(20)≤1。积分:
 **p_R(z) ≤ exp[−γ R³(z²−400)], z≥20, γ=c/24=4757/720000.**

这是 actual interacting active stationary density 的归一径向指数尾，不是 Gaussian/Wick 近似。得所有 κ≥0 fixed
 E exp(κ Z/R) ≤ e^{20κ}[1+∫₀∞ exp(κ t−γ 27 t²)dt] <Cκ uniformly R≥3.
更强，对 0≤γ′<γ，
 **E exp[γ′ R³((Z/R)²−400)_+] ≤ 1+[40(γ−γ′) R³]^{-1}.**
此高精度径向 tail 可用于真实 weighted energy truncation，未给 low-frequency stiffness。

## 2. 白化相机的实际规模：径向上界不足以 squeeze exponent

原 nonzero Fourier camera real pair x_k=(√2 Re X_k,√2 Im X_k) orthonormal. 旧冻结 engineering detector pair variance per coordinate n_k (9,18,45)=(.000747661916,.000438391614,.000223658746), 对应 standardized gain S_k 与 detector whitening 精确相消：白化 latent pair x_k/√n_k。故三个 camera pairs 白化幅度 squared ≤Z/n_min。若 future matched SNR 有 R-dependent n_min,R，径向定理只能给
 log E exp(κ |whitened camera|²) ≤20κ R/n_min,R + log[1+(40γ R³−κ R/n_min,R)^−1]
when denominator positive (其余由 Gaussian tail integral给有限界)。原旧 engineering 数值下 linear coefficient 20/n_min≈89421.9447，远非 subpower。此 route 若想单独给 log moment=o(log R)，需 R/n_min,R=o(log R)，即 detector variance 超乎 R/log R growing；这不是既有 critical observation normalization，不能偷偷放大噪声或改相机。

在固定物理 UV 的 Ising matching，engineering low-mode field scale canonical R^(1/2)×physical Fourier; 若真 Δσ=(1+η)/2，low engineering variance expected R^−η（该 scaling 本身仍需证）。Matched SNR 使 n_R 同阶 low covariance，而不是 O(R)。因此真径向 exponential tail 即使以 speed R³ 极强，仍只控制全场 UV energy O(R)，不可冒充 low camera exp tail。

## 3. 真 camera conditional stiffness：不是一般条件猜想，而是实际生成元 exact marginal identity

固定 k≠0，translation symmetry of homogeneous generator & unique stationary law implies x_k planar rotation invariant. Set y=|x_k|². Let Q_k real-pair Fourier projection of P_R φ³, B_k real-pair active quadratic (uniform H 不作用 nonzero k).
 Ly=4−2(K_k+r)y−(u/3)x_k·Q_k+2 x_k·B_k, |∇y|²=4y.
Stationary y-marginal p_k(y)>0, d=2 angular dimension gives exact zero flux as above:
 **∂_y log p_k(y)=−F_R,k(y)/2,**
 F_R,k(y)=K_k+r_R+(u_R/(6y)) E[x_k·Q_k|y]−(1/y) E[x_k·B_k|y].
No unknown score; y-dependent conditional actual drift only. In particular ∫ y F(y) p_k(y) dy=2. Exponential test f=e^{λ y} (fixed finite R, quartic tail pays localization) exact
 ∫ e^{λ y}[2− y(F(y)−4λ)] p_k(y)dy=0.
If one wants whitened moment at every κ, λ=κ/n_k,R. To guarantee uniform tails via this exact formula, need uniform integrated conditional F in units of n_R: write v=y/n_R, ∂_v log p_v=−(n_R/2)F_R(n_R v). A uniform superlinear-in-v accumulated stiffness (not just F at typical y) is the direct physical target. At critical r_R~O(R²), u_R~O(R), conditional cubic ratio must compensate divergent r/u plus active row. Exact variance identity constrains y-weighted average only; cannot extrapolate to all exponential tails. **Mass calibration and ξ/L alone do not give these conditional stiffness bounds.**

## 4. Camera-only deterministic Lyapunov impossible: exact hidden field fixture

This obstruction is algebraically within the actual generator, not a simulated counterexample to true stationary tails. Fix k, take R≥3|k|, real symmetric Fourier coefficients X_±k=a>0 fixed, X_±2k=t, X_±3k=−t, all other modes zero. For a=1 exact ordered Fourier contraction:
 (P_R φ³)_k = 3a³+3a²c+6ab²+6ac²+3b²c =3−3t+12t²−3t³ (b=t,c=−t).
 β_k =g_R K_k (4t−12t²).
At fixed camera y=2, t→∞, quartic row is **outward** of order +u_R t³, active quadratic lower order; Ly→+∞. So no deterministic camera-only Lyapunov drift bound can eliminate hidden modes uniformly even though whole drift radially dissipative. Every increasing exp(λ y) has L f(y)→+∞ at this same fixed y. This refutes a direct per-mode radial dissipativity shortcut, not actual conditional cancellation under ρ. For typical high conditional state, nonlinear terms may be centered and counterterm matching may restore restoring stiffness; must prove them.

General decomposition for complex a=X_k, ψ excluding ±k:
 (φ³)_k=3|a|² a +3 ā² ψ_{3k}+3 a(ψ²)_0+3 ā(ψ²)_{2k}+(ψ³)_k.
The two terms involving ψ² after multiplying ā have nonnegative combined real part since |(ψ²)_{2k}|≤(ψ²)_0, but its conditional angular concentration matters; self term alone does not cancel negative r. The remaining hidden cubic and third harmonic are precisely sign-indefinite. β_k=g_R[(|∇ψ|²)_k+4K_k ā ψ_{2k}], with last term low harmonic but first genuine high gradient pair. Their actual conditional expectations under stationary ρ, not full Gaussian averages, are required for normalized stiffness. All these equations use exact sharp physical Galerkin projector.

## 5. Conclusion and next rigorous price

We have proven actual uniform high-amplitude **radial** exponential tail with explicit R³ speed, and exact camera radial marginal condition + pointwise hidden obstruction. It remains open to show low nonzero camera whitened all-fixed-κ exp moments with subpower constants; existing broad physical parameter scale bound, moment identities or fixed-R quartic barrier are insufficient. Need genuine renormalized conditional high-energy/cubic+active signed response or an actual nonreversible infrared concentration theorem. We do not replace detector noise, claim bare Gaussian mass controls true critical law, or infer Gate D/exponent. No physical acquisition.
