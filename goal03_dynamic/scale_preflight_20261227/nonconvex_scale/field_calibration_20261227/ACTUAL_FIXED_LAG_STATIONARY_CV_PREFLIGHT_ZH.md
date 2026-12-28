# 原 .004 典型场有号信号的双重数学 control variates（仅可行性，不授权采集）
用户明确要求典型场、固定原帧距的 actual two-sided KL，不靠远尾非零。当前直接增加物理路径的 bounded-witness power preflight 极大，本页根据已冻结 A/B detector-averaged gated pair f,g 提出**不改变目标 movie statistic**的 unbiased mathematical integration estimator；现只在已获许可的旧无序 roots、显式 Gaussian reference 上做数学 variance diagnostics，没有任何新真实 trajectory，不开启确认。

真实 P_h, L; 选任意同物理坐标的 reversible mathematical reference Q_h,L0（例如既有 OU；不当真实），真实 defect R_op=(L−L0)=(b−b0)·∇。固定原 h=.004，pair skew D=Eρ[f P_h g−g P_h f]。
1. true Duhamel:
 D = Eρ A + ∫₀^h Eρ[f(X0)(R_op Q_(h−s) g)(X_s)−g(X0)(R_op Q_(h−s) f)(X_s)]ds,
 A=f Q_h g−g Q_h f.
2. Since Q reversible under ν, Eν A=0. Reference Poisson ψ=∫₀∞ Q_t A dt, −L0 ψ=A. Actual stationary equation Eρ Lψ=0 (true finite-R polynomial tails pay), hence **Eρ A=Eρ R_op ψ**, no true score or dynamic approximation.
3. Suppose independently authorized actual stationary X0 and actual X_S at uniform independent S∈[0,h] were available (NOT currently newly purchased). Then
 **Z_cv= R_op ψ(X0)+h[f(X0) (R_op Q_(h−S)g)(X_S)−g(X0)(R_op Q_(h−S)f)(X_S)]**
 has E Z_cv=D exactly. Reference only in control functions. Original pair witness for full five frames uses F_01 and F_34 reversal-odd average and actual stationarity; one pair's expectation is equal, no extra camera measurement. X_S is mathematical integration state in proposed estimator, not a new physical observer accessible to A/B. Actual numerical discretization/stationarity bias and uncertainty need separate payment.

## Explicit mathematical ψ truncation and unbiased quadrature
For diagonal stable OU camera modes (min retained observed rate λ>0), smooth bounded A has gradient bound
 ||∇Q_t A||_∞ ≤ e^(−λ t)||∇A||_∞.
Therefore truncated ∇ψ beyond T_ref has norm≤||∇A||∞ e^(−λ T_ref)/λ; multiplying known true E||b−b0|| bounds population error. Alternatively mathematical V∼Exp(λ) gives unbiased gradient estimate `e^(λV)∇Q_V A/λ`, bounded uniformly by ||∇A||∞/λ. This uses only mathematical reference randomization; many calculations can be done per actual initial state without buying new physics. No numerical quadrature tolerance may be treated as true stationary error.

## Rigorous trimming/bias ledger for an eventual independent experiment
Since f,g bounded smooth and Q gradient contractive, Z_cv polynomial envelope C(1+||X0||³+||X_S||³) (real polynomial b−b0, ψ derivative bound). For actual latent gate on **those evaluated states** G={Z0/R≤a,Z_S/R≤a}, clipped estimator Z_cv·1_G has explicit bounded range. It may be used with independently preregistered probability intervals; whole-trajectory true radial P(exceedance) upper already available as conservative cap. Trimming bias must price estimator envelope, not original bounded test leakage:
 E[(1+Z_i^(3/2))1_(G^c)]≤[1+(aR)^(3/2)]ε_U+R^(3/2)E[(z_i^(3/2)−a^(3/2))_+].
Last term controlled by exact true stationary density tail in polynomial×exp integral; no square-root ε loss. This does not certify finite-step sampler, independence, or true variance. Old unordered frames can diagnose static term variance but not certify new actual path response; reference OU variance is only power planning.

This route may save substantial simulation cost versus direct pair observation, but only if static-centering residual and actual conditional trajectory defect variance are genuinely small. User has NOT approved new physical acquisitions for this proposal. No change to original .004 gate, no dynamic sampling or confirmed KL.
