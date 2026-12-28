# Exact A sign symmetry 的 Hellinger second-order route 与 KL tail

延续 tirg_camera_parity_fallback/REPORT_ZH.md。**不替代用户冻结的更强 Jp selection Gate D**，而给较弱「A/B ratio 额外 suppression」的精确可检验充分条件。数学-only；原 h=.004、原相机/field protocol不改。

令 θ 是 actual physical odd source family（J,p,H 等），沿 parity-preserving r even/static calibration path。A 全 movie law 因半周期 translation exact (P_A(θ)=P_A(-θ))。考察沿固定 direction scalar parameter t 从0到 actual small renormalized θ_R（原 fixed physical drive 是否可如此 uniform express 是待证），p_t observed A density, q_t=p_t∘time-reversal, u_t=√p_t. If u_t twice differentiable in L² and u′0=0, base reversible gives u0=√q0. Hence exact integral Taylor:

    H_A=||√p_t−√q_t||₂ ≤ 2 ∫₀^|t| (|t|−s) ||u″_s||₂ ds.

No first-order term, no Gaussian replacement. Path score S_t, second log derivative K_t on true parameter family, observed score T_t=E[S_t|Y], observed ∂T_t=E[K_t|Y]+Var(S_t|Y) where conditional under true law. Then

    u″_t = ½ u_t [∂T_t+½ T_t²],
    ||u″_t||₂ ≤ ½ ||E[K_t|Y]+Var(S_t|Y)||_{L²(p_t)}
                +¼ ||T_t||₄².

The *projected* score and variance are what matter; whole path E||S||⁴ may diverge extensively, so replacing them with full-path bound can destroy physically useful scaling. Need exact physical source calibration (if θ includes field/mass) and true fixed h detector.

## Hellinger to actual observed reversal KL

Let m=(p+q)/2, d=(p−q)/(p+q). By symmetry under reversal, I=D(p||q)=2 E_m[d atanh d]. H²=2E_m[1−sqrt(1−d²)], so E d²≤H²≤2E d² (no ratio lower). Divide into |d|≤1/2 and >1/2. First part I≤C H². Second part with ℓ=log(p/q), Hölder p0>1:

    |E_m[d ℓ 1_{|d|>1/2}]|
      ≤ ||ℓ||_{L^{p0}(m)} [4 H²]^(1−1/p0).

Therefore if actual all fixed p0 log-ratio moments are subpower and H² decays with a finite power, choose p0 large fixed for any requested small exponent loss, or slow diagonal p0(ξ) when uniform fixed-order conditions hold, to retain exponent up to ξ^{o(1)}. No Gaussian density lower globally assumed. Conversely KL tail condition is a real additional requirement, not implied by parity alone.

## Independent B lower and ratio

If true B has bounded fixed physical odd witness O with |E_{P_B}O−E_{Q_B}O|≥ξ^−o(1)|J_R|, Pinsker gives I_B≥ ξ^−o(1) J_R²/(2||O||∞²). If actual A projected score-curvature uniformly ξ^{o(1)} in renormalized parameter neighborhood, likelihood tail above paid, and θ_R obeys ||θ_R||≤ξ^{o(1)} |J_R|, then H_A²≤ξ^{o(1)}J_R⁴ and I_A/I_B≤ξ^{o(1)}J_R² (positive suppression if J irrelevant with true positive exponent). This does NOT require vanishing pure J² common neutral channel; only parity removes all first order on A. But if original Gate D asks specifically additional p exponent/no stronger J², this weaker proof would not qualify.

None of actual uniform projected second-score, log-ratio moment, physical J_R scale or B lower across critical family is established by this note. Prior actual single R3 IA<IB and exact finite-R sign symmetry remain; no acceptance change/confirmation/new data.
