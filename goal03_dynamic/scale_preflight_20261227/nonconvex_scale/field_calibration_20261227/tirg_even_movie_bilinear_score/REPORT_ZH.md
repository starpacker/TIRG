# 真相互作用被动基点：even movie 的 J² 与 Jp 完全同一 bilinear conditional-score kernel

数学-only，任意 real finite Galerkin passive Gibbs μ (真实 u>0，若非凸仍 finite-R quartic confinement)，diffusion D, backward L=DΔ+b0·∇ reversible。参数 B 是独立 drift source（可取 actual J venture 与物理 gradient probe 等）。使用已存在 finite-R density/semigroup response differentiability，必要时局部化/保守梯度稳定化；不假设 physical fixed-drive Taylor uniform critical。Y 为 field sign inversion invariant 的观测（例如 b,c 整段功率、对观测噪声的对称变换），不是原所有复相机 Y 自动 even。其 time reversal involution保留，detector 独立 reversal-equivariant。

## 1. 真 full path score 的 exact even/odd factor

真实 stationary density expansion
    log(ρ_ε/μ)=ε s+ε² w+o(ε²),
with s centered. True Ls=div_μ B; write j=B−D∇s, div_μ j=0. Stationarity at second order gives exact
    L w = j·∇s
(constant irrelevant). Proof density coeff t=w+s²/2, Lt=div_μ(sB); subtract L(s²/2)=sLs+D|∇s|².

Girsanov RN w.r.t passive stationary path (noise 2D, linear drift perturbation εB) has log expansion ε H+ε² K. Under time reversal:
    H_e=(s(X0)+s(XT))/2−½∫₀ᵀ Ls(X_t)dt,
    H_o=(1/(2D)) ∫₀ᵀ j(X_t)∘dX_t,
    K_o=(w(X0)−w(XT))/2.
Indeed Stratonovich conversion subtracts ½∫div_μB; gradient D∇s integral cancels antisymmetric endpoint. The quadratic drift action ∫|B|²/(4D) is time-even. Additional order-ε² reversible gradient drift would give zero odd score. When μ even under X→−X and source B is quadratic/constant odd-parameter tangent, s,H are odd under field sign; j is even vector field, Stratonovich j·dX odd.

Forward and reverse density half difference at even observed Y therefore has no ε first order. At second order (DQM/to appropriate L² if using KL, or weak expectation for bounded test) exact

    d_Y = (p_+−p_-)/(p_++p_-)
        = ε² 𝓑_Y(j,s)+o(ε²),

    𝓑_Y(j,s)=E_0[ H_e(s) H_o(j)
                   +½{w(j,s)(X0)−w(j,s)(XT)} | Y ],
    L w(j,s)=j·∇s.

This formula includes true stationary boundary; dropping it misprices fixed lag. Both pieces bilinear in j and s, not an independent square of irreversible current. If the second-order DQM with appropriate density integrability is paid, leading even-observation KL=2ε⁴ E_0[𝓑_Y²]+o(ε⁴). Do not infer that KL expansion solely from a weak polynomial moment.

For source B=J B_J+p B_p, where B_p=D∇s_p is true potential-gradient perturbation (coefficient normalization fixed), j=J j_J, s=J s_J+p s_p exactly first derivative. Hence even movie second-order signed density coefficient

    J² 𝓑_Y(j_J,s_J) + Jp 𝓑_Y(j_J,s_p).

This is a precise actual tensor for asking whether J² competitor has smaller scale than physical Jp. It does NOT say scalar s_J equals independently measured p response; actual decomposition and projected bilinear norm require proof. Prior pure J static match counterexample directly implies the first term can be nonzero.

## 2. Exact passive path-energy prices (no high time derivatives)

Dynkin identity H_e=s(X0)+½M_s, M_s forward martingale, E s0 M_s=0. Thus
    ||H_e||₂²=||s||²+(DT/2) E|∇s|².
div_μ j=0 implies Stratonovich integral j·dX has zero dt drift under passive path, hence
    ||H_o||₂²=(T/(2D)) E|j|².
w Poisson energy under solenoidal j: D||∇w||₂≤||j s||₂, because j·∇s=div_μ(js). Stationary reversible increment
    E(w_T−w_0)²≤2DT ||∇w||²
via spectral λ bound 1−e^−Tλ≤Tλ. Therefore for bounded field-even time-odd observed test A(Y),

    |E_0[A 𝓑_Y(j,s)]|
     ≤||A||∞ [ sqrt((||s||²+DT/2||∇s||²)·(T/(2D)||j||²))
                 +sqrt(T/(2D))||j s||₂ ].

This rigorous energy fee avoids high derivatives (no claim sufficiently small); only actual reachable signed pairing and conditional cancellation can improve. Can decompose s_J into independently physical calibrated response plus residual and apply exact linearity; e.g. generated local cubic Ward relates its true gradient probe to actual field/mass law response. Need bound residual in this specific bilinear observable seminorm, not just static SH or global variance.

Full original complex cameras may have first-order odd phase channels; this theorem applies to neutral even powers / even observation subspace only. Original actual fixed nonzero drive requires coefficient control beyond perturbative Taylor, and critical p_R/J_R scale remains unresolved. No physical sampling/confirmation, Gate D NOT PASS.
