# Exact information RG 独立审计：真实 noisy camera 实现与原 R3 定向 loss 的可用证据

数学-only，审计 root `tirg_exact_information_rg/REPORT_ZH.md` 与 `OBSERVED_SOURCE_GRAM_FLOW_ZH.md`。actual 非Gaussian law，不把 comparison Gaussian 当动力学，不改原传感器/确认/协议。以下给一个实际 R3 directional identity，仍非独立 weak J²/Jp Gram 或临界指数。

## 1. Covariance split 与 moving base 的数学检查

对 actual likelihood w±，reference γ_C，C_H′=Q≥0，C_L=C−C_H，w_t±=heat_{C_H}w±。确有 ∂w=(1/2)Q:∇²w，∂γ_L=−(1/2)Q:∇²γ_L。m=(w++w−)/2,d=(w+−w−)/(2m)，比值微分 gives ∂d=(1/2)Q:∇²d+Q∇logm·∇d。对 
I_Ψ=E_{γ_L}mΨ(d)，积的 moving-base 与 heat terms IBP 得

    I′_Ψ=−½ E_{γ_L m} Ψ″(d)|∇d|_Q².

Reversal symmetry (C path commutes reversal) implies m even,d odd，D(P+||P−)=E_m[(1+d)log((1+d)/(1−d))]=2E_m[d atanh d]，odd log term integrates0。Ψ″=4/(1−d²)², so I′=−2 E_m|∇d|_Q²/(1−d²)². Factors/sign correct. Smooth positive truncation interior and limit as root indicates; finite KL/derivative domain needed, can always state discrete monotonicity without differentiability.

Same actual base w0, source heat ratios u_i=heat(w0 u_i0)/heat(w0), polarization Ψ(u)=u_i u_j yields G′_ij=−D_ij. α=G12/G22 derivative exactly −(D12−αD22)/G22; Schur residual R′=−D11+2αD12−α²D22. Correct. α projection only mathematical diagnostic; cannot fit p or infer normalized ratio from Loewner decrease.

For non-smooth/singular endpoints a useful exact counterpart: t2≥t1 Gaussian reference can couple Z_L(t1)=Z_L(t2)+η, independent reference η with covariance C_H(t2)−C_H(t1). Actual likelihood tilt gives nested Markov observation (same conditional channel to coarser Z for all labels). By conditional expectation tower,

    G(t1)−G(t2)=E_0[Cov(u(t1)|Z_L(t2))] PSD.

This is integrated directional dissipation (where differential flow justified), no derivative of actual latent density required. Analogous exact KL chain rule gives loss conditional relative entropy, not only contraction.

## 2. Exact raw noisy linear camera realization, powers need separate pushforward

Augment input U=(all fixed latent time frames, independent original detector noise N) with actual law P±⊗ν_N (detector covariance exactly original). Choose strictly positive reversal-invariant Gaussian comparison reference γ_C on this augmented vector (block diag convenient, matching detector noise exactly possible). Original raw noisy camera movie is Y=A U including original gains. Drop linearly redundant rows if any. Set endpoint C_L=C Aᵀ(ACAᵀ)^−1 A C, C_H=C−C_L. Gaussian decomposition U=Z_L+Z_H, Z_L=C Aᵀ(ACAᵀ)^−1Y, independent residual Z_H, A Z_H=0 and A Z_L=Y. **These algebraic identities hold under tilted true law as well**, so observing endpoint Z_L is exactly observing Y, no detector change or simulation. Covariance path linear scaling of C_H from0 to endpoint positive interior, PSD and reversal commutation (A intertwines original time reversal), so root flow realizes exactly original noisy linear camera. A common pair or removing one entire observed mode likewise via linear projection of Y. Gain whitening is invertible on retained coordinates, harmless.

Nonlinear readout S=|Y|², power pairs, or bins are not in general Gaussian linear covariance splitting. Must take further actual deterministic pushforward after linear camera, u_{i,S}=E[u_{i,Y}|S], Gram extra loss E Cov(u_Y|S), exact conditional KL chain. No claim same heat PDE for nonlinear S. For weak even J²,Jp sources, if starting from full raw complex movie with first-order sign-odd response, first take sign-symmetrized likelihood (field sign inversion and independent detector noise sign flip). Even-power observation law unchanged under this symmetrization. Then use actual even leading coefficients at passive base and linear covariance flow followed by power pushforward. Avoid applying quadratic-leading score identity to unsymmetrized raw movie blindly.

## 3. Actual four-label Gram and a concrete R3 directional loss from archived evidence

Original finite-drive sign/reversal ensemble M=(1/4)Σ_{σ=±,τ=±} P_{σ,τ}, where σ is drive sign, τ is arrow direction. Actual posterior labels at any movie Y:

    a=E_M[σ|Y], b=E_M[τ|Y], c=E_M[στ|Y],
    P(σ,τ|Y)=(1+σ a+τ b+στ c)/4.

These are finite-drive bounded sources; same conditional heat ratio and Gram flow under actual M. Under field inversion σ flips, reversal τ flips, labels are distinct characters; for cameras/equivariant Gaussian paths admitting these transformations, Gram and integrated dissipation cross terms zero by symmetry. For sign-even power observation a=c=0 exactly. Fixed σ=+ forward/reverse actual d_+=(b+c)/(1+a) where denominator positive (null events by limit), mixture law M(1+a), hence

    H_+=E_M[(b+c)²/(1+a)].

So fixed-drive H/KL certificate does not by itself split b,c nor independently defined analytic weak JJ/Jp sources. However prior **actual finite-drive label a** has protected nonzero evidence. Archived `recovery_archives/collab/TIRG_Phase03_mixing/r3/r3.md` under original R3 H=0, five frames h=.004, original detector, proves B's p_label²=E_M a_B² in

    [0.000086962963275196, 0.012138028340167896].

This is not physical RG mixing coordinate p_R; it is sign posterior norm. Original b=(−1,−1,0),a=(1,0,0), A c=(1,2,0), B d=(2,1,0). Translation by π along first axis flips a,b and A's c, but leaves B's d unchanged. Translation invariance of same actual path law, plus drive sign field inversion and independent circular detector, proves σ and στ posteriors exactly zero in common a,b raw noisy movie, and in full A raw movie. B's sign posterior nonzero by archived bound. Hence choose covariance coarse graining from B raw noisy movie to common a,b (remove d's entire masked movie direction, leave other detector channels unchanged). Discrete exact Gram identity gives

    integrated directional loss of G_{σσ} = G_{σσ}(B)−G_{σσ}(common)=p_label²(B)
       ∈ [0.000086962963275196, 0.012138028340167896].

Where differential justified, equals ∫ E|∇a_t|_Q² dt. This is strict positive actual direction-specific information loss from removing one mode's movie, not Gaussian reference dynamics. Also G_{στ,στ} at common/A zero, but B value not separately determined by these p_label bounds. Actual time arrow label b may remain on common pair. Fixed-drive KL differences therefore still do not determine relative weak J²/Jp loss; only this drive-sign label channel has rigorous directional evidence from archive.

## 4. Can archived conditional/latent grids pay weak source Gram?

Inspected archived R3/r3.md, base/density_history_filter/{joint,moments}.json, base/density_hist_scale/movie.json, joint/proof.md, rg/binning.md and rg/calibration.md. They certify actual fixed-drive finite moments/density-radius/history upper budgets, sign posterior lower/upper, projected latent signed current pairing fractions (73.81% full, D5 etc), and Gaussian calibration response. None supplies joint actual weak/passive independently calibrated JJ,Jp posterior functions or their same-base cross Gram. In particular 73.81% is a latent signed pairing projection transported to camera test, not E[u_JJ u_Jp]/norm and not weak-source residual fraction. Gaussian calibration moments cannot be substituted for actual weak source Gram. Old actual conditional KL bounds refer combined drive at one point, not separate Taylor coefficients.

Minimal useful future evidence (math-only possible in principle) for any finite common observed partition: for each bin C, m_C actual passive probability, v_i(C)=E_0[1_C u_{i,0}], both directions and their joint protected errors. Then G_bin=Σ_C v(C)v(C)^T/m_C exactly, ΔG for nested bins exactly conditional covariance; or for finite witness vector W with known same-base covariance H and both source witness moments M, G_obs ≽ M^T H^+ M. This gives direction-aware lower Gram (not full upper/relative ratio). Need complementary certified residual/upper norm and p_R normalization. Existing binning theorem can preserve exponent for bounded finite-drive label; weak scores unbounded require own tail/moment conditions. No claim old archives already cover this Gram. No new physics or Gate D PASS.

## 5. Four-label ANOVA 与条件 drive–time covariance 的真实证据限制

在同一四律混合 M，a=Eσ,b=Eτ,c=Eστ，驱动翻转的相机对合使 (a,b,c)↦(−a,b,−c)。因此固定正驱动方向后验二矩有两个完全相等的 ANOVA：

    H_+=E_M[(b+c)²/(1+a)]
        =E_M[(b²+c²−2abc)/(1−a²)]
        =E_M b² + E_M[(c−ab)²/(1−a²)]
        =E_M c² + E_M[(b−ac)²/(1−a²)].

实际 noisy density strictly positive ensures |a|<1 a.e.; generic singular endpoint by conditional-known label convention. c−ab=Cov(σ,τ|Y) exactly. First decomposition measures extra time information from knowing drive sign; second is old archived identity indexed by drive×time label. For fixed sign KL let πσ=(1+σa)/2, dσ=(b+σc)/(1+σa). By symmetry

    I_fixed=E_M Σσ πσ Ψ(dσ), I_mixed=E_M Ψ(b), Σσ πσ dσ=b.

Ψ″=4/(1−d²)²≥4 gives pointwise strong convex Jensen

    I_fixed−I_mixed ≥2 E_M[(c−ab)²/(1−a²)] ≥0.

For A (a=c=0), exact extra zero. B nonnegative extra, **not proved strictly positive by old bounds**. This concerns conditional drive-time interaction at actual fixed drive, not weak JJ/Jp directional Taylor Gram.

Archived `upstream/parity.md` does also certify c-label norm: E c_B²∈[2.57321489e−5,6.51243470e−5], H_B≤6.51243470e−5 (and same-window C5 c² lower 2.33216277e−5). This strengthens §3: removal of third B movie mode yields integrated c-label Gram loss with strict lower 2.57321489e−5 as well as a-label loss. But conditional covariance c−ab cannot be bounded below from c² and a² separately. Actual triad witness O_B has E_M c O_B≥1.1508098131e−5, E O_B²≤5.14672610694e−6, E O_B⁴≤3.583946066121e−9, archived `local/edges.md`. Using b²≤H_B and |a|≤1,

    |E ab O_B|≤(E a²)^{1/4} (E b²)^{1/2} (E O_B⁴)^{1/4}
              ≤~2.07e−5,

larger than witness signal. Thus simple signed covariance witness not yet protected. Need actual common-law product conditional label moments E[ab O] or mixed H_b upper strictly below H_fixed lower (or other joint constraints). Existing `local/edges.md` third-mode KL lower is fixed-drive time label, not mixed-over-drive I_mixed; cannot reinterpret.

Even stronger exact information-theoretic countermodel to inference from these scalar/witness bounds: abstract observation group of probability δ=.01, with four equiprobable combinations of signs in group, assign |a|=.9, |b|=.063, c=ab; outside group a=b=c=0. Label posterior probabilities (1+σa)(1+τb)/4 valid and conditional independence exact; sign/reversal transform group exactly as required. Then p_label²=.0081, c²=.0000321489, H_B=.00003969, all within protected R3 intervals. Choose time-odd sign-odd witness O_B=sign(c)*.0203 on group, zero elsewhere. Exact mean E cO=.0000115101 ≥ archived lower; E O²=.0000041209 ≤ upper, O⁴=.000000001698181681≤upper. Time-even drive-sign witness O_p=sign(a)*.00573 on group has E a O_p=.00005157≥archived sign witness lower, E O_p²=.000000328329≤upper .000030559075687113. Fixed-drive KL δ Ψ(.063)≈79.5 micro-nat fits old B bounds, while H extra=I extra=0 because c=ab. This is a finite abstract posterior model compatible with these scalar/moment constraints, not claim actual M1 or exact Gaussian-detector realizability; it rigorously demonstrates why these protected marginal/witness bounds alone cannot force positive conditional drive-time covariance. Could add arbitrary small smooth perturbation retaining scalar slack, but no need. Need a genuinely joint signed conditional certificate, not product of marginal lower bounds.

No additional physical data; no reinterpretation of fixed-drive posterior as weak score; Gate D unchanged.
