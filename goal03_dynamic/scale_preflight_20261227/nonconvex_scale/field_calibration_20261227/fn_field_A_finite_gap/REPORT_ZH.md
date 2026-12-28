# 原物理 A 的有限时滞 ε² 有界 source-only witness：解析整时积分与 χ2-free 真实路线

**仅 source-only development，原冻结 A/B 物理相机、5帧、h=.004、gain/noise 不变，无新物理采样，不读实际物理状态/确认集。** 原 Gate D unchanged. 此成果只给出 Gaussian 参考的 physical active ε²（Taylor coefficient，不是二次导数）和真实系综准确结构；实际有界 finite-gap ε² sign / finite ε=1 未证。

## 1. 真 physical χ2-free finite-movie identity

Lε=L0+ε β·∇, invariant ρε=hε μ; vε=εβ−∇log hε, δρε vε=0。完整 ordered 5-frame moment contrast Fε−Rε 通过替换为 adjoint relative ρε 的四个 semigroup 因子得到 telescope。选 prefix Pε†、suffix Pε，利用
Pε(t)−Pε†(t)=∫ Pε†(t−s)(Lε−Lε†)Pε(s) ds，
将 prefix 移向左 conditional function 后，两个 branch 都只用实际 forward Pε（不要求 reverse score）。对每个 finite character，将 Uε, Vε 的 skew current integrand 由 2Uε∇Vε 改为 Uε∇Vε−Vε∇Uε（差梯度对 actual current 零），合并所有 gaps/Fourier signs 得 Wε。对固定 even μ 作 exact weighted projection Wε,s=(I−P_grad^μ)Wε；Wε−Wε,s 是梯度，actual vε pairing 不变，且 δμ Wε,s=0。即
 Δε= Eρε[vε·Wε,s] = ε Eρε[β·Wε,s].
因此若 hε=1+εχ+..., Wε=W0+εW1+...，
 **Δ_A^[2] = Eμ[χ β·W0,s + β·W1,s] = Eμ[χ V·W0,s + V·W1]**，
其中 V=β−∇χ 为 true μ-solenoidal；χ∇χ 梯度不贡献第一项。无需 χ2，但 χ、W0,s 与 W1 的实际动力学均要支付。与瞬时先前报告一致，不是有限驱动证书。

## 2. Gaussian physical model exact ordered double insertion

采用实际 R5 matched Gaussian m=2.9078145815721927、g=√(3/(2500×5))。Gaussian stationary real field Fourier covariance C_p=s_p=1/(K_p+m)。active drift β_k=g Σ c(p,q;k):X_pX_q:+H_eff δk0, c=(Kp+Kq−Kk)/2。原物理 H、g 同倍率，H_eff 只零模；camera F_k zero for k0, and c(0,k;k)=0, so uniform first-order term vanishes in this Gaussian camera formula. Not in interacting model by assumption.

某 character Z=Σ_j,p v_p(tj)X_p(tj), F_p(s)=Σ_{tj≥s}v_p(tj)e^(−a_p(tj−s)), d_p(s)=i s_p Σ_j v_{−p}(tj)e^(−a_p|tj−s|), A=e^(−Var(Z)/2−detector variance/2). 两次 actual active operator 插入按 −∞<τ<s<4h：
 Σ_{p,k} iF_k(s){ iF_p(τ) Eν[β_p(Xτ)β_k(Xs)e^{iZ}] + exp(−a_p(s−τ)) Eν[β_p(Xτ) ∂_pβ_k(Xs)e^{iZ}] }.
Earlier τ differentiates both later phase and β polynomial. τ,s negative intervals automatically include perturbed stationary preparation. Let b_p(τ)=gΣ c(a,b;p)d_a(τ)d_b(τ), neglect uniform constant as above. Wick product after dividing by A consists of b_p b_k, one cross contraction 4g² Σ_z c(z,p−z;p)c(−z,k+z;k)s_z exp(−a_z(s−τ)) d_{p−z}(τ)d_{k+z}(s), and double contraction 2g² δ_{p+k=0} Σ_z c² s_z s_{p−z}exp(−(a_z+a_{p−z})d). Derivative expression 2g c(p,k−p;k)[b_p d_{k−p}(s)+2g c(−(k−p),k;p)s_{k−p}exp(−a_{k−p}d)d_k(τ)].

A camera charge set has **no ordered camera pair summing to camera charge**, exact degree6 zero. Degree2 in reversal contrast identically zero by stationary two-point symmetry (translation excludes different Fourier charges, reflection excludes cos/sin odd cross). Coarse GL past integral of single cosine family produced degree2 numerical artifacts; explicitly preserve those as superseded SOURCE_GRID_A_COSINE.json, not final selection. Transverse family degree2/6 cancellation exact even in coarse quadrature.

analytic_A_degree4.py builds 66 external mode tuple tensors, integrating remaining degree4 **analytically** throughout all five intervals including entire −∞ stationary history, no numerical time quadrature or past cutoff. Each term product of e^{Aτ}e^{Bs}e^{−λ(s−τ)}. Past-past triangle gives 1/[(A+λ)(A+B)]; separated intervals multiply exact expm1 integrals; same finite triangle gives [I(A+B,h)−I(B−λ,h)]/(A+λ) with exact derivative limit. Double numerical precision exponent evaluation, not directed output. This fixes coarse artifacts. Independent GL6 transverse top check agrees to 1.15e−13 absolute.

## 3. All source candidates, immutable final freeze

504 transverse candidates: original A endpoint0/2, 6 integer odd contrasts, same source λ grid 0.3–2, amplitude scale .5–2 around exact latent+detector covariance. Auxiliary 432 single bounded cos-difference candidates: 3 endpoints, 3 contrasts, four λ, three scale, four polarization choices. They are independent source-only families, not acceptance change. All936 mutually compared only Gaussian objective, source code/complete records preserved. Final analytic selected witness:
- transverse endpoint2 K45, c=(-1,0,0,0,1), λ=1.25, scale1, ℓ=1.3499407366813294.
- Gaussian true physical ε² coefficient **−1.2486341142799493e−6**.
- auxiliary best cosine −1.1997397935616038e−6. No actual screening.
- FROZEN_A_ANALYTIC_MENU.json hash b043508522b21569ef125602a13c95bc1169ed65dcf77a5cde5cadca071f06ea; all grid hash3e4c3ae1f65b3fffbd8ee0730bb4b65b7cd97ad9199bce9b62bad06e17f7d8d1.

Exact analytic source mediator decomposition (Gaussian only): K9 cross −4.48435611296e−7, derivative −6.05064386557e−7 (combined 84.37%); K72 cross −2.42313054326e−7, derivative +4.71789378984e−8 (15.63%); all K36/45/117/180 terms cancel frozen source signs. Hidden K9 orientation not new shell or proof of exponent. All formula uses original active quadratic field, **not readout energy perturbation**.

## 4. Actual controlled route and targeted negative

After freeze, compute Q trial of second χ2-free term V·W1 with one physical active insertion, approximate V by δμ(B_ref+B2), actual μ IBP structure. Its Gaussian expectation of controlled term ~−2.5313953e−7; full signed left/right branch derivative results n2 −2.5314208e−7, n4 −2.5313953e−7. The high derivative contraction contributes degree2 exactly zero in summed source transverse family; full and optimized source scripts agree. n6 deliberately stopped after stability and root transition (logs preserve interruption, no rerun/actual data). This is Gaussian mean only, no actual μ covariance bound.

The χ2-free first term χ V·W0,s remains dominant and has hard hidden structure. In Gaussian A camera conditional β_k normal quadratic: all low-low terms zero exact charge selection, only hidden-only degree2 and mixed one-visible. Hidden-only RMS per camera mode K9/18/45 = .421253784/.391995908/.319363758; variance contributions .17745475/.15366079/.10199321. Different output charges diagonal for pure hidden components. Actual μ conditional hidden mean not necessarily zero, and must not be dropped. Exact-form Gaussian finite Q test vector raw L²=.00972085619, full orbit .00280616947, Gaussian weighted gradient projection orbit residual L²=.00226880377 (independent time quadratures; no actual mathematical population certification). Existing Ynew global .1819134 norm × even this ν residual ≈.0004127, >300× full Gaussian A target; true μ norm transfer worsens. More specifically in raw camera Gaussian projected test, hidden quadratic fluctuation independent of camera has scalar RMS at least min(.31936) × ∥Z_raw∥; projection cannot remove these high conditional fluctuations simply by solving Gaussian low gradient. Actual χ error ∥eχ∥≤.209 but no signed conditional scalar pairing proved. Prior global moment approaches cannot give needed 10^-6 absolute price. This is a negative method diagnosis, NOT theorem actual A response zero.

No strict actual Q-controlled second scalar sign established, let alone actual P or ε=1. Need new route based on physical parity homotopy/signed low-sector conditional response rather than repeated giant moments. No confirmation or purchase.
