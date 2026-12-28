# 原二次主动 Hodge primitive 的 low–high 主部提取：小余项与具体跨壳物理算子

承接 algebraic B_{ij}=2g_R (K_j−K_i)/(K_i+K_j+K_{i−j}+3m) X_{i−j}。选择 low receiver I=|i|≤L=R^α 与 high donor J=|j|≥cR, retained cutoff unchanged, α<1. 与前一 high-high low-transfer theorem 不同，这里 transfer |i−j| 自然 high，系数比一般 O(1)，不能假定直接衰减。可以严格**抽出其 leading multiplication**并给 remainder 正幂。

## 1. 精确分裂与算子余项

令 M_X multiplication in spatial Fourier, K=9|k|². For i low, j high, ratio:
 2(K_j−K_i)−(K_i+K_j+K_{i−j}+3m)=18 i·j−4K_i−3m.
于是
 **B_{IJ}=g_R P_I M_X P_J + E_{IJ}**, 
 E_{ij}=g_R (18 i·j−4K_i−3m)/(K_i+K_j+K_{i−j}+3m) X_{i−j}.
该差没有忽略 high transfer。以 heat representation denominator inverse: e^{-tK_i}, e^{-tK_j}, e^{-tK_{i−j}} on X. Numerator cross 18i·j represented by derivative on low output and high input; 4K_i by low derivative, m constant. e^{-tK_j} high damping O(e^{-cR²t}), e^{-tK_i} contraction with low receiver gradient ≤L. 对任意 f,
 ||P_I M_{e^{-tK}X} P_J||₂→₂ ≤ C L^{3/4}||X||₄
 by duality and low-frequency Nikolskii L2→L4, heat L4 contraction. Therefore 
 ||E_{IJ}||op ≤C |g_R| L^{3/4}||X||₄ (LR+L²+1)/R²
              ≤C ||ψ||₄ R^{-1+(7/4)α} (L≥1).
真正实际 amplitude cutoff Q4≤R^ε, reached gradients tail paid, yields O(R^{-1+7α/4+ε/4}) for α<4/7. Transposed cross block has exact opposite sign from antisymmetry. For fixed camera low modes L=O(1), error O(R^-1+ε/4). This extends positive power control to the *error* of far low/high coupling rather than claiming far coupling itself small.

## 2. Concrete leading cross operator

Define low quadratic vector F_I(X)=(1/2)P_I(X²). Its full derivative DF_I=P_I M_X. Restricted cross block,
 B_cross^0=g_R(P_I M_X P_J−P_J M_X P_I)
 =g_R cross(DF_I−DF_I^T).
For low vector v dependent only on I, B_{JI}^0 v=−g_R P_J(X E_v)
 =−g_R ∇_J[(1/2)∫ E_v X²].
Thus high arm exactly a conditional gradient of a **low external momentum quadratic rotationally neutral source**. For f low-only, g actual reached, primitive form is
 ∫ ∇f·B_cross^0∇g = g_R E[∇_J((1/2)∫ E_{∇f} X²)·∇_J g].
Under true μ=ρ_s conditional J, by actual weighted IBP this is −g_R/D times actual conditional generator applied to that scalar, paired with g. Crucially it is not the clamped passive operator; and if ∇f depends on all modes, derivative of coefficient must be retained. If both tests strictly I-only the cross B term identically zero; after actual propagation it need not. In full B divergence this leading high derivative has zero *conditional mean* low current for the μ-weighted divergence across J, but the **conditional fluctuation** remains and contributes through projected time memory.

Since B_cross^0 is cross part of exact exterior derivative of F_I rather than a scalar gradient current, it cannot be dropped in a solenoidal pairing; δ_μ d F_I is not generally zero. Its actual signed time propagation (especially how it couples to density insertion d) is the specific remaining physical issue. Earlier full actual Va residual −(B+dI)G−B∇log(μ_pass/γ) is still present. At weak physical g corner G=O(g²), B+dI times G=O(g³) cannot cancel a generic O(g²) density-insertion response; passive-score correction already changes leading v1. Thus need actual compensated s_J bilinear directional cancellation, not just small error E.

## 3. Consequence

For fixed low camera band, far low–high coefficient O(1) is no longer completely unstructured: it is a real quadratic conditional gradient *leading cross* with error R^-1+ε. One could try using the prior actual Stein transport and matched time Duhamel to eliminate this conditional-gradient fluctuation against precisely the corresponding stationary high-score insertion; cannot assume exact cancellation until both arise in same frozen physical source. Intermediate-low/high blocks with growing I support, all-high far-transfer, and true score corrections need separate treatment. No extra integration, Gate D not passed.
