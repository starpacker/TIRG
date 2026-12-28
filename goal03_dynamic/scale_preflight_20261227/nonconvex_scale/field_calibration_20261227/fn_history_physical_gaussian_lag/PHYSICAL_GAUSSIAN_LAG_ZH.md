# 原物理 Gaussian quadratic force 的完整有限帧距 A 二阶响应

范围：原冻结 A 的 3 个复模式、五帧 h=.004、所有 R3/4/5 原 engineering Gaussian 参考 m=2.9078145815721927,K=9|k|²。物理形状的 drift B_k=Σ_{p+q=k}−9p·q XpXq，加 H1 e0 使 Gaussian 一阶均匀平均零（H1=−Σ K/a）；不是 readout-only p 或任意可逆 potential 对照。实际物理 g_R²=3/(2500R)，对应 actual binary g_R 的 exact bridge 另附，二进制 g² 各略大于 nominal analytic 值（相对4.16e−17,1.23e−17,2.23e−16），故 nominal magnitude 下界亦适用于 binary。若实际 H_R 与中心校准 H1 不同，仅多 O(g) constant zero-mode field；Gaussian constant translation Ward 在原非零 camera 上对每个 g 完整电影严格消去，弱 g² 不变。仅数学 response，无物理采样、确认、Phase04 或实际 interacting fixed drive PASS。

## 1. 真实物理原型、Gaussian Hodge 及 unfiltered exact identity

令 U,V 是 original neutral pair products（若 pair 自含相反 mode，先减 Gaussian 常数，不改稳态方向差），OU rates u,v；W(t)=E_g[V(X0)U(Xt)−U(X0)V(Xt)] 的 real part。B=V_J+∇χ1 (unit g)，Gaussian weighted Hodge：对任一 neutral triad t=(−k,p,q)，cp=(Kp+Kq−Kk)/2，cb=Σ_i a_i c_i/Σ a_i，gradient kernel cb，solenoidal kernel cp−cb=bar(a)−a_k。χ1 纯 cubic Wick，centered H1 消去 linear term。令 L1=B·∇，A_J=V_J·∇，F(u,v;t)=∫_0^t e^{−u(t−s)−vs}ds，G(u,ℓ,v;t)=三指数卷积，ℓ 为中间 Wick decay。
 Gaussian 原物理 weak g² raw contrast:
 W^[2](t) = F(u,v;t) W'^[2](0)
  +2 Σℓ G(u,ℓ,v;t)[〈Pℓ L1 V,A_J U〉−〈Pℓ L1 U,A_J V〉].
W'^[2](0)=−2 Eμ[χ1 V_J·(I−Pgrad)(U∇V)]，是 root 已证 static half-skew K2 的 −2 倍。Unlike source nuisance-isolating filter，保留了 all local F time dependence 真实瞬时项。
Derivation: 展开二阶 stationary density H2、single χ1 Duhamel、double insertion。H2 endpoint 项 (e^-ut−e^-vt)〈H2,UV〉=(v−u)F〈H2,UV〉。对 L1U 中间 ℓ，χ1 term F(u,ℓ)〈χ1(Pℓ L1U)V〉；写 F(u,ℓ)=F(u,v)+(v−ℓ)G。双 insertion G×〈L1(Pℓ L1U),V〉。用 exact weighted stationary perturbation L1†V=V A0χ1−L1V, A0=−L0，得到 residue pairing antisym。F coefficient 汇总为真实 W′(0)。p gradient 与 J current Hodge 分解下，residue 的纯 J-J term 每个 ℓ 精确相消（symmetric Wick pairing），仅保留 χ gradient 与 J。Pure Hodge J² null 不等于 RG J² nuisance；RG eigendirection 可能带 gradient。加入 mathematical Gaussian stabilizer −g² C||X||²X（reversible potential），其 direct order2 insertion only F and stationary source cancellation，不改方向差 order2。稳定化的 radial Lyapunov、uniform moments 与 Poisson stationarity 给出 weak response 正则起点；没有把裸 quadratic OU 有限驱动稳态当作已证。

## 2. Exact independent arithmetic

所有 16 neutral unordered U,V partitions，每 R 每 lag exact fractions for Wick kernels, contractions, stationary score。主公式按 true χ triad grouping 分解 static Wsol 及 dynamic G。独立直接计算 χ2(UV)=〈χ1 B·∇A0^-1(UV)〉（Wick inverse），χ1 transition factors 与 weighted IBP double-insertion 〈H,VA0χ1−L1V〉；各 pair F coefficient、各 ℓ residue 用 exact rational equality 核对，再以 70位 interval time propagation（coincident rates 用 confluent）验证 direct W difference 包0、宽度<1e−55。所有 192 cells 数学一致性通过；每 R 16 partitions 中恰7 nonzero、9 exact zeros，全四 lag 维持相同 sign pattern。

最强 closure U=conj(X_a X_c),V=X_b²，a=(1,0,0),b=(1,1,0),c=(1,2,0), a+c=2b。W′ unit g²=−.011499908920103843，R5 nominal half K2=+.000001379989070412461，吻合 earlier physical Gaussian static root。交换 U,V sign flips。
|lag|W unit g² (all R3/4/5)|static F|propagation G|
|--|--|--|--|
|.004|−4.083040287442274e−5|−3.754675477911454e−5|−3.283648095308201e−6|
|.008|−7.189651397240959e−5|−6.132082294861136e−5|−1.057569102379824e−5|
|.012|−9.432167081764645e−5|−7.514363834910297e−5|−1.917803246854347e−5|
|.016|−1.093909653632826e−4|−8.188627425740034e−5|−2.750469110588228e−5|
Propagation adds same signed direction at all available lags, not cancellation. At R5 raw physical ε² coefficients −9.79929668986e−9,−1.72551633534e−8,−2.26372009962e−8,−2.62538316872e−8；R3/R4 relative nominal 5/3 and 5/4. Because closure no conjugate legs inside quartic, its static Wsol degree3; projecting to χ3 needs one cross contraction with V quadratic, fixing internal momentum by two visible legs. Dynamic Wick pairings similarly one external visible from each action fixes remaining. All closure intermediates fit R3 sphere, unit-g² closure exact independent R≥3.

Four planar χ channels (modulo conjugate) at lag .004 unit g²:
 ((−2,−2,0),(1,0,0),(1,2,0)) −8.80598637951573e−6;
 ((−2,−2,0),(1,1,0),(1,1,0)) +1.052558813175557e−6;
 ((−1,−2,0),(0,1,0),(1,1,0)) +5.30495235731833e−6;
 ((−1,−1,0),(0,1,0),(1,0,0)) −3.838192766540089e−5.
All channel coefficients/rate residues stored exact; prior four static channels equivalent. Thus global energy p overlap includes irrelevant high triads; actual A selects finite visible channel subset.

## 3. Full original noisy movie weak score lower

Independent circular Gaussian detector n_i (actual binaries) leave distinct-mode closure mean unaltered. Raw observed Y_i=X_i+noise, σ_i=s_i+n_i,t_i=s_i exp(−a_i t). Odd real F=Re(Y_a*(t)Y_c*(t)Y_b(0)^2−Y_a*(0)Y_c*(0)Y_b(t)^2), exact passive variance Var F=2[σ_a σ_c σ_b²−t_a t_c t_b²]. E_g F=g² W^[2]+o(g²); full forward-minus-reverse score S^[2] pairs to 2W^[2] since F odd. Thus ||S^[2]||₂≥2|W|/sqrt(Var F), KL g⁴ coefficient≥2W²/Var F if DQM/relative density and KL remainder regularity. At largest existing lag4, unit g⁴≥.00354495952493778, score L2≥.08420166; ε⁴ R3/R4/R5≥5.67193524e−10/3.19046357e−10/2.04189669e−10. Raw gains cancel under unnormalized witness; full movie≥this weak projection. Not finite-drive certification.

## 4. Full original A projected Gaussian weak coefficient finite and independent of UV (not hidden-path)

A all visible frequencies x-coordinate odd, no charge-zero all-visible triad even with repetitions. M_J and χ0+χT−∫Lχ pure third Gaussian path chaos (Itô normal-ordered), neutral triad labels. Product projects to original linear noisy movie only with visible labels surviving. Degree6 impossible (no all-visible neutral triad), degree≤2 direction zero by translation/reflection/stationarity; complete observed g² signed score pure degree4. To survive 4th chaos exactly one cross contraction hidden legs, hence every current/χ triad used has 2 visible legs. Endpoint projection preserves chaos and mode occupations (Gaussian orthogonal decomposition), dropping other triads leaves projected score unchanged. Two visible modes uniquely fix remaining |k|≤2sqrt5, R≥5 all compatible triads fixed (17/19/21/21 for R3,4,5,6). No transfer to actual nonGaussian interacting μ or uniformity for higher g orders.
Exact R≥5 finite-channel unit g norms χ L2=.35008347863303, ∇χ L2=2.79991484922248, V L2=9.85975895016670. Gaussian hypercontractivity degree3 factor3sqrt3, degree2 factor3 (Hilbert vector via Minkowski), Itô fourth norm≤sqrt(3T)||integrand||4 at T=.016, endpoint/conditional L² contraction gives
 ||S_A^[2]||₂ ≤sqrt(3T/2)||V||4 [2||χ||4+sqrt(6T)||∇χ||4] ≤28.59757811767273.
Complete Gaussian original physical unit g² score finite nonzero, exactly cutoff-independent R≥5 with original engineering lag/gains; conditional weak KL g⁴≤408.910737098197 (loose but uniform). This does not bound finite physical g higher-order diagrams, actual 3D z or actual interacting RG.

## 5. Strict bounded physical witness and weak Pinsker liminf

Freeze bounded reversal-odd characteristic using same lag4 closure and actual original gains/noise. Exact Rademacher polarization of real quartic (symbolic fixture pass) and compensated cosine weights exp(var_G/2): Gaussian degree4 score pairing extracts quartic exactly scale λ⁴/B. Source-only frequency grid {1/4,1/2,3/4,1,5/4,3/2,2}; choose λ=5/4,B=82647096754467/10¹² from exact outward interval normalization. |F_bounded|≤1 (rounded rational coefficients normalized by1+implementation fee). Ideal Gaussian forward expectation unit g²=−.00163893372980222; rational coefficient error <7.636e−16 supnorm, priced response fee≤2.184e−14 via full score upper. Rounded ε² abs forward coefficient R5≥3.93344095147e−7. For weak differentiability of expectation, Pinsker on opposed expectation gives liminf I_A/ε⁴≥2×(3.93344e−7)²=3.09439154374e−13 (unit g⁴≥5.37220754122e−6 all R≥5). No DQM needed merely for this lower; stronger polynomial score uses DQM/tails. This is separate from prior nuisance-filtered tests, chosen entirely by reference math.

Conclusion: physical centered Gaussian A raw weak finite-lag nonzero, full projected coefficient at precisely weak g² finite uniform at fixed engineering lag. Concrete comparison target for actual Gibbs generator and RG p matching, NOT actual fixed-drive θ. True interacting mode mixing, renormalization, actual p/J amplitude split, dynamic time normalization and higher orders unpaid. No physical acquisitions or confirmation.
