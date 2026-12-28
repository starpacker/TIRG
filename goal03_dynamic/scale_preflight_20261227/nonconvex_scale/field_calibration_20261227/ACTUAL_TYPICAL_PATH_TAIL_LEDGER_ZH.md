# 原 .004 五帧 typical-field 有号下界：整段真实 latent radial 极端路径费用
用户特别要求 typical-field 下界而非仅远尾非零。此页在真实 physical parameter package |r_R|/R²≤.17, |H_R|/R^(5/2)≤.15，u=R/3,g²=3/(2500R), R≥3 下，严格控制原五帧轨迹总长度 T=4*.004=.016 的 extreme whole-field radial path。不能把本上包误作真实低模 typical signed KL 已通过，也没有新增任何物理数据。

## 1. 固定五帧任意 reversal-odd bounded witness 支持的局部下端
真实 forward P、reverse Q，M=(P+Q)/2，m=(dP−dQ)/(dP+dQ)。实际五帧 reversal gives I=2E_M[m atanh m]. 若 D 为固定 reversal-invariant observed typical set，F bounded, reversal-odd 且 supported in D，则
 **I≥2E_M[1_D m²]≥(E_PF−E_QF)²/(2 E_M F²).**
若只知 |F|≤1，则 denominator≤2P(D)≤2。各不交 reversal-invariant bin 可将相应下端相加。该结论不用完整 likelihood-ratio tail，但**需要 .004 原真实 signed contrast**，不能用 h→0 coefficient 替代。对于两端或相邻 pair gate，可在原五帧中取 F=(F_01+F_34)/2 保持 reversal odd；若每项各自 gate，则支持为 reversal-invariant union 而非所有五帧坐标均 gated，需准确报告。

若要排除 latent rare path 对对比的贡献，须对 |F|≤1 的 path-signed contrast 单独扣除两个路径概率。下面给出 whole-field 的实际路径，而不仅一个时刻。

## 2. 真 radial Lyapunov 的 optional stopping
z=Z/R, Z=||X||²; c=4757/30000, γ=c/24. 已证实际 stationary p_R(z)≤exp[−γ R³(z²−400)] for z≥20。真 radial generator inequality（N/R³<5）：
 Lz ≤R²[10−(2c/3) z²+.34 z+.3 sqrt z], |∇z|²=4z/R.
对 z≥19，前述 exact radial slope calculation gives Lz≤−(c/3)R²z²。因此取 θ=9γ/10, V(z)=exp[θR³(z²−400)]（all z）:
 LV/V =2θR³z Lz+(2θR³+4θ²R⁶z²) (4z/R)
 ≤−(c/15)θR⁵ z³+8θR²z≤0 for z≥19,R≥3.
对 z≤19，Lz≤18 R², V≤exp[−39θR³]。故 exact global upper
 (LV)_+ ≤ M_R=exp[−39θR³](684θR⁵+152θR²+109744θ²R⁵).
真实 stationary EV≤1+[40(γ−θ)R³]^-1，如前径向尾指数积分。
设 τ=inf{s≥0:z_s≥a}, a>20. 局部化 Dynkin optional stopping at τ∧T，positive V,Fatou 与 above global M_R 允许去除 cutoff:
 **P(sup_{0≤s≤T} z_s≥a) ≤ exp[−θR³(a²−400)] (1+[40(γ−θ)R³]^-1+T M_R).**
由真实路径 time reversal，相同 radial sup 事件的 Q probability 等于 P。所以任何 normalized |F|≤1 的 signed contrast 由此极端 latent path 贡献绝对值≤2×该上包，而不必先假定路径独立或仅检查5个采样时刻。

选择固定宽松阈值 a=23（数学 rare-high-field 排除阈值，不是 actual low-camera matched-SNR typical 定义），T=.016，上包级别：
|R|whole path probability upper|signed contrast leakage upper|
|---|---:|---:|
|3|2.492e−9|4.984e−9|
|4|7.608e−22|1.522e−21|
|5|2.974e−42|5.948e−42|
|6|1.299e−72|2.598e−72|
script typical_path_tail_fee.py 使用 rational lower partial exp Taylor sum 的倒数严格 upper exp(−x)，并向上圆整 Decimal 输出，JSON also a22,24 for sensitivity，不按任何真实有号结果选阈值。R6 仅沿已声明物理 parameter envelope，不据此假定匹配验收。

## 3. 低相机分量的 typical gate 与真实 latent 误差
若每个 active pair 实际 detector standardized real coordinate Y_j=O_j+N_j，并冻结 |Y_j|≤3 gate，任何 latent |O_j|>4 且 gate satisfied 需要 |N_j|≥1。真实独立 Gaussian variance G_j，故条件概率≤2Φ(−1/√G_j)≤2exp[−1/(2G_j)]。对实际 gated coordinates/frames union，再按两个 forward/reverse paths 支付，可得到低读数极端泄漏 fee。未对未 gated 帧宣称此界。若 gate 使用 mean Ȳ，则只能控制 latent mean，不能误称全部各帧 low coordinates typical。Whole radial path bound 另独立适用；阈值宽松、并不证明实际低模 white amplitude 的临界尾 uniform。

这些是 original observation geometry 下可严格算出的 **rare-path error fees**，为真实 finite-lag localized lower 省掉 tail 步骤。待付核心是 original h=.004 的实际 bounded signed contrast、实际 stationary moment/propagator residual 及 full movie upper separately；不能仅凭 tiny rare-fee 报 Gate D PASS。
