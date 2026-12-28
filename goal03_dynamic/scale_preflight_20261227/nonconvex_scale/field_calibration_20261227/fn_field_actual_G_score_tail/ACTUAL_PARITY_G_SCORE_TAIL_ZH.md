# 真实 active parity mixture 的 G score 加权尾部：不要求 uniform Harnack 或全场 gap

独立审核 tirg_active_reached_gradient_tail/REPORT_ZH.md 和 tirg_actual_uniform_conditional_transport/REPORT_ZH.md §4–5。两者正确：真实 Markov gradient energy 截断、d parity weighted integration signs、D_X=1 与 ∇_X=R^-1/2∇_ψ 的尺度，以及全低 W transport 的 nonstationary clamped U_H moment + spatial Hölder。deterministic v 的 translation-invariant L² bound 要求实际原平移不变 stationary law 与 Fourier low projection，原模型满足。不能将此 extension 理解为 random gradient v 的 spatial L4 自动有界。

以下补齐同一 tail localization 对 G=∇_X log(ρ_s/μ) 的真实 weighted score，不新增物理积分。采用已经证明 true normalized all fixed Q4 moments，物理 r̃,g̃,H̃ bounded、ũ≥u0>0、V=R³,N=O(R³)，ψ=X/√R，工程 diffusion D_X=1。原被动 Gibbs μ 对应同一 true physical quartic 基底；± partners 各自 actual steady。所有 constants 可依 fixed moment order 和已冻结物理 margins。

## 1. 实际 h_s=log(ρ_s/μ) 的全部固定阶 polynomial Lp 价格

设工程维数 d=N≥3。真实 score Fisher convexity 和各臂 stationary projection 给
 I(ρ_s)≤(I(ρ+)+I(ρ−))/2≤(Eρ+|b+|²+Eρ−|b−|²)/2.
后一步可由 〈b,∇logρ〉=I(ρ) 和 Cauchy 得到；finite-R cutoff 由真 quartic tails 与已有 derivative domain 支付。此处使用完整 drift b，不把不存在的 active Hess gap 引入。由 physical bψ=−(K'+r̃)ψ−ũ Pψ³/6±g̃ P|∇'ψ|²+H̃ e0、b_X=R^(5/2)bψ，实际 Bernstein 与 Q4 上界，
 E|b_X|²≤C R^5 E[1+Z+N Z Q4+Q4]=O(R^8).
因为 ||Pψ³||²≤||ψ||∞²Q4≤N Z Q4，K' bounded，∇' uniform smooth band-extension L4 bound，Z≤√Q4。可用更细的真实 stationarity 进一步降低，但 polynomial 即足够。

对 √ρ_s∈H¹(R^d), ||√ρ_s||₂=1，经典 Euclidean Sobolev
 ||√ρ_s||_{2d/(d−2)}² ≤ C_d ||∇√ρ_s||₂²=C_d I(ρ_s)/4.
可用标准显式 sharp Sobolev constant C_d=4/[d(d−2)|S^d|^{2/d}]，对整数 d≥3 uniformly bounded（由 Gamma 公式）；不需要声称最优。令 δ=2/(d−2)，得到 ∫ρ_s^{1+δ}≤(C_d I/4)^{1+δ}。t^p≤(p/(eδ))^p e^{δt} 对 t≥0，故
 Eρ_s[(logρ_s)_+^p]≤(p/(eδ))^p ∫ρ_s^{1+δ},
每个 fixed p≥1 的右端 polynomial R（δ^-1≤d/2=O(R³)；1+δ≤3）。

负 log 不需要 density lower bound。取工程 X 坐标的标准 d-dimensional Gaussian γ，任何 t≥0，
 Pρ_s(log(ρ_s/γ)<−t)≤ e^-t ∫γ=e^-t.
所以 ||(logρ_s)_-||_{L^p(ρ_s)}≤|| (−logγ)_+ ||_p+Γ(p+1)^{1/p}；−logγ=d log(2π)/2+|X|²/2，|X|²=R Z，真实 Q4 矩已控制，仍 polynomial R。

被动 μ(X)=exp(−U_eng(X))/Z_μ，其 U_eng = V U_phys(X/√R)（D_X=1），与原 r_R,u_R conversion 一致。真实 Q4/Z 及 K' bounded 给 ||U_eng||_{L^p(ρ_s)}≤C_p R³；|log Z_μ| polynomial R：coercive U_eng≥|X|²/2−C R³（使用 positive quartic 与 bounded physical negative mass/field Young；小固定 R 常数可并入），故 log Z_μ≤C R³+(d/2)log2π。下界在工程 unit ball |X|≤1 内 U_eng≤polynomial R（||ψ||∞²≤N||ψ||²，Q4≤N/R²），而 log vol unit ball≥−C d log(d+1)。因此
 **||h_s=log(ρ_s/μ)||_{L^p(ρ_s)}≤poly_p(R)**
对任意 fixed p. 该证明只依真实 Fisher 与 moments，不需 uniform elliptic Harnack 或 stationary logtail 常数的 R-uniformity。log-density additive normalization 已固定；常数 shift 不影响所用分部积分。

## 2. G 的实际尾能量

真实 parity identity Vs=d_par b1−G（d_par∈[−1,1]，避免与维数 d 混淆），div(ρ_s Vs)=0。取任意非负 smooth tail weight w(X)=χ(Q4/B)^2（χ below1/2 zero, above1 one），以 w h_s 测试，得到精确
 Eρ_s w|G|²=Eρ_s w d_par b1·G + Eρ_s h_s Vs·∇w.
采用 true finite-R log-growth/score tail cutoff，或先 truncate h_s，现有全局 h_s Lp、Vs L² 与 ∇w polynomial moments 支付乘积收敛。外径 cutoff derivative 同样通过 Hölder 消失。Young 及 Hölder (4,2,4) 给
 E w|G|²≤E w|b1|²+2||h_s||₄ ||Vs||₂ ||∇w||₄.
工程 |b1|²≤C R^5(1+Q4)，||Vs||₂≤C R^(5/2)（true solenoidal projection）；B=R^ε. ∇w support Q4≥B/2，|∇_X Q4|²≤16(N/R) Z Q4≤C R² Q4^{3/2}，所以由 true all fixed Q4 moments 对任一 K，E w|b1|²、||∇w||₄ 各是任意逆幂（提高固定 moment order 即可）。h_s L4 与 Vs L2 仅需 polynomial，不必 small。于是
 **Eρ_s[1_{Q4>R^ε}|G_X|²]≤C_{ε,K}R^-K.**
进一步 dyadic decomposition 或重复 w 带定次 polynomial weight 得对于 k fixed，tail E 1_{Q4>B}(1+Q4)^k |G_X|² 任意逆幂；核心部分 ≤(1+B)^k E|G_X|²。因此实际 weighted G 费用可仅付任意小附加幂 + arbitrary inverse-power remainder。

## 3. 对 Δ 的固定相机/全低方向边界

在 safe cube low x 内 Q4(x)≤C Q4(full)。固定有限 low camera v，||E_v||∞²≤C||v||²，pointwise W²≤C||v||²(1+Q4). 于是
 E|W_v·G_H,X|²≤C||v||² R^ε E|G_H,X|²+O_{ε,K}(||v||² R^-K).
同样适用于 low-dependent v 仍固定有限 span 且 norm uniformly bounded。这正是原 transport 文档尚未支付的 weighted score square，可用于 actual Δ direction；工程 W 无 rescale，G_X=G_ψ/√R。对 all-low fixed deterministic v 仅有平均 W² bound（非 pointwise）不自动支持上述 weighted estimate。对 arbitrary reached v=∇P_s(df) 尚需 spatial L4 reachability 或更强 weighted tensor contraction。

特别地，Q4 tail 及 energy tail 本身不能建立 spatial L4 reachability：L² norm 与 translation equivariance 不排除 spatial concentration（例如低 cutoff normalized Dirichlet kernel 随 uniform spatial shift）；narrow camera initial gradient 在 conditional filter 下可以生成任意多 low charged components，不能以初始维数替代真实传播 support。当前 exact conditional derivative 中 active transported defect D_iℓ=C_i 包含实际 G_i−W_i·G_H 的 conditional centered part，且 W-dependent ∇q spatial norm 未付。不能把 G global O(R^5) energy 视作 Jp 缩放，不能从无权重 tail 推 full active high Q gap。

本推导真实支付 G weighted tail 和有限相机 weighted W G，无新模拟、无替代原相机/h、无 confirmation。未完成全低 reachable spatial gradient 或 Jp 主导，Gate D 未通过。
