# 真实 finite Galerkin 的物理 mixed response：坐标 Ward、零模平移、完整电影

范围：实际连续 M1 的 frozen Fourier camera、原 h=.004 五帧；真实被动偶 Gibbs 作为弱响应基点，物理活性和校准 H 同比例 ε 或分别 g/H 均可明确给定。以下没有新物理轨迹、确认、Phase04。坐标替换恒等式对任意存在的真实固定驱动稳态成立；混合响应需要相应参数微分 regularity，不是 Gate D。

## 1. 物理 g tangent 在 Cole-Hopf 坐标的完整 generator

令 X 表示 real orthonormal Fourier coordinates，P=P_R，b0=Δ_sp φ−rφ−uPφ³/6。L0=Δ_coord+b0·∇_coord。单位 g active β=P|∇_spφ|²，物理 L1=(β+H' e0)·∇；H' 定义物理 g line 上的场变化（固定 H 则0；原 ε 同比例使用相应参数倍率）。
Fλ(φ)=P[(exp(λφ)−1)/λ]，d=½Pφ²，D=d·∇，Tλ f=f∘Fλ。∇d z=P(φ z)，Δ_coord d=N e0，且 div_coord d=N φ0，因为 Σ real Fourier e_i(s)²=N。原坐标下真实 g 变化与独立 coordinate λ 区分。沿 λ=g 只作 gauge 变换的新 L tangent 为
 K1=L1+[L0,D].
具体
 [L0,D]differential drift = N e0 + P(φ b0)−Db0 d
  =N e0−P|∇_spφ|²−(r/2)Pφ²−(u/6)P[φ Pφ³]+(u/4)P[φ² Pφ²],
 [L0,D]diffusion=2 Σij〈e_j,P(φ e_i)〉∂ij.
因此变换后的实际物理 tangent
 K1=( (H'+N)e0−r Pφ²/2−u P[φ Pφ³]/6+u P[φ² Pφ²]/4 )·∇
     +2 P(φ·):∇².
裸 g gradient squared 消失，但存在真实局域 quadratic potential drift、projected quartic、noise mobility/Itô terms，不是被动复读出。完整 stationary score 也变为 χ1−div_μ d=χ1−Nφ0+∇U·d（均值0）。原冻结读出必须变为 O∘F_g^-1，tangent −D O；Gaussian detector conditional q(y|φ) tangent −D q。只改 readout 或只看 vanishing bare β 都遗漏这些项。

对一般 first-order physical tangent L1=b1·∇+D1:∇²，stationary score χ solves L0χ=−(L1)^†_μ1。由 steady flux derivative，真正 first-order irreversible velocity
 V1=b1−div D1+D1∇U−∇χ.
真 reversible tangent K1=D1:∇²+(div D1−D1∇U+∇χ)·∇，其余 A1=V1·∇，A1 skew. 若纯被动 coordinate commutator L1=[L0,D]，令 χ1=−div_μ d, D1=∇d+(∇d)^T，代入 V1=0（也由变换后真实被动可逆性直接）。所以 physical current tangent 非冗余而 p/readout matching 必须在 full (L1,χ1,O1) gauge quotient 中定义；不能把裸二次 coordinate coefficient 当 independent physical p amplitude。

更重要的是 mixed response 依赖 2-jet。纯 coordinate p 与物理 J 同时存在时 L_{j,p}=T_p^-1 L_j T_p，L_p=[L0,D]，但 L_jp=[L_J,D] 非零；stationary μ_jp=μ_j D、detector M_p=[M,D]。若保留一级 L_p 却漏 L_jp，模型不再是纯坐标变化，可能人为制造非零 Jp。对真正 physical g, p eigendirections，必须指定全部二阶 direct insertion 或用精确 quotient Ward 去消除它们。

## 2. State-dependent noise 下完整五帧混合 score 的合法计算

不同 diffusion 的连续路径 likelihood 通常互相奇异（quadratic variation），故不能从 additive Girsanov 直接套用 mobility p/c coordinate family。但在有限正帧距 h，实际 elliptic Galerkin 的转移密度 k_h(x,z)>0；在参数可微与积分尾部成立时，离散五帧 latent likelihood 可合法求导。以真实被动 P_h 核和 μ 为参考，x0…x4；读出独立 q_i(y_i|x_i)。每个 transition 因子
 a_i=(∂j k_i)/k_i, b_i=(∂p k_i)/k_i, c_i=(∂jp k_i)/k_i,
以及每个 detector 因子同样定义 a,b,c（固定原 physical camera 则全0；选 coordinate gauge 则保留变化）。令所有 9 个因子为 index α，μ score χ_j,χ_p,χ_jp 已中心。真实完整离散混合 likelihood relative coefficient
 R_jp=χ_jp(x0)+χ_j(x0)Σα bα+χ_p(x0)Σα aα+Σα cα+Σ_{α≠β} aα bβ.
因子 c 是 mixed derivative，不乘2。transition 第一导数核来自 exact Duhamel P'_h=∫P_{h-s} L'_0 P_s ds；mixed 则含
 ∫P_{h-s}L_jp P_s ds
 +∫_{s+t≤h}[P_{h-s-t} L_j P_t L_p P_s+P_{h-s-t} L_p P_t L_j P_s]dt ds.
无需假设 continuous paths absolute continuity。探测器变化需包括 Gaussian conditional kernel 导数，不能只改 latent trajectory。

令 Θ 同时反转 x_i,y_i；参考 P0 对 Θ 不变。真实 forward-minus-reverse mixed score U_jp=R_jp−R_jp∘Θ。由于真实两个方向同 stationary 首末 latent marginal，E0[U_jp|x0]=E0[U_jp|x4]=0。未知 χ_jp(x0)−χ_jp(x4) 在 endpoint space E={f(x0)+g(x4)} 的 L² 闭包，故可精确消除：
 U_jp=(I−Π_E)(R_known−R_known∘Θ),
 S_A,jp(Y)=E0[U_jp|Y_A].
对任意 frozen bounded odd test F(Y_A)，mixed coefficient=E0[(F−Π_E F)(R_known−R_known∘Θ)]。这是真实 finite-lag stationary response 的 gauge-correct interface；前提是 score L² 和可微/尾部（在某些 mobility tangent linear model 要用实际 positive completion 或形式 derivative with uniform PDE bounds）。纯 coordinate λ 沿任意 physical j 的全部因子加和后 observed coefficient=0，正是 exact null fixture。原 physical g,H 固定 additive noise 可更简单沿原 Hodge path Girsanov 使用已证公式。实际 RG Jp 的正性还需 true matched eigenperturbations 及受力固定物理线 g(s),p(s),尺度映射和全电影 uniform score/tails。此式并不自动给数值非零。

## 3. 新的 actual exact zero-mode translation Ward：H 与 local potential c2 不独立

两台冻结相机均只读 nonzero Fourier modes，独立 detector noise/gain 不依赖零模。原 active drift β=P|∇φ|² 对常量平移严格不变。将实际 generator 增设 local quadratic c2Pφ²（数学 tangent nuisance，不做物理新实验）。完整漂移
 b=Δφ−rφ−uPφ³/6+c2Pφ²+gβ+H e0.
令 y=x+s e0，投影 P 保留常量；扩散不变，原 noisy camera 对 y 和 x 完全相同。逐项展开得到 exact 参数 orbit
 r'=r+u s²/2+2c2 s, c2'=c2+u s/2, H'=H+r s+u s³/6+c2 s²,
g,u 不变。
这个 affine bijection 将真实 stationary path law 推前到新参数 stationary path law，因此每个原 noisy five-frame test 的 forward law（及 reverse law、方向差、KL）在该参数 orbit 上严格不变，实际上任意多帧和 lag 都成立。取 s=−2c2/u 可消去 c2，而 invariants 是
 rbar=r−2c2²/u,
 Hbar=H−2r c2/u+8c2³/(3u²).
所以原 fixed camera 动力学关于 c2 只能通过上述 invariants，不可把 c2 和 H 独立解释成可辨识 p amplitudes。
在 c2=0 的 tangent： (r∂H+(u/2)∂c2) F=0，
对真实 active amplitude g 再微分： (r∂g∂H+(u/2)∂g∂c2) F=0.
r=0,u>0 时 c2 对五帧一阶/混合 g c2 完整响应严格0；在 r≠0 的实际 finite calibrated parameters 两方向 rank 降1。Gaussian u=0,r>0 的 H derivative 和 gH derivative exact0。若 H 也作为 g-linear tuned field，以上 relation 可代入 chain rule；不能误把 r,H 的真实校准变化当作 p 观测。注意此为 finite-cutoff bare r，不是 RG mass counterterm 后的 renormalized r；不声称 actual critical bare r=0。

等价 generator Ward，D0=∂_{X0}， [L,D0]=(r e0+(u/2)Pφ²−2c2 φ)·∇，β commutator 0；detector [M_i,D0]=0。与 Cole-Hopf 不同，这是纯平移所以 mobility/noise commutators 也严格0。上述式为真正原物理不改变 camera 的 all-history negative control，不能仅通过有界 source test 的 c_col 与 H_col separation 宣称真实 p 非零。

## 4. 原物理 A 静态 signed second order 的 exact Ward variance reduction

依据 root 已证 true passive Hodge identity，实际物理 ε line b0+εB， B=V+∇χ1，
 K_A^[2](f,h)=E_μ[χ1 V·W_s], W_s true passive solenoidal projection of f∇h.
若以独立 potential H 或 c2 作 p，第一 stationary score 分别是 χ_H=X0, χ_c=(1/3)∫φ³ （偶被动 μ 下 mean0），故 translation Ward 给任意原 A observable pair 精确
 E_μ[(r X0+(u/6)∫φ³) V·W_s]=0，
括号正为 U_x=∂0U。对任意 scalar λ，
 K_A^[2]=E_μ[(χ1−λ U_x) V·W_s].
真实 χ1 的 minimum L² Ward subtraction λ*=E[χ1 U_x]/E[U_x²]=E[∂0χ1]/E[r+(u/2)∫φ²]，两次真实 Gibbs IBP、后者为 positive Fisher information。选择任何 λ 都不破坏 exact physical coefficient；利用 frozen high-only φ_G and w conditional trial 可降低 conservative norm。Gaussian u=0 的 U_x=m X0 正好删除 H linear score，印证此前 source 的 H_eff contribution exact zero。

在相同两份已经冻结 passive math Sobol 512-point rules，采用相同 fixed opposite-root energy coefficients w（不是新物理采样或 outcome steering），χhat=H x+φ_G,high+∫w，独立代数核对 U_x。下表仅 nominal mathematical quadrature:
 R3 .07608/.07364→.07052/.07028 (7.3%/4.6%)；
 R4 .11792/.11697→.09790/.09972 (17.0%/14.7%)；
 R5 .15181/.14488→.15196/.14492 (tiny worsening).
R5 直接最小 nominal norm reduction<.04%；原 H compensation H+w0 已经很小。这说明 Ward 除去 null coordinate 有真实理论价值，R3/4 modest norm reduction，但当前 R5 真 signed static bound 不因它立即通过。未重新挑选物理测试；任意 λ exact null 的证明独立于数值。不宣称这些 nominal sums 为真 Gibbs certified moments 或 actual RG p.

## 5. What remains
Actual physical p matching 需在 modulo Cole-Hopf、translation 及其它 camera-covariant coordinate commutator 的物理 2-jet 中识别真 RG eigenperturbation；retuning H 与 c2 不是独立方向。需从真实 finite-drive generator 做 uniform scaling of matched J,p, etc. 同一冻结原 movie 的 observable response 必须保留 state-dependent mobility and noise/density derivative, finite-lag true dynamics and all direct mixed terms. 当前 actual Hodge axes 已证明纯 j invisible by internal symmetry and pure p reversible，但非零 φ_G χ/RG p matching 与 physical g line 的 fixed drive higher-order 仍未证明。新 negative Ward 精确排除了一类虚假的 p/H/c 归因；没有 Gate D 或 θ 声称。
