# Full one-loop pure J²u 的 sharp-UV surface coefficient：图分类与低频有效项（正质量 OU weak jet）

本报告在固定正质量 normal-ordered formal weak Taylor 范围内补齐此前只计算 static score 余项的不足，仅针对 **正质量 m>0 的 Gaussian u=0 formal/analytic Taylor coefficient g²u**，原 fixed h=.004 和 pure J V_J=−2P(XKX)，f=|X_b|²,g_obs=|X_c|². Wick normal order remove independent uniform field/linear mass tadpoles as defined in earlier frozen-reference ledger. 只比较每个真实 high loop 的 original sharp retained momentum mask 与数学 outer-unmasked leading symbol (not another physical protocol), isolate O(1) outer surface coefficient. Bulk finite interior and actual u=1 critical evolution not determined. No new physical integrations.

## 1. Connected one-high-loop topology (causal stationary expansion)

Use causal OU perturbative response trees from t=−∞ for each of four exterior charges b,−b,c,−c. At order g²u there are 2 quadratic drift vertices (3-valent incl one retarded response leg each), 1 cubic drift vertex (4-valent). Four exterior leaves. Wick contractions give edges=(6+4+4)/2=7, nodes=3+4=7; any connected graph has exactly ONE loop. Disconnected non-vacuum components carry neutral exterior subsets. Since b,c nonparallel distinct, only neutral proper subset b,−b or c,−c; then product of stationary separate means cancels in antisym. Vacuum factors cancel; Wick normal order removes single-vertex tadpoles. Thus every connected high-momentum contribution has one independent high p flowing along unique cycle; every tree off-cycle has fixed low charge (sum of exterior subset). For loop |p|≫fixed exterior, each cycle vertex has exactly 2 high legs. One response leg per vertex implies:
 - 1 high response + 1 high field: linear high drift modulated by remaining low field(s);
 - 2 high fields, low response: high quadratic force entering low drift (additional low factor in quartic case).
A causally directed all-response high cycle vanishes (strict retarded ordering); every nonzero cycle includes at least one quadratic low force vertex. Therefore all such one-loop high diagrams can be grouped into deterministic conditional high covariance response (one low force), colored high force covariance (two), or third cumulant (three), conditional on the low path. High nonlinearities with ≥3 high legs cannot occur on a connected single cycle whose other edges carry fixed low charge. This grouping is exact at formal perturbative order, not an assumed Gaussian closure of true finite u.

## 2. Outer-mask leading symbol and time localization

Near original outer surface, all high momenta p+s with fixed low shifts s have K=K_p+O(R), q=K_p+O(R); pure J high-high low-output ordered coefficient −2K_p+O(R), high linear response −2g K_p M_x (because one low one high inputs), quartic high linear +(u/2)M_x² in stiffness (exact projection M_{x²}); quartic low force −u x M_yy/2. Here M_x=P_H multiplication by x P_H; M_{x²} compressed literal multiplication, not M_x². At leading symbol retain actual products/projections along high paths; surface loss depends all shifts. All relative symbol errors O(R^-1) times a 1/K leading per-p term give O(R^-3) per lost outer point, total O(R^-1), ignorable for O(1) surface coefficient. 
Each high retarded/OU covariance factor exponential at rate≳K_p. For deterministic covariance terms with one low force, high relative times are nonnegative and integrable scaled by K_p. Replace low fields at high-retarded times by co-located low fields in their Gaussian response expectation: Wick products of fixed low OU correlations e^{-q|t−s|} are Lipschitz in each time, and fixed low retarded factors e^{-q t}1_{t≥0} have integrable translation difference O(|δt|); integrations over outer low times (stationary past exponentially convergent) make this true across ordering boundaries. Subtracting co-located kernel costs one high lag ∫τ exp−cKτ /∫exp… =O(K^-1); for leading 1/K amplitudes error O(K^-2). This is a perturbative moment statement, not pathwise differentiating Brownian x. Endpoint boundary regions likewise measure O(K^-1), paid by low response integrals. Explicit g² linear memory/noise needs one further term below.

For (g,u) two-force noise, one force active O(K) and quartic O(1), 2 high covariance legs K^-2 and time integral K^-1 => O(K^-2); for length3 noise extra high insertion O(K) times high response K^-1 or quartic O(1) smaller; at order g²u at least one quartic factor gives O(K^-2). Three-force cumulant has 3 high covariance legs K^-3, 2 time integrals K^-2, two active factors K² ⇒ O(K^-3). No O(1) OUTER boundaries from these, even if full bulk lower moment contributes. Need regular low perturbative time contractions (guaranteed at positive-m OU). Not yet a formal exhaustive theorem for any non-Gaussian physical finite drive.

## 3. Linear g² memory/noise and fluctuation correction

For internal pair p,q=a−p, Q_H=q_p+q_q, C_a=−(K_p+K_q), C_p=−(K_a+K_q), C_q=−(K_a+K_p). Exact linear memory transform and noise:
 Σ_a(z)=2g²Σ C_a(C_p/q_q+C_q/q_p)/(Q_H+z),
 D_add=2g²Σ C_a²/(q_p q_q Q_H).
Let ℓ=−Σ'_a(0). Constant Σ(0) is diagonal gradient drift; with quartic u and scalar diffusion, changes reversible potential only, hence its weak u antisym exactly zero (all stationary+gap placements). First derivative mobility (1+ℓ)ẋ=...; diffusion change D_add−2ℓ. Exact 
 D_add−2ℓ=2g²Σ S[(K_p−K_q)^2−2K_a Q_H]/(q_p q_q Q_H²), S=K_p+K_q.
Each high term O(K^-2), so leading O(1) surface cancels (not D_add alone). Exact higher-frequency memory/negligible boundary argument per pair: Σ(z)=M Q_H/(Q_H+z), M=O(1) incl g² coefficient. After Σ(0)−ℓ z, remainder ≤C min(|z|²/Q_H², |z|/Q_H) on imaginary axis. OU covariance linear response kernel ≤C|G0|³ times remainder gives O(logQ_H/Q_H²) uniform t, response resolvent G0² remainder has fast exponential residue O(Q_H^-1) with time L1 O(Q_H^-2) plus slow poles O(Q_H^-2). Colored noise D(ω)=D(0) Q_H²/(Q_H²+ω²), D(0)=O(Q_H^-1); covariance error O(Q_H^-2). Fixed-h low quartic insertions are integrable Wick products, so such errors vanish in weighted outer boundary sum. Mobility changes quartic drift by +uℓ :X³:/6, outer ℓ surface −2g²π|a|/9 (single shift). This term must be retained.

## 4. Effective gu low quadratic boundary

Exact instantaneous Gaussian high covariance expansion at leading symbol:
 C_H(x)=(1/K)[I−2g M_x−u M_{x²}/(2K)+4g² M_x²
           +(gu/K)(M_x M_{x²}+M_{x²}M_x)+...].
For two-vertex deterministic loop (gu), active low force times covariance u gives +gu S_H quadratic; quartic low force times covariance g gives +gu S_H quadratic. On output a with low inputs j,k, outer correction first A_a=−π|a|/9, second B_k=−π|k|/9 (sym inputs), coefficient
 **δC_{a;jk}=−π/18(2|a|+|j|+|k|)** at g u after local common coefficient 2S_H removed.
This is exactly from two-shift UV loss theorem (unmasked minus retained); low effective quadratic vertex derivative with remaining g computes g²u arrow. Independent exact low finite-h coefficient intervals original m=2.974 total **[−1.889491,−1.889466]×10^-6**, matched m similarly negative. Static full-field score ∂u s1 alone differed (needs current and marginal static derivative) and is NOT the whole vertex.

## 5. Direct three-vertex cubic boundary plus mobility

From covariance gu term into active low force −2gK: two ordered products M_x M_{x²}, M_{x²} M_x, each −2g²u/K; from covariance g² term into quartic low force −u x/2: −2g²u/K. Common local −6g²u S_H cubic drift is scalar gradient, no first-order time arrow. Outer loss of ordered high shifts {0,s,t} rigorously π/18(|s|+|t−s|+|t|) (previous multi-shift theorem, no equidistribution). Therefore positive cubic boundary coefficient from missing high points, after sym input j,k,l summing to a:
 d_a^cov =π/27[4Σ|j|+3Σ|a−j|+6|a|] (sum over three inputs).
For output b, inputs b,c,−c gives π/27(10|b|+8|c|+3(|b+c|+|b−c|)); output c swap. Difference d_c−d_b=2π/27(|c|−|b|). Mobility from §3 adds d_a^mob=−π|a|/27, hence net output difference **π/27(|c|−|b|)**. Diagonal diffusion surface zero in §3.

At base OU, cubic output-dependent drift d_i ∑_{j+k+l=i} X_j X_k X_l contributes to centered b/c power antisym first-order:
 F=48 I(2q_b,2q_c)/(q_b q_c (2q_b+2q_c)) (d_c−d_b),
 I(a,b)=(e^{-ah}−e^{-bh})/(b−a).
This follows exact stationarity identity for f g centered rank4, direct cubic lag term, and 12 d_i S_i S_other contraction. For m=2.974,h=.004, net isolated cubic+mobility outer coefficient ≈+1.006265×10^-7. This opposes but is much smaller than gu quadratic boundary above.

## 6. Pure J zero-mediated low channel (not β zero-input exclusion)

For pure J, zero input is allowed, so alongside b±c direct nonzero triads there is a two-zero-triad channel coupling powers via z=X_0. Normal-order base f_i=S_i−s_i, s_i=1/q_i, a_i=2q_i, s0=1/q0. Denote ordered quadratic low coefficients A_i=C_i(0,i), Γ_i=C_0(i,−i); V f_i=4A_i z(f_i+s_i), Vz=2Σ Γ_i f_i. Exact weak stationary moments m_i=E[z f_i]^[1]=(2Γ_i s_i²+4A_i s0 s_i)/(q0+a_i), μ2(f_b f_c)=4(A_b s_b m_c+A_c s_c m_b)/(a_b+a_c), μ1(z f_b f_c)=0 by Gaussian Wick independence. Complete order g² zero-mediated antisym:
 F0=(e^{-a_c h}−e^{-a_b h}) μ2 +4[A_c s_c m_b I(a_c,q0)−A_b s_b m_c I(a_b,q0)]
     +8[A_c Γ_b s_c s_b²−A_b Γ_c s_b s_c²] I2(a_c,q0,a_b),
 I2 exact ordered two-convolution integral.
At m=1 base A_b=−18,A_c=−45,Γ_b=−36,Γ_c=−90 gives +1.34702300576695e−5, precisely the difference between prior full 9-mode pure J answer and sum of two nonzero triads. Thus cannot omit zero-mediated.

For gu quadratic boundary δA_i=−π|i|/6, δΓ_i=−π|i|/9 from §4 (output/in two zero triads). Exact rational polarization using zero_channel.py:
m=2.974 derivative [−4.01338e−8,−4.01268e−8]; matched m [−3.99827e−8,−3.99756e−8]. This is additional same-sign boundary piece, separate from nonzero-triad low kernel. Constant uniform-field part removed by normal ordering (gradient field at u=0 generates no additional mixed first-order arrow in nonzero camera). 

## 7. Formal outer coefficient synthesis (independently audited) and limits

Graph grouping §1 identifies all one-loop high vertices in connected normal-ordered formal weak jet; independently audited time-localization/error argument §2–3 implies the OUTER sharp boundary coefficient (not full g²u bulk) is A+B derivative + cubic/mobility + zero-mediated. Exact rational interval at m=2.974 [−1.828999,−1.828966]×10^-6, and static-matched m [−1.850883,−1.850850]×10^-6. Surface means difference between original pathwise retained masks and unmasked outer-leading symbol, using same loop routing; shifting routing by fixed integer shifts leaves sphere integral of support function unchanged (∫n·s=0). Different subleading bulk terms are not assigned to these surface coefficients. All jointly treated outer pieces have specified signs. This is a rigorous formal outer-boundary component audit, not a strict entire weak jet proof. Other finite internal low/intermediate momentum sums, high symbol subleading bulk, actual u>0 stationary tangent, p/J critical scaling and full original Gate D remain unpaid. No physical integrations; no gate changes.
