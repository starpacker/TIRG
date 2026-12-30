# 夜间并行轮 22：两隐藏均值的临界信息容量饱和；原五帧弱信号检测成本上界及依赖长时率下界

**Gate D OPEN。** 本轮有两条完整条件性定理：原实际 regular slow family 若真实隐藏力风险有界或次幂增长，则两个隐藏路径标量即达到 .5 logχ 的全隐藏信息容量；而原 noisy five-frame KL 若真实为幂律且 raw signal polynomial shrinking，则实际最优独立检测成本与 KL 倒数同阶，且可用真实 L² mixing 控制的依赖电影达到指数误差和 long-time KL 下界。它们并不填补真实临界性或 θ 实测缺口。原模型、噪声、帧距不变，零新增积分。

## Gate 1 — 真正 hidden q reconstruction at near microscopic precision，不需要给全部历史无限观测

原 stationary actual q=m+W, S=Var q, χ=VS, regular slow candidate S→0,χ→∞，标准化 Z=W/sqrt(S) 的 marginal density f_R 在 L¹ 收敛至某概率密度（正则 scaling in previous 272f/e349f1b）。记 actual q drift variance budget
```
B_R=1+ V E b_q² =1+D_force + I_m/V .
```
This stationary equality uses marginal zero flux and orthogonality of conditional residual; no Gaussian approximation. Assume **B_R=o(χ)** (includes bounded actual D_force, but such population upper not yet proved). For each fixed sufficiently large physical T choose original actual nonzero-mode history η_[0,T], two exact hidden averages
```
A_T=T^-1∫||η_s||² ds,
B_T=T^-1∫[a||Dη_s||²−∫η_s³/18] ds,
p_T(x)=τx+x³/18+A_T x/6−B_T .
```
ROUND11 (32188f0) proved for actual regular slow candidate at deepest τ≥−.234,
P( avg J0 ≤ .025)→0 for every sufficiently large fixed T; J0=τ+||η||²/6+q²/24. Not a result for arbitrary growing horizons. Here average q²→m² in probability from actual stationarity and S→0. Thus on event with probability→1,
p_T'(m)=τ+A_T/6+m²/6≥.025−o(1), and choose deterministic small r>0 using bound on m to ensure p_T'≥.01 for all x∈[m−r,m+r]. Let qhat_T be exact monotone cubic root clipped to this interval (use closer endpoint if root outside; choose m if derivative guard fails). q0 lies in interval with prob→1. Decoder depends ONLY on two actual hidden averages (and known frozen τ,m). No q or future truth fed to decoder.

The stronger micro error follows from actual SDE itself: for fixed T,
```
E |q_t−q_0|² ≤ 2t² E b_q²+4t/V ≤ C_T B_R/V ,
p_T(q0)=−(q_T−q0)/T + sqrt(2/V) W_T/T
         +T^-1 ∫ [p_s(q0)−p_s(q_s)]ds.
```
Here p_s uses instantaneous hidden inputs. On actual fixed path-window cap of q,A (uniform moments and arbitrary polynomial good tail from a27605f/ROUND12), p_s Lipschitz on relevant q interval with fixed constant. Thus E[|p_T(q0)|² 1_good]≤C_T B_R/V by above SDE, Cauchy and Brownian variance. Good includes monotone root guard, q0 inside interval and cap; bad probability o(1) suffices. On good, clipped root error≤100 |p_T(q0)|. For any a_R→∞ with a_R sqrt(B_R/χ)→0,
```
P(|(qhat_T−q0)/sqrt S| > a_R sqrt(B_R/χ)) ≤ o(1)+C_T/a_R².
```
It is not claimed unconditional MSE=O(B_R/V) because bad root windows have no sufficiently fast rate. High probability precision is enough for next sharp entropy conclusion.

**Remove spurious uniform density cap assumption:** f_R→f_* in L¹ implies uniform integrability; for any M_R→∞, P(f_R(Z)>M_R)→0 (split f_R−f_* and large f_*). Under product law of Z and (A_T,B_T), event
```
E_R={|Z−(qhat_T−m)/sqrt S|≤δ_R, f_R(Z)≤M_R},
δ_R=a_R sqrt(B_R/χ)
```
has probability ≤2 M_R δ_R, since conditioned on any independent decoder target the restricted actual density ≤M_R. Under true joint law event probability→1. Choose a_R=M_R=exp(sqrt(log(χ/B_R))) when ratio diverges. Binary relative entropy lower gives
```
I(Z;(A_T,B_T)) ≥ (.5−o(1)) log(χ/B_R).
```
ROUND08 (9f05578) actual full hidden future conditional Fisher upper gave I(Z;η_[0,T])≤.5 log(2π e χ k_q) uniformly for arbitrary T, k_q bounded. Data processing now sandwiches:
```
(.5−o(1)) log(χ/B_R) ≤ I(Z;(A_T,B_T))
 ≤ I(Z;η_[0,T]) ≤ .5 logχ+C.
```
Thus **if B_R=χ^o(1)**, in particular actual D_force bounded above uniformly (population not yet proved), both two-statistic hidden information and complete hidden future information equal (.5+o(1))logχ, for a sufficiently long **fixed physical T**. Resolution reaches noise-floor order V^-1/2 up to subpowers. If B_R grows like χ^ν for ν<1, lower coef (1−ν)/2. This is a near-sharp actual hidden capacity theorem in the very same original dynamics, not an argument for criticality from a finite simulator. If true criticality exists with bounded conditional risk, any proposal in which hidden composite histories carry o(logχ) about q is excluded. Original noisy 3-mode camera at fixed budget under standard soft-signal scale (η≥0) has bounded / vanishing information about that label, but **state-label information is not time-reversal KL**. Gate1 actual D population risk, true covariance-work and high-composite susceptibility bounds still missing (ROUND15/16/20).

## Gate 2 / 3 — true weak-raw-signal Gaussian noisy movie: KL, Hellinger, Chernoff & LLR variance uniformly same order

Let original forward/reverse stationary five-frame film laws P_R,Q_R of either camera. Standardize each detector covariance (whitening); actual raw latent amplitude ε_R has polynomial upper ε_R≤C R^-a for some a>0 (true η>0 regular static scaling would give this). Let normalized latent array U_R have all fixed probability p moments bounded uniformly on candidate family (explicit needed extra assumption; no exponential normalized moments needed here). Thus observed Y=ε_R U_R+G, fixed independent unit Gaussian detector. Q_R exactly P_R composed with movie reversal involution, original detector law symmetric. All observed Fourier means zero by translation. Suppose actual I_R=D(P_R||Q_R) has a positive polynomial lower (c R^{-θ}) for some finite θ (not yet proved). We now establish real information-to-detection equivalence under these assumptions, rather than assuming quadratic likelihood asymptotic from unknown weak-drive expansion.

Use a reversal-invariant latent cutoff event ||U_R||≤R^(a/2) (constant factors harmless). Tail probability δ_R and all any-fixed-moment weighted tails are superpolynomial by sufficiently high standardized p. Conditional P_good,Q_good are reversals, bad components likewise, with equal δ_R. Good raw signal support radius ≤C R^-a/2→0. For standard Gaussian reference φ and likelihood ratio l(y,x)=exp(y·x−||x||²/2), on central observed cube/ball ||y||≤sqrt(K log R) (choose fixed K large) all good ratios 1+o(1) uniformly. Bad term weight δ_R·p_bad/φ≤δ_R exp(||y||²/2) (pointwise max over x), hence superpoly central for arbitrarily fixed K. Thus **actual untruncated p/φ,q/φ both 1+o(1) on central**, regardless of hidden-path correlations.

Pay tails for actual KL density pointwise by convexity of a log(a/b)−a+b under the common mixture decomposition. Good Gaussian mixtures with uniformly vanishing bounded shift: tail divergence beyond sqrt(K logR) ≤arbitrarily high inverse power by selecting K. Bad total KL weighted by δ_R bounded via Gaussian transport: couple bad latent movie with its reversal, squared difference≤4ε_R²||U_R||² (reversal norm preserving). Thus δ_R D(P_bad||Q_bad)≤2ε_R² E||U_R||² 1_bad, superpoly. Hellinger tail ≤.5(P+Q) tail and similarly superpoly. This is a direct uniform tail proof for original noisy films, not an assumption of uniform likelihood ratio globally.

Let Z_R=log(p/q). For actual zero-mean latent, Jensen p/φ,q/φ≥exp(−.5 ε_R² E||U_R||²); pointwise upper ≤exp(||y||²/2), hence |Z_R|≤.5||y||²+C ε_R² globally. Its squared moment on tail negligible to any requested polynomial order: good Gaussian shifted by ≤o(1) gives tail moments, bad weighted moments controlled by uniform actual p and δ. On central Taylor gives respectively KL density ≈.5 φ (p/φ−q/φ)^2, squared-root half-distance ≈.125 φ (same square), and P-or-Q LLR second moment ≈φ (same square). Taking K large compared to actual polynomial θ yields rigorously:
```
H²(P,Q)=1−∫sqrt(pq) = (.25+o(1)) I_R,
E_P Z_R=I_R, E_Q Z_R=−I_R,
E_P Z_R²=E_Q Z_R²=(2+o(1))I_R, Var_{P,Q} Z_R=(2+o(1))I_R.
```
Chernoff min at s=1/2 **exactly** by reversal involution and log convexity of ∫p^s q^(1−s); C_R=−log affinity=(.25+o)I_R. This result requires unknown true polynomial I_R lower and candidate shrinking raw signal/regular moment conditions; it does not estimate actual I_R or sign of θ.

Thus for N independent original film restarts, equal-prior error target δ∈(0,1/2), Pinsker lower N≥2(1−2δ)^2/I_R, Bhattacharyya upper error≤.5 affinity^N, hence **N_opt=Θ_δ(1/I_R)**. If actual power I_R~R^-θ, each independent reset block takes actual measured correlation time scaling R^z and initialization accounted within that cost, detection time Θ(R^(z+θ)). This closes the difficult *attainability* implication for such true signal family, not the actual critical exponent gate.

## Gate 3 — dependent original continuous movies: exponential block-test success & independent lower bound on long-time KL rate

Take disjoint original five-frame windows of duration T_b=4h_R separated by physical gap g_R with actual full-state semigroup δ_R(g_R)=||P_g−Π||≤1/2 (round to an allowed integer multiple of original sampling cadence if needed; sampling within window unchanged). This only describes a mathematical classifier using selected frames; no run or new protocol. At fixed R, full latent path block including detector noises is a stationary Markov chain of blocks. Its transition K after the gap, and reversed original law transition, both have centered L² op norm≤1/2: conditional expectation of next block given its initial state contracts L², actual gap semigroup has δ≤1/2, previous block end-state conditioning is also a contraction. Reverse underlying P_g^* same norm. This rigorously retains within-block memory and arbitrarily dependent observations; no iid shorthand.

Clip each actual **observable** single-block log likelihood ratio to [-1,1], Z^c. Reversal flips it; above central+tail argument gives under P,Q means ±(1+o)I_R and variance ≤C I_R. Bounded centered F=Z^c−E Z^c has |F|≤2. A simple proof of exponential concentration for this actual dependent block chain is included to avoid only Chebyshev/log penalties:
```
D=e^(sF/2), Π constant projection, r=1/2.
||DKD|| ≤ ||D[Π+r(I−Π)]D|| .
```
Indeed for any u,v, separate mean and centered contributions of K and use Cauchy in two-component direct sum, giving the quadratic form bound by positive self-adjoint comparison. Write comparison as rD²+(1−r)|D1><D1|. Relative to constants vs orthogonal complement, its top-left entry A=r E e^(sF)+(1−r)(E e^(sF/2))² lies in [1,1+C s² Var F] by mean-zero/Taylor. Offdiag norm≤C |s|sqrt(Var F). Complement op norm≤r e^(2|s|)+(1−r)||D1−E D1||²≤.75 for a fixed small s0 and |s|≤s0. For vectors a·1+v, Young cross 2b|a|||v||≤4b²|a|²+.25||v||² gives full op norm ≤1+C' s² Var F. Using exact Markov chain mgf
E exp(sΣF_i)=〈D1,(D K D)^(N−1)D1〉≤ exp(C'' N s² Var F).
This proof is valid nonreversible and does not assume independent blocks. Under Q take small fixed positive s; under P negative s. Since |mean Z^c|≈I_R and Var≤C I_R, sign of Σ Z_i^c yields both error probabilities ≤exp(−c N I_R). Therefore original dependent-film detection achievable with O(1/I_R) selected blocks and elapsed time O((T_b+g_R)/I_R) **without logN penalty**. For g_R=O(τξ), T_b≈c τξ independently established, reproduces desired O(τξ/I_R) upper. If actual full L² mixing is much slower than soft clock, explicit extra gap cost remains.

Also for actual continuous recorded movie law over N such blocks, consider observable event sign ΣZ^c≥0. Under P its probability tends1, under reversing Q ≤e^(−c N I_R). Binary relative entropy lower yields D_full_record≥(1−e^-cNI)c N I_R−log2 (data processing from all recorded frames). Divide elapsed time and limit N→∞ at fixed R: **actual long-time observed KL rate liminf ≥ c I_R/(T_b+g_R)**. This is independently derived lower, not an equality from finite block KL. Still no general dependent-record optimal lower detection time or upper on κ from a finite-block KL; memory can carry extra information. Actual z, θ, I_R asymptotic and mixing envelope are unproved in original family. Thus this closes a mathematical detection-cost implication given true population scaling, not the original physical Gate D.

All three original gates OPEN; no new physical trajectories, confirmation set remains sealed, physical noise/frame scheme and original zero-field path unchanged. Next focus actual force upper/covariance population or rigorous critical existence, and original signed KL power comparison; detection theory no longer merely assumes iid or Chernoff-KL equivalence under regular observed scaling.
