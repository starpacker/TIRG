# 夜间并行轮 20：实际 χ 发散必需的随机 Schur feedback work；原五帧 KL 对真实 L² 弛豫的无指数矩上界

**Gate D OPEN。** 本轮将 ROUND19 的 deterministic mean positive Schur restoring 与**真实 stationary variance identity**联接，得到 actual critical candidate 必须支付的随机 feedback work 的定量发散界，而不是再次把 deterministic response 当成实际 conditional law。第二/三关直接针对原冻结五帧：证明若原实际稳态在物理 R² 帧间隔前已快速混合，则两相机 KL 都超多项式衰减；反过来原固定帧的幂律信息强制真实 full L² mixing clock 至少 ∼R²/log R。无需 exponent/weak-drive/高斯场或原 detector noise 更换；零新物理积分。

## Gate 1 — 实际 stationary χ 必须消耗随机 Schur 散射关联，strict work ≥.0023χ−.502

使用 ROUND19 在 deepest original mass τ∈[−.234,0] 的 actual regular slow candidate 下，β=.75 同时 high union H、剩余 low block L（含 q）对 **任意 deterministic real low history** 的平均直接 Schur 恢复 >.010。以不加权 f=1 steady moment caps，结论适用于任意 finite physical window 上的 deterministic time shapes（原 signed energy 已包含 initial/terminal，均为有利符号）。不假定 actual displacement deterministic。

令 A_t=Db(X_t) 沿真正原 stationary continuous trajectory，U(t,r) 为全实际 tangent propagator。对一个 unit real low Fourier observable e（特别 q），在有限窗口 [0,T] 末端设 e，反时参数 s∈[0,T]：
```
u(s)=U(T,T−s)* e,
∂_s u=A_(T−s)* u, u_L(0)=e, u_H(0)=0.
```
按原 same-complement high adjoint equation 消去 u_H(s)：定义真实 **random retarded low operator** R_ω，使
```
∂_s u_L=−R_ω u_L,
R_ω f(s)=−P_L A_(T−s)* P_L f(s)
 − P_L A_(T−s)* P_H ∫_0^s U_H,adj(s,r) P_H A_(T−r)* P_L f(r)dr.
```
此处 U_H,adj 为沿同一 actual background 倒读的 simultaneous high tangent，未独立重采样。原 forward high Schur operator 的 Hilbert adjoint，配合时间反射，恰是这个 retarded adjoint low operator。真实 background不逆转分布，只把积分次序倒过来，故对任意 deterministic f 的 real quadratic form 继承 ROUND19 的 mean coercivity：
```
< f, Rbar_T f > ≥ .010 ||f||²_{L²(0,T;L)},
Rbar_T=E R_ω.
```
这是确定性算子，故可对每个 realization 的 random u_L 应用这个确定性交叉形式；但 R_ω 自身不能换成其均值。

定义 S_T=E∫_0^T ||u_L||² ds 和真实 covariance work
```
C_T= E < u_L, (Rbar_T−R_ω) u_L >.
```
直接 real energy of actual random low tangent:
```
.010 S_T ≤ .5 + C_T
```
（精确端点 .5(1−E||u_L(T)||²)，取 .5 上界）。这把 averaging-vs-inversion 误差写成了可追溯的 actual power，不再是笼统“low history unknown”。

另一方面 original 826822c 共用 metric G=I−.24K 的 adjoint square completion 适用整个原 retained space，包括不稳定 bare low mass；在 high β=.75 其 damping κ_H=3.646153125，low coefficient≥−.234。忽略有利 quartic 项的 pathwise 能量积分给
```
κ_H*.76 ∫_0^T ||u_H||² ds ≤ .5 + .234 ∫_0^T||u_L||² ds .
E∫_0^T||u||² ds ≤ c1 S_T+c0,
c1=1+.234/(.76κ_H)<1.085, c0=1/(2*.76κ_H)<.181 .
```
这里不需要任何 amplitude uniform upper，亦不把随机定向切线 v 当独立。Actual stationary variance dissipation（even nonreversible）:
```
χ_e=V Var(e·X)
    = V Var(P_T(e·X)) +2∫_0^T E||∇P_s(e·X)||² ds .
```
This follows by d/dt E(P_t f)^2=−2/V E||∇P_t f||². Actual derivative propagation and conditional Jensen ∇P_s(e·X)=E[U(s,0)*e|X0] give integrated upper by E||u||² through stationarity. For each finite R, ergodic original Markov diffusion allows choose true physical T_R with Var(P_T(e·X))≤Var(e·X)/2. This is actual prediction-variance clock, not a first-shell engineering clock or assumed z. Thus
```
χ_e/2 ≤2(c1 S_T+c0),
S_T ≥ χ_e/(4c1)−c0/c1,
C_T ≥ .010 S_T−.5 ≥ **.0023 χ_e−.502** .
```
In particular true χ_q→∞ requires a diverging **low-tangent-weighted covariance work** of the averaged-vs-random eliminated dynamics; moreover C_T/S_T ≥.010−o(1). This does not require physical response-to-field susceptibility (which can differ from fluctuation χ in active model). It is a necessary result about genuine actual stationary fluctuation criticality. It holds for each low real Fourier mode under the same candidate moment assumptions; summing the actual HS tangent energies gives analogous aggregate covariance work over any low critical band.

**Direct no-go criterion:** a true upper C_T/S_T≤.010−ε uniformly for these original paths and a T_R long enough to reduce conditional prediction variance by half would yield S_T≤.5/ε and bounded χ_e. Vanishing true random operator fluctuations in tangent-weighted norm would suffice. Conversely even average Rbar positive does not exclude genuine criticality; covariance with the random tangent path is precisely what must be proved small or measured to diverge. If per-physical-time covariance work is uniformly bounded (another unproved property), C_T∼χ implies T_R≥c χ and candidate exponent z_pred≥2−η. 

### 明确随机项在谱上的可验证范围 

In the actual instantaneous low part, for a genuine infrared projection P_J, maximum integer index J≪R, the restricted fluctuation operator is the product of the low composite and active gradient:
```
|| P_J (A_LL−E A_LL) P_J||op
 ≤ (1/6)||P_{≤2J}(X²−z)||∞
      + 2|a| (J/R) ||P_{≤2J} DX||∞.
```
Exact by Fourier support; same norm for adjoint. z here unweighted stationary E||X||²; real translation invariance E DX=0. For standard critical field spectrum as in ROUND16, the active term on J=R^α is O_p(R^{−(5+η)/2}J^{4+η/2}), hence small for α<1/3 in the valid η range. If connected per-mode composite powers were ≤C χ/V, the potential term is O_p(J³ sqrt(χ/V)), small for α<(1+η)/6. These are conditional moment estimates, not proofs of actual X² self-averaging. The remaining true high-retarded Schur fluctuation is an operator kernel
K_ω(s,r)=P_L A_s^* P_H U_H,adj(s,r) P_H A_r^* P_L. For infrared-restricted block, deterministic Schur test of its centered kernel controls time L² op norm by sqrt(sup_s∫||δK||dr sup_r∫||δK||ds). A sufficient actual proof would bound this operator norm in the **tangent-weighted** path law, and bound energy carried by tangent outside the restricted band. Plain unconditional mean/variance or Poincare on a clamped high sample is inadequate. This explicitly localizes the remaining population debt; it does not replace actual criticality by deterministic mean stability.

## Gate 2 — 原固定读出五帧的 KL 上界只需 actual L² mixing 与普通矩，不需指数矩

Define original stationary full semigroup δ_R(h)=||P_h−Π||_{L²(ρ)→L²(ρ)}∈[0,1] (Π expectation). h denotes physical s lag, frozen h_R=.004 R². The original camera observes d=6 real components/frame, 5 frames (total m=30); let V_C denote its stacked latent signals in *physical X units*, whitened by original detector covariance, i.e. raw latent U_C=√R V_C. Original detector is iid standard Gaussian in these whitened raw coordinates. Fixed original per-mode detector variances >0, true uniform all fixed p moments E||V_C||^p≤C_p follow from original full radial moment bounds: no uniform exponential moments of raw U assumed.

For each frame quantize V_C in cube [-M,M]^d to bins side ε, one outside token; M≥1, ε≤1. True Markov stationary observation latent states at five separated frames. For any rectangle (one event per frame), joint law differs from product marginal by ≤4δ_R(h): split one cut at a time, past and future event conditional probabilities are bounded [0,1] functions of boundary states, so covariance ≤δ_R(h) by L² mixing. Same reverse movie and same product marginals. Thus total variation of forward and reversed **complete 5frame quantized latent movie** ≤ C (M/ε)^m δ_R(h) (alphabet ≤C(M/ε)^m), no false independence. Tail probability ≤C_p M^-p in either actual law.

Maximally couple the two quantized latent movies and disintegrate original full latent values in their respective cells. If matched and both within cube, norm difference squared ≤m ε²; all remaining bad event has joint probability ≤C[(M/ε)^m δ_R(h)+M^-p]. Hölder with p>2 and actual uniform p moments gives
```
W2²(law forward V_C,law reverse V_C)
 ≤ C_p [ε² + {(M/ε)^m δ_R(h)+M^-p}^{1−2/p}].
```
Couple through original Gaussian detector without altering it: joint convexity of Gaussian KL (or data processing forgetting the chosen latent coupling) yields exact I_C(h)≤(R/2)W2² of the physical V_C laws. Set M=δ^(-a), ε=δ^b, a=1/[p(1+m/2)], b=(p−2)a/2 (limit δ=0 independent). All three terms balance:
```
I_C(h) ≤ **C_p R δ_R(h)^γ**, γ=(1−2/p)/(1+m/2).
```
For m=30,p=4 choose γ=1/32; for p=8 choose γ=3/64. Constants uniform R under original actual polynomial moment bounds. This is an actual **five-frame true KL upper** at frozen h_R, no weak signal, no sign or perturbative assumption. It does not require positive lower density constants growing exponentially in R, because we use transport + Gaussian mixture instead. Also valid with rectangle α-mixing coefficient of actual latent camera process instead of full δ (change fixed constant); true camera memory directly controls bound.

There is no converse claiming I_A<I_B when both small. The theorem addresses full fixed-frame information relative to the actual clock; conditional B moment lower and original same-box ordering remain separate.

## Gate 3 — original h_R=.004R² 的幂律 time-arrow 强制真实 L² physical mixing clock 至少 R²/logR

If actual C has any true polynomial lower I_C(h_R)≥cR^-θ (θ finite on true family), above implies
```
δ_R(h_R) ≥ c' R^(-(θ+1)/γ).
```
In particular symmetric Dirichlet spectral gap λ_S implies actual δ_R(h)≤e^-λ_S h (by variance dissipation, applies nonrev). Hence necessarily
λ_S(R)≤[((θ+1)/γ) log R+O(1)]/(.004 R²).
Even independently of such a gap, actual semigroup operator submultiplicativity δ(t+s)≤δ(t)δ(s) means T_mix=inf{t:δ_R(t)≤1/2} must satisfy T_mix≥c R²/log R. Apply floor(h_R/T_mix) and take logarithms. Thus for a genuinely power-law original fixed five-frame time-arrow scaling, the **true full-system L² relaxation time exponent cannot be <2** (up to logarithms). If original fixed-drive family is uniformly rapidly mixing in physical units, then I_A,I_B≤C R exp(−c R²) and are superpolynomial small; even z_mix<2 with uniform half-life scaling forces superpolynomial. This is a rigorous original protocol obstruction independent of signal attenuation, detector tensor ranks or assumed Ising dynamic exponent.

Caution: full L² mixing clock may be slower than the separately measured soft critical autocorrelation clock Tξ; cannot replace one with the other. Nor does lower bound on clock alone establish θ_A,θ_B>0, IA<IB or Jp dominance. Combined with ROUND13 fixed engineering h vs physical Tξ normalization and ROUND19 deterministic restoring, it tells us exactly which physical mixing/correlation proof is needed before an observed information exponent can be a property of the same critical fixed point.

## Verdict

Original first gate now has quantitative actual χ-vs-random-Schur-work condition, not just a prescribed tangent inequality. Original second gate has full five-frame population upper in actual mixing variable, and third has necessary real L² clock exponent. **Gate D OPEN**: still need actual covariance work bound/existence of true criticality, actual frozen cross-scale signed B lower & A relative decay, independent critical clock and renormalized J² vs Jp. Zero new integration, no experiment redesign, no confirmation. Continue concentrating on covariance term and true high-composite susceptibility of ROUND16.
