# 夜间并行轮 45：严格 active-only 隐藏时间箭头；保留完整低历史和全场端点后仍有桥内不可逆 KL

**Gate D OPEN。** 0 新物理积分。ROUND44 的 hidden causal prediction transfer 在平衡也可非零，所以本轮改攻真正主动不可逆量，构造原 Galerkin path action 的确定性 high-loop 三阶有限差分，严格证明实际低历史遗漏的不可逆 KL 有正的、随物理时间累积的下界。此 proof 不假设高低路径独立或临界性，不将 microscopic hidden background 误记成奇异临界指数。

## 2/3. 原完整路径 time-reversal log likelihood 及高 loop 变换

P 为原 finite R stationary 3D full path on physical interval [0,T]，P^r 为其整路径时间反转（所有原量 time-even）。正 stationary density ρ，additive diffusion 2/V。令 U 为原 conservative potential，b=−∇U+aP|DX|². 标准同 diffusion likelihood（或与 Lebesgue-initial Brownian reference 的 localized Girsanov 比较，Stratonovich 反向换号，其余 div b、||b||² 时间积分相消）：
  A(X)=log(dP/dP^r)(X)
     =log[ρ(X0)/ρ(XT)]+V∫_0^T b(X_t)∘dX_t.
Full finite-time KL finite by true EPR upper. Stationary finite R smooth additive diffusion and nonexplosion ensure local likelihood equivalence, remove compact stopping. All frame cadence or noise unchanged.

取 deterministic retained spatial Fourier loop φ_t，C¹ 或 smooth piecewise in t，φ_0=φ_T=0，support entirely in original high modes outside fixed cube β≤.30. Shift X→X+εφ 保持 low continuous path AND full endpoints exactly. It also keeps all other unshifted Fourier projections through the interval. Because endpoints fixed, ρ and conservative potential terms cancel under shift, leaving polynomial degree≤3 in ε by additive deterministic finite-variation shift of Stratonovich action:
  A(X+εφ) = A(X)+ε B1(X)+ε² B2(X)+ε³ B3,
  **B3=V a∫_0^T <|Dφ_t|², dot φ_t> dt.**                   (1)
P projection disappears in pairing since dot φ retained. The first/second terms may include true stochastic hidden paths, but the cubic coefficient is deterministic. Stochastic integral identity valid on common full-measure set for finitely many shifts: deterministic finite variation perturbation, shifted laws equivalent under the actual drift likelihood. Third finite difference
  A(X+3εφ)−3 A(X+2εφ)+3 A(X+εφ)−A(X)=6 ε³ B3
does not depend on state, original low history or observation noise. This is active-only (a=0 identically zero), unlike ROUND44 force prediction entropy.

## 2/3. Explicit high wave-packet loop with |B3|>a·7×10^−9 independent R

Physical spatial average normalization, V=R³. Smooth real even nonnegative Fourier bumps A_u,A_v, bounded by1:
- A_u supported near ±.4 e_x radii .05, =1 on inner radii .03;
- A_v supported near ±.8 e_x radii .13, =1 on inner radii .11.
Both retained unit sphere and outside cube β≤.30, disjoint. u=V^-1 Σ_p A_u(p/R)exp(ip·x/R), v analogous. Actual physical gradient band≤1 gives norm² O(1/V), sup, D, K uniform. These are mathematical translations only, never used to drive new physical experiment.

Define C1=<v,|Du|²>, C2=<u,Du·Dv>=−.5<u²,Δv>.
  V(C1−C2)=V^-2 Σ_{p,q} A_u(p') A_u(q') A_v(p'+q')
                [−p'·q'−.5|p'+q'|²],  p'=p/R.
Opposite-sign u bumps sum near 0 and A_v=0. Same-sign pair has p'·q'≥.12, |p'+q'|²≥.49, coefficient ≤−.365. Each .03 inner bump has count/V>.0001 eventual (continuum volume .000113097), all same-sign inner pairs hit A_v=1. Hence **V(C1−C2)<−.36·2·(.0001)^2<−7×10^−9**. All other nonzero terms negative; no cancellation. uuu, vvv and uvv triads impossible by center sum and total support radii (for uvv min center magnitude .4 > .05+.13+.13=.31). Only uuv triads remain.

Take φ_t=x(t)u+y(t)v, temporal rectangle in (x,y) space: (0,0)→(1,0)→(1,1)→(0,1)→(0,0), smooth ramps along edges in each quarter interval. Then ∫x² dy=1, ∫2xy dx=−1, so ∫<|Dφ|²,dotφ>=C1−C2. In (1) get |B3|≥a_min c_w, a_min=.31176,c_w=7e−9. No dependence on T except temporal ramp speed; fixed T>0 always valid.

## 2/3. Uniform true path-shift total variation budget

Let P_ε=law(X+εφ) on full path with same endpoints. Drift of shifted process Y is b(Y−εφ)+ε dotφ, original initial same. Actual small-shift Girsanov as ROUND44 (localized compact, no explosion, volume Q tail ensures finite small-ε exponential moments) gives
  D(P_ε||P) = (V/4)E_P ∫ ||b(X)+ε dotφ−b(X+εφ)||².
Every actual moment here is under original stationary P. Smooth retained φ has ||φ||₂²,||Dφ||₂²,||Kφ||₂²,||dotφ||₂²≤C_T/V and uniformly bounded sup, D sup. Expand drift:
  b(X+εφ)−b(X)=ε(−9K+t)φ
     −P[ε X²φ/6+ε² Xφ²/6+ε³ φ³/18]
     +aP[2ε DX·Dφ+ε²|Dφ|²].
True spatial translation E X⁴=Q≤59.38, E X²=z≤7.71, E|DX|²=G<.55, so e.g.
  E||X²φ||²=Q||φ||²≤C/V,
  E||Xφ²||²≤z||φ||∞²||φ||²≤C/V;
analogous gradient product, pure terms. Thus for |ε|≤ε0,
  **D(P_ε||P)≤M_T ε² ; TV(P_ε,P)≤C_T|ε|**,           (2)
constants independent R. No high mixing/localization-in-state approximation. Even though loop has high wave packet, Pε is only a mathematical translated distribution; it does not purchase or integrate a new physical trajectory.

## 2/3. Strict true conditional hidden KL after observing low path and both full endpoints

Let O denote any observation of original path left invariant by the above high loop: at least low entire continuous path and both full state endpoints, optionally all Fourier projections outside loop supports. Set Q=P^r, Ψ=P_O Q_{X|O} (keeps actual observed marginal but reversed conditional path law). Conditional KL loss
  d_hidden = D(P||Ψ)=D(P||P^r)−D(P_O||P^r_O)≥0
is exactly the hidden time-arrow missed by O. Since P,P^r equivalent, observed marginals equivalent, log conditional likelihood
  ell(X)=log(dP/dΨ)=A(X)−log(dP_O/dP_O^r)(O(X)).
All shifts preserve O, so the third difference of ell is deterministic 6 ε³ B3. Pick ε>0 fixed such that 3ε≤ε0, 6 C_T ε≤1/2. Let r=(3/8) ε³ a_min c_w>0. At least one of ell(X),ell(X+εφ),ell(X+2εφ),ell(X+3εφ) must exceed r in absolute value, since 8r<|6 ε³ B3|. By TV (2),
  1≤4 P(|ell|>r) + Σ_{j=1}^3 TV(P_{jε},P)
   ≤4 P(|ell|>r)+1/2.
Thus P(|ell|>r)≥1/8. For equivalent laws P,Ψ,
  E_P(1−exp(−ell/2))² = 2(1−affinity(P,Ψ))≤D(P||Ψ) .
On |ell|>r the square is ≥(1−e^−r/2)². Therefore
  **D(P||P^r)−D(P_O||P^r_O) ≥ c_T=(1/8)(1−e^−r/2)²>0**,           (3)
uniform eventual R, any τ of original window, a original fixed nonzero. Proof solely deterministic finite difference + true translation moments + KL-Hellinger; it does not need differentiability of observed likelihood or conditional posterior, and avoids an unsigned linear-response cancellation. The conservative drift and true stationarity density terms were removed exactly by endpoints. If a=0 there is no positive c_T from this proof, as required for passive reversible model.

### Linear physical-time accumulation, even with all low continuous observations

For record [0,nT], additionally give observer full states at jT and all low continuous histories. Under both P and P^r (stationary Markov full diffusions), bridge law conditioned on all endpoints factors interval by interval; conditioning each interval's low path preserves this product of conditional kernels. Exact conditional KL chain adds losses, each with original stationary single-interval distribution. Thus
  **D(P_[0,nT]||P^r_[0,nT])−D(P_L,[0,nT]||P^r_L,[0,nT]) ≥ n c_T.**       (4)
The subtraction for low-only is ≥ subtraction for augmented endpoints. Original A or B sparse noisy movie is an independent observation of low modes, hence KL no larger than full low continuous path at same duration. Consequently original microscopic hidden time-arrow loss on an original five-frame physical duration growing as R² is at least order physical duration (choose T fixed), irrespective of whether low criticality exists. This is a lower for full-versus-observed loss, **not** either observed KL lower, not strict IA<IB, and not volume-normalized singular EPR: (3) uniform constant is a hidden microscopic loop background, can be very small. It cannot establish Jp dominance or two distinct positive θ. This genuinely distinguishes ROUND44 equilibrium-capable causal transfer floor from active-only time reversal.

## 1/3. Actual bridge innovation even with all other continuous trajectories and target endpoints

ROUND44 path-shift score also allows a deterministic high direction e in a *two-sided* time bump θ, θ=0 at t0−T,t0+T and θ=1 at t0. Condition on all other Fourier mode histories (past and future), the target mode's path outside [t0−T,t0+T], and its endpoint values. All conditioning preserved by shift. Full martingale score over the two-sided interval:
  Z=sqrt(V/2)∫ (θ'e−θ Db e)dW, 
  E Z²/V≤.5∫(θ'²+2 C_e θ'θ+B_e θ²).
Cross term exactly zero since endpoints both zero; ROUND42 B_e≤b²,b=9k+1.315. Choose symmetric hyperbolic sine rise/fall from endpoints to midpoint. This minimizes each segment integral and yields
  **I_{e,bridge}/V≤b coth(b T)**,
average conditional Fisher at midpoint. Terminal conditional score IBP with arbitrary bounded test in all invariant observed histories, conditional Cramer–Rao:
  E Var(ψ_e(t0)|all above histories)≥1/[V b coth(bT)].
If also auxiliary independent Gaussian readout at midpoint, Fisher exactly adds its precision as ROUND42. Thus even complete real-space temporal bridges with other modes known cannot reconstruct a target soft mode below thermal scale; for large physical gaps bound approaches 1/[V(1.315+9k)]. This is intrinsic physical bridge posterior error, not claimed lower bound on a numerical bridge integrator's truncation bias. Neither conditioning future observations nor smoothing eliminates thermal innovation; any proof of original frozen I_C must actually integrate such hidden bridges.

**判决**：本轮 establishes true active-only hidden path loss with deterministic loop and bridge innovation. Gate1 original true critical restoration/ξ, Gate2 same-family observed finite-gap KL ordering, Gate3 independent clock and J²/Jp singular competition still unclosed. Do not reinterpret an actual hidden active background as Gate D PASS. 0 new physical integrations, confirmation sealed, no Phase04.
