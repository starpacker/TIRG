# 真实 R3冻结 A closure 的非多项式 quartic/full passive transport 精确抵消与严格费用

范围：同原 actual finite R3 continuous Galerkin, actual r,u,g,H、全部隐藏 Fourier modes 与冻结 A source f=X_aX_c,h=X_-b²。此前严格 aggregate polynomial interval≈±413.35。此处试图消除 degree6 主导项，不使用旧经验矩、更无新增物理样本，不改 .004 或确认。结论为精确合法 cancellation，但可严格支付的 residual **并未改善原界**。

## 1. Homogeneous quartic flow 的合法 C² Poisson transport
实际 U4=(u/24)∫φ⁴, G=∇U4=(u/6)P_Rφ³；Φ_t solution dotX=−G(X)。真实 sharp projector 保留，U4 convex homogeneous4。Z(X)=||X||², Q=∫φ⁴≥Z², α=u/3。
 dot Z=−uQ/3≤−α Z², r_t=||Φ_t||≤r0/(1+αr0²t)^1/2.
J=DΦ_t contraction by H4=∇²U4≥0。有限 R polynomial derivatives bound ||D³U4||≤C3||X|| (real evaluation norm sqrtN, C3=uN suffices). Variation equation yields
 ||D²Φ_t||≤ ∫0^t C3 r_s ds ≤ 2C3/(α r0) [sqrt(1+αr0²t)−1].
Frozen real closure W=Re(f∇h) (or sym actual cubic orbit average, same expectation) gives polynomial P=b·W+div W, highest P6=−G·W. Define
 ψ4(X)=∫0∞ P6(Φ_t X)dt =∫0∞ W(Φ_t X)·dotΦ_t X dt.
Converges, homogeneous degree4 by Φ_t(sX)=sΦ_(s²t)X, s>0. ∇U4·∇ψ4=P6 exact via flow shift. If |P6|≤M0 r⁶, ||DP6||≤M1 r⁵, ||D²P6||≤M2 r⁴, actual finite constants exist (all polynomial), differentiation dominated on annuli gives:
 |ψ4|≤M0 r⁴/(2α), ||∇ψ4||≤2M1 r³/(3α),
 ||D²ψ4||≤[M2/α+2C3M1/(3α²)] r².
Hessian bound from derivative chain and ∫_1∞(y^-2−y^-5/2)dy=1/3. Thus ψ4 extends globally C² (at 0 derivatives vanish appropriate order), polynomial growth. Actual finite-R true radial moment bounds + localization make Eρ L ψ4=0. No unjustified weak expansion, no assumption strict convex Hess lower, and no replacement of actual stationarity by quartic equilibrium. Hence P+Lψ4 cancels ALL hidden quartic degree6 **exactly**.

## 2. Better exact vector identity with exterior derivative
Line integral variation for any smooth variation ξ:
 Dψ4 ξ = −W(X)·ξ +∫(Jξ)^T A(Φ) dotΦ dt,
 A_{ji}=∂_j W_i−∂_i W_j.
Therefore Zfield=W+∇ψ4=∫J^T A dotΦ dt, tangent to actual quartic gradient G·Zfield=0. Residual
 P+Lψ4=b_lo·Zfield+div Zfield, b_lo=−(K+r)X+gβ_phys+H e0.
No separate ψ derivative burden if exploiting signed tangent field. Any gradient shift of W cancels in Zfield exactly (so using Wsol or half-skew is equivalent).

For single complex low W, A=df∧dh; disjoint supports ∥∇f∥²=|Xa|²+|Xc|², ∥∇h∥²=4|Xb|². Complex rank2 antisym block norm equals product, real part ≤ this. Full cube orbit average lowers bound via Cauchy:
 ∥A_avg∥≤2 sqrt(avg |Xb|² · avg(|Xa|²+|Xc|²)).
Cube pair orbit counts a:3,b:6,c:12; shell energy includes conjugate factor2. Thus ∥A_avg∥≤C_A Z, C_A=1/sqrt72 (~.11785), an exact 4.24× improvement over single ∥A∥≤Z/2.

Euler 4U4=〈G,X〉≤||G||r. With energy descent dU4/dt=−||G||² and r⁴≤24U4/u:
 ∫r_t² ||G_t||dt ≤∫0^U0 r³/(4U)dU ≤Q0^(3/4)/3;
 ∫r_t ||G_t||dt ≤∫0^U0 r²/(4U)dU ≤sqrt Q0/2.
Hence exact dimension-independent
 ||Zfield||≤C_A Q^(3/4)/3.
This is substantially sharper than generic M1 and retains the original operator support.

## 3. Divergence bound without naive N·Hessian norm
Differentiate integral vector representation. Write S=JJ^T, ΔΦ=trace D²Φ. Then div Zfield is integral of:
 (i) ΔΦ·A dotΦ;
 (ii) contraction of S with D A paired dotΦ;
 (iii) Tr(J^T A dot J), dotJ=−H4 J.
Sign convention for whole divergence irrelevant to absolute upper; all these terms are actual.

(i) D³U4[J,J] trace forcing is u P_R(φ Σ_i(J e_i)^2). At any spatial x, sum≤N (real evaluation basis norm sqrtN, J contraction). Thus ||ΔΦ_t||≤uN∫r_s ds≤2uN/(α r_t)=6N/r_t (the radial upper r_t≤r0/sqrt y implies sqrt y≤r0/r_t). Combining with ∥A∥ gives integrated absolute cost ≤3NC_A sqrt Q0.

(ii) Expand dW=df∧dh. For S contraction, Hess f has operator norm≤1,nuclear≤2; Hess h op/nuclear≤2; ∥∇f∥≤r/√2, ∥∇h∥≤√2 r. D A contraction norm ≤5√2 r=C_DA r (terms Tr(S Hess f)∇h, Hess h S∇f, etc.). Orbit average retains bound. Integrated cost ≤C_DA sqrt Q0/2.

(iii) Because A=df∧dh, Tr(A H4 S)=∇h^T H4 S ∇f−∇f^T H4 S ∇h. Apply H4 to the actual low-support gradients, not high arbitrary vector: ∥H4 v_f∥≤(u/2)·2 sqrt Q ∥v_f∥ (4 real Fourier directions), h support2 gives sqrt2 instead. Thus |trace|≤(u/2)(2+sqrt2) C_A Z sqrt Q. From dot Z=−uQ/3, ∫ Z sqrtQ dt≤(3/u)Z0, since Z≤sqrtQ. Integrated cost ≤(3/2)(2+sqrt2)C_A Z0.

Combined rigorous pointwise
 |div Zfield|≤(3NC_A+C_DA/2)sqrtQ+(3/2)(2+sqrt2) C_A Z.
This avoids globally taking N times Hess ψ4 bound, pays actual low rank, but ΔΦ trace forcing still carries N. Bound valid for original W's real full orbit. No unverified cancellation of term (i).

## 4. Strict moment price at actual binary R3
Use prior strict radial certificate, c_q=u/6−g²Kmax/4>0, A_p=N+2(p−1)+H²/(2r):
 E Z≤M1≈28.0568, E Q≤A1/c_q≈787.182, E ZQ≤A2 M1/c_q≈22439.7.
Q≤N Z² by real Fourier evaluation Cauchy gives E Q^(3/2)≤sqrtN E ZQ. Actual gradient energy stationarity (previous rigorous ∫|∇φ|⁴≤11 Kmax B∇ proof) and r>0:
 E||KX||²≤2Tr K=12744,
 E||β_phys||²≤22 Kmax Tr K/(u−11g²Kmax)=1.7642797e7.
N=123, Tr K=6372, Kmax81; denominator positive. These are strict actual moment envelopes, not nominal data.

||Zfield||_(true L²) ≤(C_A/3) sqrt(E Q^1.5) ≤19.59733131.
Cauchy ||b_lo||₂≤sqrt E||KX||²+r sqrt E Z+|g| sqrt E||β_phys||²+|H|. Fee ≤4054.46704021.
Divergence expectation via previous pointwise bound ≤1336.23583192.
Therefore exact quartic transport trial rigorous interval approximately ±5390.70287212 (exact rational upper JSON), **worse than original aggregate ±413.35**. Large conservative harmonic drift and ΔΦ high trace fee dominate after hidden quartic cancellation. Do not claim effective cancellation merely because degree6 disappeared.

## 5. Stronger legal actual full passive flow variant also fails current prices
R3 r>0 hence full U=U2+U4 strong convexity. Take Ψ_t flow of −∇U instead. Same line integral ψ=∫ W(Ψ)·dotΨ dt. Exponential radial decay/J contraction, derivative forcing smooth; C² globally with polynomial growth follows same or stronger estimates. ∇U·(W+∇ψ)=0 exactly, removes both quartic AND harmonic passive drift, residual b1·Zfield+div Zfield. This is nonhomogeneous true passive mathematical flow, NOT actual stochastic dynamics replacement.

Euler 〈X,∇U〉≥2U and U≥U4 gives
 ∫r²||∇U||dt≤(2/3)(24/u)^(3/4)U0^(3/4),
 ∫r||∇U||dt≤sqrt(24/u) sqrt U0.
Moment E U^1.5 bound from (x+y+z)^1.5≤sqrt3 sum x^1.5 and strict radial/K moments; E D_K^1.5≤sqrt(G1 Kmax G2), E Z^1.5≤sqrt(M1 M2). This gives ||Zfield||₂≤79.56595.
Full passive flow divergence: term (i) ≤6NC_A sqrt(24/u) sqrtU; (ii) similarly C_DA sqrt(24/u)sqrtU; (iii) includes harmonic H2 applied to low gradients K≤45, bound2(45+r) C_A ∫Zdt≤(45+r) C_A Z0/r, plus quartic term as above. Fees: active+H≤6867.05432, divergence≤5503.27376, total≤12370.32808.
Alternative stationary actual Hodge ||v||₂≤|g| sqrt E||β_phys||² (passive and uniform H are gradients) allows direct N=<v,Zfield> upper6684.06945. Even raw orbit W Hodge bound1048.67431 is worse than prior aggregate413.35. All these estimates rigorous but loose.

## 6. Interpretation and next independent route
C² quartic transport solves actual hidden degree6 exactly with non-polynomial trial; algebra is feasible. The obstacle is paying actual lower-order generated current/divergence: global gradient flow J(t) sends 3 low camera derivatives into high hidden directions, and the ΔΦ trace source uφ Σ (J e_i)^2 with N grows, plus overly broad conservative radial moments. The better source-specific orbit and low-rank derivative bounds already included, yet do not narrow actual strict interval. Do not recursively introduce ψ3,ψ2 only to accumulate larger constants without a new mechanism. If pursuing recursive degree5/4 cancellation, ψ4 C³ on annuli can follow derivative integrability for k<4; subsequent border derivatives need sharper flow control and degree2 origin splice; these remainder duties not paid here.

Potential genuinely different approach: conditional high passive gradient flow at fixed low x (K≤45), high minimizer y*(x), η_H≥55.45 R3 and exact
 ψ_H=∫[P6(x,Y_t)−P6(x,y*(x))]dt,
 ∇_H U·∇_H ψ_H=P6−P6(x,y*).
This could use actual high gap instead of full radial tangent constants; must pay explicit low minimizer source and −∇_L U·∇_Lψ_H, low derivatives Schur cross coupling, not discard. Not a proved improvement.

Result: algebra exact, stricter prior interval ±413.35 retained. No sign proof, no uniform 3D or fixed .004 conclusion, no physical acquisitions. Gate D NOT PASS.
