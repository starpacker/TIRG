# 真实 R3 high conditional flow：graph metric 修正与 mixed-Hessian residual

范围：原 actual R3 stationary continuous Galerkin，r>0 actual binary，u=1，冻结 A W=f∇h (f=XaXc,h=X_-b²) 的 real/full cube average。低保留 K≤45 共57 real Fourier degrees（包括 A/B 与低隐藏模式），高66，η_H=54+r=55.4523611275675... exact binary。无新数据、真实生成元不改。此前严格 aggregate interval≈±413.35，global quartic/full passive transport certificate未改善。本页给不同的 high conditional exact decomposition；同样明确保留负界。

## 1. True high minimizer graph 与 transport
Full passive U(x,y)=U_L harmonic +U_H harmonic + quartic Q。固定低 x，H_HH≥η I，故唯一 y*(x) minimizer、smooth。记 S=Dy* =−H_HH,*^-1 H_HL,*，Ubar(x)=U(x,y*)，Ubar_x=U_x(x,y*)。在高 flow dotY=−U_y(x,Y), Y0=y, |Y_t−y*|≤exp(−ηt)|z|, z=y−y*。

起初若取 F(x,y)=−W(x)·U_x(x,y)，ψ_H=∫0∞[F(x,Y_t)−F(x,y*)]dt，则 U_y·ψ_y=F−F*，但 low feedback 不为0。ψ_H(x,y*)=0，differentiate high equation at y* 给 H_HH,* ψ_y=−H_HL,* W，故 ψ_y|*= S W，ψ_x|*=−SᵀS W。Thus naïve passive residual at graph −Ubar_x·W + Ubar_x·SᵀS W，错误删除 mixed term 将改变实际源。

## 2. Graph metric correction（exact，非 Taylor）
取 W̃=(I+SᵀS)^−1 W，使用 high flow source F̃=−W̃·U_x only in trial construction，不替换真实 frozen W。令
 ψ_H=∫[F̃(x,Y_t)−F̃(x,y*)]dt.
Then U_y·ψ_y=−W̃·(U_x−Ubar_x) exactly。
在图上 ψ_y=S W̃，ψ_x=−SᵀS W̃，所以 W+∇ψ_H=(W̃,S W̃) tangent to minimizer graph。这里利用 W−W̃=SᵀS W̃。范数严格 nonamplifying：
 ||W̃||≤||W||, ||S W̃||≤||W||/2,
 ||(W̃,S W̃)||²=Wᵀ(I+SᵀS)^−1 W≤||W||².
定义 E_x=ψ_x+SᵀS W̃，它 at graph identically zero。原 passive source + transport correction 的精确恒等式:
 -W·U_x -U_y·ψ_y -U_x·ψ_x = -W̃·Ubar_x -U_x·E_x.
因此真实 full P 加 Lψ_H：
 P+Lψ_H=−W̃·∇Ubar−U_x·E_x + b1·(W+∇ψ_H)+div(W+∇ψ_H)
 （div W=0 for frozen charge closure; 保留一般式）。没有把低 minimizer source当 zero，也没有把 actual hidden graph 当观测。相较 naïve trial，低 graph feedback 完整归入 nonamplifying metric (I+SᵀS)^−1。

C² legality：高 Hess globally ≥η，同一固定 x 下 derivatives in y 的 flow Jacobian decay；x sensitivity J_x= D_xY solves dotJ_x=−H_HH J_x−H_HL, initial0. Equilibrium derivative S solves same algebraic equation. On bounded x,y set, smooth polynomial U derivatives and y* derivatives bounded, differences from equilibrium decay e^−ηt times polynomial t. Second derivatives obey same stable linear equation with products of first derivatives, comparing equilibrium gives exponential×polynomial t. Hence source differences and first/second derivatives integrable, ψ_H smooth C² globally. η fixed positive, minimizing y* polynomial bounds/implicit Hess inverse and finite-degree derivatives give polynomial growth. True finite R stationary moments/localization ensure E Lψ_H=0. 不从 minimizer flow推真实 active conditional law。

## 3. 真 cross derivative 的明确定价
Along two high flows starting y and y*, J_x(y*)=(I−exp(−H_*t))S, norm≤||S||. Let B_H bound ||H_LH||, L_H bound Hess local Lipschitz along both paths (including segment), z=y−y*. Then comparing sensitivity equations:
 ||J_x(y)−J_x(y*)||≤t e^−ηt L_H(1+||S||)||z||.
For F̃_y=−H_HL W̃, derivative bounds L_Fx≤||D W̃||B_H+||W̃||L_H, L_Fy≤||W̃||L_H, B_Fy≤||W̃||B_H. Differentiate transport integral and compare graph value:
 ||E_x||≤||z||[(||D W̃|| B_H+||W̃|| L_H(1+||S||))/η + ||W̃|| B_H L_H(1+||S||)/η²].
High first/second derivatives:
 ||ψ_y||≤||W̃||B_H/η;
 ||ψ_yy||≤||W̃||L_H/(2η)+||W̃||B_H L_H/(2η²).
Second term from D²_y flow ≤(L_H/η)e^−ηt(1−e^−ηt). True metric derivative (I+SᵀS)^−1 has op≤1, inverse×Sᵀ op≤1/2; product rule gives ||D metric^-1||≤||DS||, no unnecessary factor S.
Implicit derivative D² y* =−H_HH,*^-1 D³U_H[(ξ,Sξ),(ζ,Sζ)] (full actual quartic). Hence ||DS||≤u N ||X_*||(1+||S||²)/η.

Conditional minimizing energy gives
 ||y*||≤sqrt(u Q(x)/(12η))≤sqrt(u N_L/(12η))||x||²;
 Q(x+y*)≤Q(x).
PSD quartic Hess via Cauchy and η_H coercivity:
 η||S w||²≤wᵀH4_LL,* w≤(u/2) sqrt Q_* ||w||_4²;
 ||S||≤sqrt(u N_L/(2η))||x||.
These use full cross Hessian (not assuming it small). High path bound B²=max||x+Y_t||²≤[1+(Kmax+r)/η]Z+u Q/(12η) ≤c1 Z+c2 Z². Thus B_H≤(u/2) sqrt(N N_L) B², L_H≤uN B true finite-R. No hidden cardinality omission.

## 4. Actual stationary high deviation bound and normal metric caution
Let z=y−y*(x), D=||z||²/2. Exact actual L D:
 N_H+||S||_F²−z·Δ_x y*−z·∇_y U+z·S∇_x U+z·(b1_H−S b1_L).
Strong convex ∇_yU·z≥η||z||² and stationary Young yield
 E||z||² ≤ (2/η) E[N_H+||S||_F²] +(1/η²)E||−Δ_x y*+S∇_xU+b1_H−S b1_L||².
No active stationarity approximation. This moving-low forcing includes large actual slow-low/cross drift and cannot be dropped. Also pointwise ||z||≤η^-1||∇_yU|| and ||z||≤sqrt Z+sqrt(u N_L/(12η)) Z. The generic moment bound below uses latter; alternative signed/deviation estimate requires real cross-force bounds, not automatic small δ from η.

Orthogonal graph normal N z=(−Sᵀz,z), high-completed quadratic Hess at graph:
 δXᵀHδX = δxᵀ H_eff δx + (δy−Sδx)ᵀH_HH(δy−Sδx).
Thus normal curvature at graph ≥η||N z||² because I+SSᵀ≥I. But U gradient at graph=(Ubar_x,0) not normal-stationary: Nᵀ ∇U=−S Ubar_x ≠0 generally. Global Euclidean normal coordinate injectivity also not guaranteed. Cannot invoke normal flow with stationary minimizer without handling moving low/tangent source; graph metric in §2 already removes unnecessary low derivative at graph.

## 5. Actual R3 strict positive polynomial prices, negative comparison
Script high_transport_price.py uses exact binary parameters, η Fraction, previous strict stationary radial recurrence
 c_q E Z^(p+1)≤(N+2(p−1)+H²/(2r)) E Z^(p−1)
 (r>0, true active dissipative inequality; c_q=u/6−g²Kmax/4>0). All positive polynomial moment prices rational with upward sqrt for half-powers; through moment order10, never empirical norms.
Set t=sqrt Z, z≤t+d0 t², B≤b0 t+b1 t², S≤s0 t, DS as §3, W orbit norm≤t³/12, DW≤t², and D W̃≤DW+DS W. U_x bound (45+r)t+(uN/6) B³. High derivative bounds and E_x from §3, plus minimizer low source bound (Ubar harmonic and low quartic via ∫|φ*|³≤Q*^.75).
Strict global moment upper prices:
- E||ψ_y|| bound 3.96516e3, high Laplacian subset bound 6.02827e6.
- E||E_x|| bound 3.88117e7; low derivative E|U_x·E_x| upper 7.52484e12 (degree19).
- minimizer source harmonic price3.04721e3, quartic4.88121e4, total5.18593e4.
These are unapologetically conservative upper prices, **not actual amplitudes**, and not a full alternative interval (low Δ_x ψ_H not yet priced; unnecessary to demonstrate conservative approach already fails ±413.35). The high η inverse is real, but B_H, L_H and derivative of graph grow with low field amplitude, introducing large high-order radial moments. Hidden low minimizer source is also not small. For uniform R with fixed low cutoff, actual high curvature K>45+r_R is not guaranteed grow; choosing cutoff∼R gives η∼R² but low dimension and mixed derivatives grow. No proof of uniform scale attenuation.

Conclusion: exact high conditional transport and graph-metric correction are legal and nontrivial; they eliminate high-source variation while preserving true graph geometry and actual low feedback. The current strict global residual estimate fails any useful signed interval improvement; original actual ±413.35 remains strongest. Next would require genuinely conditional/weighted signed bounds for low graph derivative (e.g. actual high deviation forcing cancellations), not simply asserting high η pays it. No new physical samples. Gate D NOT PASS.
