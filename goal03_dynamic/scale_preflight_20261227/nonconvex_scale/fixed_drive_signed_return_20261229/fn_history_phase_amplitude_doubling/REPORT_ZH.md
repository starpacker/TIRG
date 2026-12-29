# Same-mode phase-amplitude arrow: exact all-time quadratic Wick cancellation of native doubling self-return

Source-only mathematical Gaussian/weak reference, not actual strong interacting steady u=1 or critical fixed drive. No trajectories/simulation. Motivated by actual native physical doubling hidden leg 2i (b retained R≥3,c R≥5), proposed as competitor for same-mode T_ii=[S_i0−S_ih]Re(X_i0 barX_ih). Actual physical native β drives β_i=36|i|² X_{2i}barX_i, β_{2i}=−9|i|² X_i². These conserve S_i+4 S_{2i} under isolated quadratic flow, and hidden triangle source nonzero in general; do not assume absence of actual memory. Here exact auxiliary weak coefficient.

## 1. Exact Gaussian Wick response for arbitrary isolated doubling coefficients and rates

Take complex modes a=X_i,z=X_2i, independent Gaussian OU base rates λ,κ>0, E|a|²=1/λ,E|z|²=1/κ, stationary circular Gaussian. Mathematical quadratic tangent with active coefficient γ:
 L_1 a=A z bar a, L_1 z=B a² (conjugates correspond), arbitrary real coefficients A,B including opposite signs, not requiring conservation or detailed balance. Physical A=36|i|²,B=−9|i|². Normal ordered quadratic equivalent here (zero projection not included). This is a formal weak causal coefficient around Gaussian steady; do not assume nonlinear quadratic-only dynamics globally stable. In auxiliary low-temperature true model, quartic stabilizer enters at order γ² and its first perturbation is reversible, so contributes no arrow at quadratic order.

Wick source f=:a² bar a: (charge i), g=bar a. Raw S_i X_i=f+2E|a|² a, linear correction cancels because real single-mode autocorrelation reversal symmetric by stationarity. Thus T_ii second-order coefficient equals coefficient of E[f(0)g(h)−g(0)f(h)] (real by spatial inversion).

For each normal-ordered monomial word w, passive generator −λ_w, λ_w=sum individual mode rates. Exact quadratic insertion B_1(w) via product rule and Wick cross contractions. Centered stationary first correction µ1(w) nonzero only cubic, µ1(w)=B_1(w)_constant/λ_w; µ2(w)=Σ_v B_1(w)_v µ1(v)/λ_w for nonempty, zero for constant. This is stationary generator recursion (no steady nonlinear samples). In particular actual nonzero Gaussian triangle response may exist:
 µ1(:a² bar z:)=2(A λ+B κ)/(κ λ²(κ+2λ)).
Thus cancellation below not assuming stationary triangle vanishes.

Second-order antisym pair coefficient consists exactly of:
 - static µ2 covariance times difference e^-λ_g h−e^-λ_f h;
 - single insertion P1 multiplying µ1 covariance, with one time convolution;
 - double insertion P2 under Gaussian covariance, with two time convolutions.
For repeated rates use continuous convolution formulas h e^-λh, h² e^-λh/2. The exact symbolic code represents every term as exponential polynomial dict (rate,power of h)→rational function of λ,κ,A,B. All three sources summed BEFORE evaluating. Output:

 **residual exponential polynomial = empty dictionary.**

Hence isolated doubling T_ii coefficient of γ² is IDENTICALLY ZERO at all h, all positive λ,κ and arbitrary A,B. Proof by exact rational symbolic cancellation; degenerate rate coincidences extend by continuity of true finite convolution. Not a numerical near-zero or assumption direct vertex absent. Symbolic code symbolic_doubling.py finite words {-2,-1,1,2}. Sympy uses formal positive symbol rates; coefficients A,B rational identities extend all real values.

## 2. Actual full spherical β normal-ordered Gaussian reference and charge support

Full original β mode coefficient −9 p·q, same engineering K=9|p|², Gaussian base r=1,D=1. For normal-ordered field, zero-mode mean tadpole has no outgoing β force into any nonzero mode (p=0 dot product zero). At quadratic order same-mode T_ii four external Wick roots all ±i. Connected causal graph with two binary drift vertices has 6 vertices, 2 response and 3 covariance edges, total5; hence tree. Charge conservation fixes every edge momentum as signed sum of subset of external momenta, so in {0,±i,±2i}. Any internal zero input to β has zero vertex. Thus only retained doubling branch can contribute to connected part; absent doubling means no connected contribution. Disconnected rooted forests split external roots into neutral groups; singleton with nonzero charge impossible, so two neutral pairs only. With 3+1 endpoint allocation, one pair same-time, other cross-time. Their product unchanged by swapping times because stationarity and spatial inversion make same-mode two-point covariance real and symmetric. Therefore disconnected directional coefficient cancels. This reduces full β quadratic coefficient to isolated doubling (or no branch), yielding zero for any sphere retaining ±i in this Gaussian reference. Formal perturbation only; at higher order or quartic interaction additional loops need not cancel.

Independent full Wick recursion verifier tii.py implements actual β polynomial on full mode sphere, exact rate/history dictionary; additionally rational alternating exponential enclosure at original h=1/250, and exact first and second time derivative zeros. Results symbolic all-h zero for:
 R3 both b,c full 123 modes and restricted (b5 inc0,c3 inc0);
 R4 restricted b;
 R5 both b,c full 515 modes and restricted 5.
No numerical coefficient near-zero assertion; every exponential power dictionary empty exactly. Full sphere checks corroborate charge support. Does not bound actual g²u, higher drive response, or original physical u_R=R/3. In particular actual hidden doubling can couple other modes, quartic dynamics and signed conditional history; cannot transfer cancellation to them merely from identical direct coefficients.

## 3. Reproduce and scope

Run python symbolic_doubling.py (arbitrary rates/coefs) and python tii.py (full/restricted exact Wick, same original frame). TII_EXACT.json stores exact interval rational and all-time symbolic zero booleans, REPLAY.log saved. This is a substantive extra negative source result: same-mode two-frame phase-amplitude does not provide a pure quadratic Gaussian weak competitor, though cross-mode phase-amplitude or higher-order/actual interacting response could. Independent actual time orders and native source homogeneity from fn_history_phase_amplitude_signed remain valid. No new physical samples, no Gate D.
