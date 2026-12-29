# Original A anchor targeted score dual: bounded negative preflight

The actual divergence-free test from fn_field_A_direct_twoform_anchor is W_T=δμ P for a low-degree two-form. Its unscaled scalar H=V·W_T is a complete exact Wick polynomial under analytic γ, sdγ=.03157939006905635. Current direct score residual fee |μ(eH)|≤2.256 sqrt(9.665) sdγ H=.2215 (times original lag factor 2c_h, ≈.00145), too wide relative to the reference five-frame coefficient ~.00016.

Try goal-specific Poisson z: actual score equation gives
    μ(e H)=μ[(V−∇s_T)·∇z]+μ[e(H−Az)],
    true first polynomial can be evaluated instead as μ[R_T·∇z] because δμ M_phys is divergence-free. R_T=δμ M_J−δγ M_J+αe_0, explicit true rank0/2/4 Wick vector.
This separates known signed score residual and a much cheaper targeted remainder if chosen z closes.

Exact finite test:
- retain all 42 rank1/3 H orbit terms, z=Aγ^-1 selected. Actual A=Aγ+D applied on all outputs (not truncated); full Gaussian residual sd=.0253337464, e fee .1776803674.
- also retain eight largest rank5 terms (50 total trial orbits). Full actual operator residual contains 72,629 rank7,10,611 rank5,54 rank3,1 rank1; sd=.01215544997, e fee .0852532737. Even if the known signed polynomial contribution vanished, the tail fee after original 2c_h would be ~.000558, above the entire reference signal.

The direct R_T·∇z low-rank whole polynomial contraction was stopped after running for several minutes; no output from it claimed. The check script preserves the actual selected trials and ledger up to the full generator residual. This is a valid negative result for these two choices, not impossibility of a richer dual. Do not spend another giant independent graph solely to improve Gaussian anchor: original finite-lag collaborator now has signed bivariate filter / scalar current and actual projection certificate. No new physical data, Gate D remains open.
