# 原实际 field slope：旧13个稳态控制的导数补偿及负改进结果

Original true H=0 active R3, r=u=1,g=.02,123 real Fourier coordinates, unchanged b,c and h=.004. Purely mathematical. No new physical trajectories, no confirmation, no independent calibrated 512 transfer. Builds only old small control polynomials, no large dual graph.

## Exact derivative-aware formula

M(H)=μ_H Q where Q exact fixed reference centered source (no explicit H dependence). Let ψ=Σ_j c_j ϕ_j with prior frozen 13 cube-averaged Wick controls. Since μ_H L_Hψ=0 for every H and ∂_H L_H=e0·∇, derivative M_H=μ[s_H (Q+Lψ)]+μ[∂0ψ]. The extra **plus** physical derivative term is essential: it is the negative of derivative of stationary mean of fixed Lψ alone. Cannot simply price optimized Q+Lψ by old static norm and omit ∂0ψ. With true s_H=Y0−μY0+w, L†w=v0, exact
    M_H=Cov_ρ(Y0,R)+μ[∂0ψ]+〈w,R〉, R=Q+Lψ.
Take actual prior ||w||₂≤.505177012315 and signed covariance source price. Cube symmetry commutes with zero-mode derivative and scalar Y0 multiplication. In canonical orbit sum convention the product Y0 times neutral word raises zero-mode rank by one plus n0/q0 Wick contraction, each maps into canonical orbit; ∂0ψ simply deletes one zero leg with multiplicity n0. No orbit factorial ambiguity; norm weight includes divide by orbit size. Exact old frozen control coefficient reconstruction verifies all 6502 words aggregate norm² equals original `SELECTED_STATIONARY_CONTROLS.json` variance exactly, no refit.

## Original frozen controls actual bounds

True density g4 center/radius price for ∂0ψ yields μ∂0ψ∈[−.000002539346,+.000001106815]. For R, old source exact price reproduced μR∈[−.000135186374,+.000138017199]. Price signed *combined* source RY0+∂ψ before subtracting product interval μR μY0. Thus actual Cov(Y0,R)+μ∂ψ ∈[−.000136805086,+.000137231161]. True norm ||R||₂≤.008989633063 via exact Gaussian rank HC and actual density L² ratio. Hence nonreversible w remainder≤.004541355973 and
    M_H ∈[−.004678161058,+.004678587134].
Direct score norm route gives larger [−.008992172409,+.008990739878]. Previous static decomposition bound .004761666118, thus only 1.7% static improvement. Use same original two-pole kernels, all previously paid dynamic source derivative fees unchanged. New true raw **|∂H F(.004)|≤.000061931507**, versus .000062436925 prior (~.8% improvement). Too small an improvement to justify pursuing this local optimization; still far from signed microscopic scale, no Gate D progress claim.

## Optional small deterministic derivative-aware subset (negative)

As cheap robustness test, restricted to 8 of same 13 controls (indices 0,1,3,4,5,6,10,11, namely power_b, power_c, zero, zero2, tri_low, tri_high, zero_b, zero_c). Fit-only arithmetic to minimize HC-weighted gamma residual norm² Σ3^d||R_d||² (nonzero rank) using 8×8 Gram and double solve proposal then rounded rational coefficients 1e−10, **exact final price** with full ∂0ψ. No actual physical sign screening or new evidence. Remove constant from R harmless since centered score and covariance both invariant. Same derivative-aware combined interval [−.000136443312,+.000137559240], actual R2≤.008997381172, M_H bound .004682829379, full raw .000061957315, slightly worse than frozen13. Preserve negative option, use frozen13 best. No meaningful gain and no further matrix/physical sampling.

Outputs `DERIVATIVE_CONTROL_PRICE.json` exact fractions, original rank norm check, old and alternative coefficients; reproducible `python fn_field_bc_derivative_controls/derivative_controls.py` from archived sources, uses exact Wick algebra prefix only. True H0 finite-R only, calibrated snapshots not used. Gate D remains unpassed.
