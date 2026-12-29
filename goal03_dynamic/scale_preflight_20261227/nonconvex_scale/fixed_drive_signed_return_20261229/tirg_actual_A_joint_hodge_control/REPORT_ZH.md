# Actual original R3 A hidden charge: weighted Hodge residual closes both opposing static source determinants and the total physical one

Original true passive Gibbs r=u=1,K=9|k|²,D=1,H=0, q=(2,2,0) hidden, F=X_a X_c,G=X_b² original A endpoints. This is a mathematical static insertion result, NOT full second-order direction at original h=.004 or fixed-drive D3. No new acquisition, no alternate calibration. Previous actual finite-gap single-current arms already both strictly negative, but the correlated difference T(q,G)−rT(q,F) remained unresolved due Bochner residual cap ~1.2e−5.

## 1. New sparse weighted dual residual, rather than full multiplicative Hodge residual

True A2 neutral odd coefficient form acts on closed 2form P. Physical source C=d(bar X_q)∧d(G−rF), full 48 cubic group average. M=A2γ^-1 dV_J as before, P=A2γ^-1 C linear closed with Gaussian stiffness K+2.5. Let N=A2μ^-1 dV_J, N_C=A2μ^-1 C. Actual closed form energy a_mu. True Hodge variational cross correction
    <N,C> = S + a_mu(N−M,N_C−P),
    S=<dV_J,P>+<M,C>−a_mu(M,P).
Actual first form error energy norm ≤23.603, independently certified. Instead of paying ||δγ P−δμ P||² via coarse degree-four interval (about 1.2e−5), use actual operator residual e=A2μ P−C and form inverse:
    ||N_C−P||_a² = <e,A2μ^-1 e>.
In each complex antisymmetric coefficient (i,j), neutral translation gives scalar charge −i−j, odd coefficient. Actual A2 form ≥diag α_ij with
    α_ij=K_i+K_j+2 + w(−i−j,odd),
    w(q,odd)=9||q||_1 + smallest positive odd integer ≥||q||_∞
for original R3. This follows true Witten charge-parity shortest path lower; no treating interacting generator independently diagonal, only form inequality. For q from retained i,j, odd count ≤7; a path with surplus square kinetic cost ≥18 cannot lower the minimal rate. Hence
    <e,A2μ^-1 e> ≤ Σ_{i<j} E_mu |e_ij|²/α_ij.

For P_ij=p_ij X_{−i−j}, e is at most cubic. Exact actual Fourier formula
    e_ij = 3(1−2.5) p_ij X_{−i−j}
      + p_ij(φ³)_{−i−j}/6
      + 1/2 Σ_l[(φ²)_{l−i}P_lj + (φ²)_{l−j}P_il].
The 3 diagonal mass differences arise from scalar A0 on the linear coefficient and the two Hessian slots. Formula retains true cutoff, signed coefficients and all monomials. Gaussian cubic ordinary monomial to Wick conversions add all opposite-pair contractions (including repeated factors); factorial and covariance product give exact Gaussian norm. This analytic comparator does not replace actual dynamics. Use true passive density upper dμ/dγ≤9.665. Group 241 unordered coefficient-pair cubic orbits; sign of pair permutation does not affect norm, no extra factor 2 (antisym Frobenius norm half ordered). Exact rational code dual_row.py, independent audit passed.

## 2. Actual static competing J and λ determinants strictly opposite

For previously frozen worst ratio r=.983 (actual upper |D_J(q,G)/D_J(q,F)|=.98254071877), true weighted residual ≤9.030526573e−7 (vs previous 1.203e−5). Actual S ∈[−.03716608202,−.03517434270], full signed Cauchy price .02242971442, therefore
    **T_G−.983 T_F ∈[−.05959579643,−.01274462829].**
For r=1.055 (actual upper D_λ(q,G)/D_λ(q,F)=1.05470157326), residual ≤9.222128132e−7, true
    **T_G−1.055 T_F ∈[−.05598076031,−.00860344972].**
All directed guards exact. T_F<−.030866624569 from prior actual single Hodge proof. For actual ratio r0≤r, T_G−r0 T_F=(T_G−rT_F)+(r−r0)T_F still strictly negative. Thus actual rank-one hidden X_q static signed insertion combination (P_q=E|X_q|²≤.0133987440963133)
    **(D_JF T_G−T_F D_JG)/P_q > .20257788,**
    **(D_λF T_G−T_F D_λG)/P_q < −.12465242.**
Independent review confirms these are opposite physical static signs, not just separately nonzero arms. The sign of their sum does not follow from the two bounds.

## 3. Extra actual stationary power-moment constraint closes total physical static source

For true nonzero complex mode S_i=|X_i|², exact Gaussian-reference Wirtinger IBP under actual tilted mu/γ gives
    E_mu S_i²=2 s_i P_i−s_i E_mu[X_i² X_−i W_i],
where W_i=∂_{X_i}(U−Uγ) and E_mu(X_−i A)=s_i E_mu(∂_{X_i}A−W_i A). The zero real mode has factor3. Actual L4 W_i cap w_i already strictly certified. By Hölder and previous actual upper U_i on E S_i²,
    **E_mu S_i² ≥ 2s_i P_i^L−s_i w_i U_i^(3/4)** (3 instead of 2 for zero).
Rational upper powers computed with integer square-root brackets, combine with previous lower. All non-power and distinct-power true quartic intervals unchanged.

Actual physical +β drift is −(V_J+Vλ). Therefore its symmetric score insertion is the negative of D_sum=D_J+Dλ and its skew insertion is −T_J. The orientation determinant product of the two minus signs equals the D_sum,T_J determinant. Combine the true symmetric source polynomials before interval (coefficient 9 p·l for V_J+Vλ); new power lower tightens their cancellation without subtracting two independent wide interval estimates. Result
    D_sum,F ∈[−.022161508244,−.016739689501],
    D_sum,G ∈[−.010950218266,−.000640942217],
actual ratio ≤.654147036<.655. Existing strict T_G−.983 T_F and T_F upper imply T_G−r_sum T_F<−.02289520. Thus
    **(D_sum,F T_G−T_F D_sum,G)/P_q > .02860407 >0.**
Exact guard in total.py/total.json. This is the actual total physical low static determinant, no assumption mixed and pure terms cancel in a desired way. Crucially it does not prove the actual signed full finite-time second-order A response: the true symmetric propagations, opposite time orientations integrated, all odd complements, stationary second score T2, and endpoint score terms still require control. Nor does it prove critical Jp dominance; in fact the static opposing contributions explicitly require pricing each.

## 4. Negative attempts preserved

Direct combining S+Rcross/2, exact Gibbs polynomial control and sparse scalar rescaling of P narrowed former cross upper .01698404 to .01465814, still unproved. Small cubic trial-gradient projection did not certify nontrivial improvement (except zero mode, negligible). The successful leverage above is entirely different: weighted *operator residual* in actual Hodge dual, which pays the localized direction with its true Fourier charge gap. This can be reused in full physical propagation/critical high shells only where actual form coercivity is established (negative critical mass not assumed globally convex). Scripts check.py/scale.py/gradient.py and diagnostic output kept for reproducibility, not claimed signed improvement. No simulation, no confirmation, no Phase04. Gate D remains open.
