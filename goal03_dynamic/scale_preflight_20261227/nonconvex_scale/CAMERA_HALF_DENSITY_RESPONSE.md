# Camera-only half-density semigroup expansion for signed weak-drive response

Actual original passive Gibbs μ, unchanged physical drive g, original cameras, no external source. This is an alternative deterministic representation of the coefficient, not a finite-g estimate. It addresses excessive variance in the full-path martingale construction.

Let m_g=log(dμ_g/dμ), formally m_g=g h+g² ell+constant+o(g²) with h,ell the true Poisson solutions from WEAK_SCORE_MARTINGALE.md. In the passive Hilbert space L²(μ), gauge the actual transition by K_g(t)=e^(m_g/2) P_g(t) e^(−m_g/2), endpoint u_g=e^(m_g/2). For any observed movie c=(c_0,...,c_n), let M_j(c_j) be multiplication by the actual Gaussian detector density at frame j given X. Gauge and detector commute. Hence p_g(c)=⟨u_g,M_0 K_g(t1) M_1 ... K_g(tn) M_n u_g⟩_μ, and physical reverse density uses adjoint K_g* for each interval in the unchanged chronological product. This follows by transposing the time-reversed likelihood scalar, not by treating the active path as reversible.

On smooth functions the gauged generator is
    G_g = L + v_g·∇ + (1/2) div_μ v_g − (1/2)Lm_g − (1/4)|∇m_g|²,
    v_g = g b−∇m_g,
because div_(e^m μ) v_g=0. Thus its formal weak expansion is
    G_g=L+g(A+B)+g²(C+D)+o(g²),
    A=a·∇,                 B=−d/2 (multiplication),
    C=−∇ell·∇−Lell/2,      D=−Lell/2−|∇h|²/4 (multiplication).
A,C skew-adjoint; B,D symmetric. Constant in m_g affects endpoint only. This gives a compact operator expression without any inverse detector covariance or anticipative lift.

Write P=e^(tL). First skew and symmetric interval coefficients:
    U_A(t)=∫_0^t P_(t−s) A P_s ds, U_B similarly.
Second skew coefficient:
    W(t)=U_C(t)+∫_(s+r≤t) P_(t−s−r)[A P_s B + B P_s A]P_r ds dr.
Indeed each all-A or all-B double insertion is symmetric under reversal of the integration simplex; swapping A/B changes sign under adjoint, so their sum is skew. U_D is symmetric and cancels exactly.

Let 𝓕(T1,...,Tn;x,y)=⟨x,M0 T1 M1 ... Tn Mn y⟩. Set u0=1 and u1=h/2. In the expressions below all unspecified interval operators are P. Then forward-minus-reverse first coefficient is
    N_B(c)=2 ∑_i 𝓕(U_A,i;1,1).
The second coefficient for sign-invariant A is exactly
    N_A(c)=2 [∑_i 𝓕(W_i;1,1)
             +∑_(i≠j) 𝓕(U_A,i,U_B,j;1,1)
             +∑_i (𝓕(U_A,i;u1,1)+𝓕(U_A,i;1,u1))].
Second endpoint term and fully symmetric insertions cancel; no need to estimate separately the huge second response of P and Q. Dividing by p0(c)=𝓕(P,...,P;1,1) gives the actual signed conditional scores s_A and s_B, and integrate N²/(2p0) over observations for the weak coefficients. All identities are of weak derivatives of bounded smeared camera tests: the same localized polynomial-growth and stationary-response argument as the passive martingale report justifies identification without asserting finite-drive analytic operator norm. For calibrated field branch h and a would change; do not reuse zero-field coefficient unchanged.

This expansion exposes an especially useful computational split: only static h,ell and one or two skew insertions in passive propagation. Detector multiplication is bounded pointwise; exact passive self-adjoint dynamics permits Galerkin, resolvent, and semigroup error estimates. But a truncated camera polynomial fit remains a lower norm only unless its residual and denominator are bounded; no strict physical coefficient numerical value yet. The true active finite KL has no priced Taylor remainder here.

Finite-dimensional independent algebra audit (synthetic matrices only): arbitrary symmetric negative L, skew A,C and symmetric B,D, unequal frame intervals, positive diagonal detector operators, and nontrivial endpoint vectors. Numerical matrix exponential forward-minus-transpose expansion compared with the formula above; sign mixture error should fall by O(g²) after division by g². This verifies the transpose/order/endpoint factors only.
