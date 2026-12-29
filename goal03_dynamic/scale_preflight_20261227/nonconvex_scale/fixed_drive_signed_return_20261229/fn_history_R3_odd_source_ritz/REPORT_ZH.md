# Actual R3 odd charge-2b physical J-insertion source block: signed Dirichlet and low-probe transfer

Original R3 passive interacting μ r=u=D=1,H=0, 123 original Fourier modes, K=9|k|². Actual bare source V_J=−2P(φ Kφ), B_J=V_J·∇. Original camera A closure F=X_aX_c,G=X_b², a=(1,0),b=(1,1),c=(1,2), charge q=2b=(2,2). This is toward true weak second arrow, not more raw covariance; source-only exact finite matrices, no physical integration. This does not equal T1 since physical stationary score correction V_J−∇s_J remains separate.

## 1. Small actual odd basis and exact quartic Dirichlet matrix
Take three actual odd charge-q probes H0=X_q, H1=B_J F,H2=B_J G. Ordinary cubic terms:
    B_J F=X_c(V_J)_a+X_a(V_J)_c,
    B_J G=2X_b(V_J)_b,
    (V_J)_p=−Σ_(k+l=p)(K_k+K_l) X_kX_l.
Full retained mask, 76/40 nonzero ordinary cubic monomials for H1/H2. Also H3=A X_q (700 polynomial terms, linear+true cubic) used only for Poisson residual. For true actual D_ij=Eμ ∇bar H_i·∇H_j, each product of derivatives is degree≤4; same charge ensures total zero. Use actual complete quartic root interval formula from fn_history_R3_passive_gram_all/bochner.py (not only charge-2b entries; actual arbitrary charge via refined P/cubic orbit W bounds). All coefficients summed with exact signs, no degree6 norm substituted into Dirichlet. In particular D01 and D02 exact negative power sums:
    D01=−2(K_q+K_c)P_c−2(K_q+K_a)P_a,
    D02=−4(K_q+K_b)P_b.
True actual interval matrix (display):
      H0             H1                       H2
 H0    1             [−18.924752,−18.769289] [−17.489034,−17.402713]
 H1    symmetric     [7171.486665,8784.995200] [414.328080,522.884944]
 H2    symmetric     symmetric              [13792.533580,15738.069219]
In particular all three offdiag signs independently strict; source-source Dirichlet is positive. Physical low odd probe overlap L² also degree4, true static:
    **〈H0,H1〉∈[−.2694874051,−.2417325553]**,
    **〈H0,H2〉∈[−.2438152228,−.2230265663]**.
These are actual spatially hidden lower odd source amplitudes, not inferred from high norm/Gaussian. Real by reflection. No time-propagation assumption.

## 2. Actual odd covariance Gram bounds, comparator only for lower
True H1/H2 L² Gram degree6 not yet directly available. Use fixed analytic Gaussian comparator m=5/2 and actual Jensen method from even block: exact Gaussian Wick normal order of H_i (degrees1,3), compute 3×3 Gγ and W-weight matrix Eγ[bar H_i H_j W] by cross-contracting Wick products and retaining ranks2,4. For centered W=d:Z:/2+:φ⁴:/24, rank4 expectation product s_i, rank2 expectation d s_i² when paired charges (same zero-mode convention). All coefficients exact rational. Generalized eigen upper ≤sqrt(tr((Gγ^-1 M_W)^2))<.114630; Zrelative≤1.045 true actual comparator. Jensen gives
    **Gμ on span(H0,H1,H2) ≥ .85329 Gγ** (exact display .8532982865).
Upper via actual odd charge spectral floor39 (root Witten charge-parity shortest path), Gμ≼Dμ/39. H0 marginal true Schur exact interval. True endpoints diagonal norm-square intervals:
  H0 [ .01338931328, .01339874410 ],
  H1 [62.4714585,225.2562872],
  H2 [114.4856367,403.5402364].
H3=A X_q has exact Bochner norm²=K_q+1+E Z/2 ∈[74.6701058,74.6864294]. True odd Ritz eigenvalues on first3 span ∈[39,371.129006] by trace bound Gμ≥factor Gγ, tr(Gμ^-1D)≤tr(Gγ^-1 D)/factor; exact signed intervals for trace. This is a true finite-dimensional energy bound, not claiming full odd propagator invariant. No protected original active moment imported.

## 3. Signed one-low-probe Poisson and finite-time Ritz contribution; full complement still owed
Actual H0 Dirichlet=1, let ell_i=〈H0,H_i〉 (negative above). Then exact one-probe variational signed Poisson decomposition
   〈H1,A^-1 H2〉 = ell_1 ell_2 +〈r_1,A^-1 r_2〉,
   r_i=H_i−ell_i A H0,
since 〈H0,r_i〉=0. Physical sign:
   **one-probe contribution ell_1 ell_2∈[.05391278179,.06570513170] >0**.
Actual full negative norm squared diag bounds from variational H0, self Rayleigh and gap:
   H1 〈H1,A^-1H1〉∈[.44424419,5.77580224];
   H2 ∈[.83281887,10.34718555].
Upper D_i/39², lower Gram diagonal²/D_i (or ell²). These replace generic V field global norm for these actual cubic insertion sources.

Residual can be bounded using exact Gaussian Gram of H_i,H3 and true density sup (coarse), or sharper entirely actual
    ||r_i||² = ||H_i||²−2 ell_i D_0i +ell_i²||A H0||².
True intervals above, evaluate convex quadratic at endpoint ell_i and D_0i bounds, caps14.851401 and19.987345 for norms. Odd gap39 gives residual cross fee≤7.611284, still far greater than positive .0539 one-probe; cannot claim full Poisson sign. Separate PSD bound on residual negative-norm matrix also coarse. This identifies actual signed low-mode component and quantitative complement debt.

True one-probe **finite-gap** Ritz contribution to 〈H1,P_h H2〉:
    ell_1 ell_2/P_q exp(−h/P_q), P_q=E|X_q|²,
because projection onto X_q and true Dirichlet=1. Using exact P interval, monotonic in P for P>h, rational alternating exponential bounds, at original h=.004
    **[2.9852131991213975,3.6399663625922644] >0**.
This is true projected variational propagator contribution, not full physical odd propagator, and not alone antisymmetric weak source since both B_J insertions plus endpoint/static scores must be combined. Full source covariance signed complement or true residual price still missing. Raw B-J insertion is not true T1=j_J·∇; root resonant score identity may combine these actual finite matrix ingredients with independently controlled actual s overlaps and endpoint q. No claim global score eliminated.

Reproduce verify.py (source-only) with prior full actual quartic ledger helper and exact refined Schur. All intervals outward rational; Gaussian W-weight matrix computed by exact Wick cross contractions, rank4/2 expectation, not Gaussian latent substitute. Exact source sign guards pass. No large graph of true passive moments, no acquisition, Gate D unchanged.
