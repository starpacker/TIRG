# Actual R3 pure-J weak B linear/quadratic triad: strict signed two-form Hodge certificate

Original passive Gibbs μ, R3 r=u=D=1,H=0, 123 retained real modes, physical K=9|k|². Bare pure J source V=−2P(φ Kφ), not total β or independently calibrated branch. Original B triad a=(1,0,0), b=(1,1,0) (conjugate of archive b), c=(2,1,0)=a+b. Let f=X_c, g=X_a X_b. True centered weak score solves L0 s=div_μ V, true weak current j=V−∇s. Desired signed instantaneous cross J0=Eμ[bar f j·∇g] (real by reflection). No trajectories, no detector replacement. This pays actual full passive population static cross, not tail-only sign.

## 1. Exact two-sided cross Hodge

Weighted adjoint δ_μ=−div_μ on one forms, A2=dδ+δd. C=d(bar f)∧dg is a closed linear two-form with covector entries C_{−c,a}=X_b,C_{−c,b}=X_a and negatives under pair swap. dV_{kl}=2(K_l−K_k)X_{−k−l}. True N=A2μ^-1 dV, N_C=A2μ^-1 C are closed by commutation (finite-R convex confining potential, positive form gap); δN=j. Thus J0=〈N,C〉μ=〈dV,N_C〉μ. Use complex Fourier Hermitian 2form inner product half full Frobenius; pairing real after reflection.

Reference γ mass5/2, exact linear M=A2γ^-1 dV, P=A2γ^-1 C. Both closed, coefficients divide by a_k+a_l+a_{−k−l}. Corrected cross
  S=〈dV,P〉μ+〈M,C〉μ−aμ(M,P),
  J0=S+aμ(N−M,N_C−P),
where aμ is two-form Hodge Dirichlet form. Define R1=δγM−δμM, R2=δγP−δμP. Errors δμ(N−M)=Π_sol^μ R1, δμ(N_C−P)=Π_sol^μ R2. Therefore remainder is 〈Πsol R1, Πsol R2〉 and ordinary Cauchy; sharper real projection identity
  (〈R1,R2〉−||R1||||R2||)/2 ≤ remainder ≤ (〈R1,R2〉+||R1||||R2||)/2,
since 2Π−I norm1. Use sealed exact controlled full residual polynomial upper ||R1||<23.603 from fn_history_R3_hodge_score_control; fallback prior26.930623 also yields strict sign.

## 2. Essential full cubic average, not changing requested cross

True original passive μ and γ invariant under all 48 signed permutations of spatial axes, and dV,M,R1 invariant as tensor fields. Average C and P under these symmetries (average commutes with A2, δ and Πsol). Thus target J0 and corrected cross unchanged, while R2 projected norm reduced. Inversion included, averaged C real under simultaneous sign reversal with coefficient convention C_{-k,-l}=C_{kl} (real 2form), 96 nonzero ordered pairs. Orbit projection does not assume unrelated terms independent; actual expectation equality exact. This is mathematical symmetry averaging of the same original B cross, not an alternate camera/witness. Translation neutral already (charges sum zero).

## 3. Exact degree≤4 polynomial price

Closed forms permit aμ(M,P)=E〈∇M,∇P〉+E〈M,Hess U^[2]P〉, and similar norm P. For generic linear coefficient arrays m_kl,p_kl, derivative contraction constant half Σ m p; kinetic Σ (K_k+1)m_kl p_kl E S_{−k−l}; true quartic term
  (1/2) Σ_{k,l,k'} m_kl p_{k'l} E[X_{k+l} X_{−k'−l} (φ²)_{k'−k}],
original cutoff all retained. δγ form output p=Σ_{k+l=p} a_k m_{k,−p}:X_k X_l:_γ, including proper zero mean. Same for P. Thus
  ||R2||²=E||δγP||²+aμ(P,P)−2〈C,P〉μ,
  〈R1,R2〉=E〈δγM,δγP〉+aμ(M,P)−〈dV,P〉−〈M,C〉.
Aggregate all exact monomial coefficients before actual static quartic IBP/power interval, including cubic orbit equality. No stochastic estimates. Exact Gaussian cross checks aγ(M,P)=〈dV,P〉γ=〈M,C〉γ, ||δγP||²γ=〈C,P〉γ=aγ(P,P) PASS. Wick expectation uses matched pair products s(k)s(u). Code verifies closure C,M,P and real averaged C.

Corrected cross S∈[−.10079519948588,−.09833195228711]. P residual² upper .00000859154160736, norm ≤.0029311332. Residual cross ∈[−.01353529817681,+.00400219545418]. Directed rational outward endpoints in LEDGER.jsonl. Ordinary Cauchy already J0∈[−.169978736406,−.029148415367]. Half-projector improvement **J0∈[−.142154617035,−.0617390861]**, both endpoints strictly negative. Fallback R1 prior26.930623: [−.147031470161,−.056862232974] still strict. Unprojected sparse P fails ([−.2764,+.0725] approximate, preserved separately), averaging critical.

Thus actual pure J original R3 B linear↔quadratic weak instantaneous signed current cross is quantitatively negative on true μ, not just tail nonvanishing. True short-gap weak directional derivative 2 J0 nonzero (orientation f on first frame, g later, reverse order difference; exact sign in this convention). Finite h=.004 propagation may attenuate or cancel, not proved by this static certificate. No new data, no Gate D claim. Reproduce verify.py (raw optional --raw), exact rational guards and dependency hashes in LEDGER.jsonl; all bochner intervals previously actual strict. 
