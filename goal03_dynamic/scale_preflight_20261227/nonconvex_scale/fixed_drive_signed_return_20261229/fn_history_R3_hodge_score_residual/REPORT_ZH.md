# True R3 passive pure-J score gradient residual: exact weighted two-form Bochner price

Actual original R3 passive μ, r=u=D=1,H=0, 123 real Fourier modes, K=9|k|². Physical pure J source V=−2P(φKφ). No physical data, no simulator. Gaussian γ mass m=5/2 retained from prior actual Ritz analytic comparator, not actual passive path. This is a genuine improved actual score approximation error, not sign of original finite-gap weak arrow.

## 1. Exact 2-form dual and convention
Let sμ actual centered passive Poisson score and sγ Gaussian counterpart (include linear mean-force score for uncalibrated J; constant force curl zero). Wγ=V−∇sγ solenoidal under γ. Define exterior weighted adjoint δ and Hodge Laplacian A_k=dδ+δd. In complex Fourier covector coordinates (physical one-form V·dX=Σ V_-l dX_l):
    dV_{kl}=2(K_l−K_k) X_{−k−l}
    M_{kl}=c_{kl} X_{−k−l},
    c_{kl}=2(K_l−K_k)/(a_k+a_l+a_{−k−l}), a_k=K_k+5/2,
if all three modes retained, else0. This is exact A2^γ^-1 dV: linear coordinate OU eigenvalue a_m plus two Hessian eigenvalues. Closed dM=0 by cyclic numerator telescoping, checked all retained triads. Weighted Gaussian δγ M=Wγ; exact independent Wick validation below. Define Wμ=δμ M; exactly true μ-solenoidal because δ²=0. Then ∇(sμ−sγ)=Π_grad^μ(Wγ−Wμ) and
    ||∇(sμ−sγ)||² ≤ ||Wγ−Wμ||²_μ
      = Eμ||Wγ||² + Eμ||δμ M||² − 2 Eμ〈dV,M〉.
Since dM=0, actual 2-form Weitzenböck energy
    ||δμ M||² = Eμ||∇M||² + Eμ〈M,Hess U^[2] M〉.
All degree≤4 polynomials! No global score norm or degree8 residual of pointwise δ change needed. Norm of 2form half full Frobenius; vector unitary Fourier norm exact. Finite-R smooth closed polynomial domain through true confinement; root same identity independently.

## 2. Exact combined polynomial coefficient ledger, true static quartic bounds
Physical Wγ output p (including zero mean subtraction):
    Wγ_p=Σ_{k+l=p} w(k,l) :X_k X_l:γ,
    w(k,l)=(a_k c_{k,−p}+a_l c_{l,−p})/2.
Exact Gaussian Wick norm from this independently equals prior jγ norm52.099335 and equals exact 〈dV,M〉γ=||∇M||γ²+Hessγ form by rational code guards. This verifies sign/metric and derivative normalization, not just approximate simulation.

Actual Hess U = diag(K+1)+(u/2)P M_{φ²}P. Kinetic part of 2-form energy Σ_{k,l}(K_k+1)c_kl² E S_{−k−l}; ∇M norm constant 1/2 Σ c². Cross −2〈dV,M〉=−2Σ(K_l−K_k)c P_{−k−l}. Wγ squared includes actual quartic and zero-mode subtraction −2 z0 Σ w(k,−k) S_k+z0², z0=Σ w(k,−k)s_k. Combine all quadratic/constant coefficients before interval.

For quartic Hess term use covector Hermitian matrix coefficient (φ²)_{k'−k}; exact contraction after x=k+l,y=−k'−l:
   E〈M,Hess_quart^[2] M〉=(u/2)Σ_{x,y} H(x,y) E[X_x X_y (φ²)_{−x−y}],
   H(x,y)=Σ_l c_{x−l,l} c_{−y−l,l},
with original retained mask in every coefficient. This is same as full real Frobenius contraction, no separability assumption. Combine with Wγ raw quartic term before intervals. For unordered zero-total-charge quartet (r1..r4), summed ordered permutations coefficient
   [4/∏multiplicity!] Σ_{I,|I|=2} [w(r_i,r_j)w(other pair)+(u/2)H(r_i,r_j)],
where p+q outside retained makes w=0 and c respects all cutoffs. Group exact cubic reflection/permutation orbits; law invariant under these. There are 25,491 unordered quartets, 782 cubic orbits, all represented with multiplicity. Quadratic terms use actual refined true passive P intervals; quartic terms use previously sealed all-charge generalized fourth IBP / weighted power product bounds via fn_history_R3_passive_gram_all/bochner.py definitions. No unsupported true sixth/eighth moments. Each term interval sign-directed after exact coefficient cancellation, not summing separate huge Hodge energies.

## 3. Result
True combined quadratic+constant interval [−15098.07883,−15040.03782], true quartic interval [14686.72158,15765.29627] (power terms [14728.67715,15773.81665], remaining offdiagonal quartic [−41.95557,−8.52038]). Full squared residual cannot be negative (coarse interval lower negative irrelevant); actual upper ≤725.25845. Therefore
    **||∇(sμ−sγ)||_{L²μ} ≤26.930623.**
Previous crude actual Hodge projection bound via density comparator ||Wγ||μ cap164.753; new actual two-form/Bochner bound improves by factor >6.1. Still too large to infer actual weak finite-gap sign at ~1e−4 signal by an ordinary absolute transfer; actual directional source cancellation needed. Largest remaining uncertainty is actual power products, not hidden degree8 residual. A further exact control variate using stationary mode Gibbs IBP can potentially reduce; this base result independently sealed.

Reproduce verify.py: exact rational finite enumeration of Fourier c,w, quartic orbits and prior actual static intervals, rational integer sqrt for upper. Source dependency is bochner.py prior verified helper; no re-running physical models. Exact Gaussian identity guards PASS; no stochastic estimates. Gate D unchanged.
