# Actual R3 direct Hodge residual: gradient error reduced from 23.603 to 7.355, centered score error below 2.256

Original true passive interacting R3 r=u=1,K=9|k|²,D=1, H=0. Pure physical J source V=−2P(φKφ), same analytic γ stiffness K+2.5. No physical sampling or fitting. Earlier degree-four true Bochner polynomial combined interval gave residual <23.603 after exact Gibbs controls. It subtracted large separate terms. A stronger direct route pays degree-eight Gaussian comparator moment EXACTLY using low-rank Wick polynomial, transferring once by previously certified true μ/γ≤9.665.

## 1. Direct residual, not difference of large energy estimates

For closed linear primitive M=A2γ^-1 dV, coefficient M_{ij}=c_ij X_{−i−j}, c_ij=2(K_j−K_i)/(a_i+a_j+a_{−i−j}). δγ M=Gaussian solenoidal jγ, δμ M true μ-solenoidal. In physical output p:
    R_p = (δμ M−δγ M)_p
       = Σ_{k:p−k retained} c_{k,−p} X_{p−k}[ d X_k + (1/6):φ³:_k ],
    d=1−5/2+Σ s_k/2, s_k=1/(K_k+5/2).
This follows from δ adjoint difference with gradient of actual tilt W=U−Uγ; complex derivative index -k. It has only ranks 0,2,4 in γ Wick basis. Gradient error ∇(sμ−sγ)=−Π_grad^μ R, solenoidal error jμ−δμM=−Π_sol^μ R, so each norm ≤||R||μ.

Exact Wick combinatorics:
- Rank four coefficient for retained multiset roots A summing p: sum over all singled slot occurrences c_{p−x,−p} / product multiplicity factorials. This is cubic permutation count /6.
- Rank two: d Σ ordered c_{k,−p}:X_kX_{p−k}: plus (1/2 Σ_k c_{k,−p}s_{p−k}) Σ_{a+b=p}:X_aX_b:. The factor 3 contractions /6 exact, repeated roots included. Rank zero d Σ c_{k,0}s_k only output p=0.
- Orthonormal complex Fourier Wick monomial norm²=Π n_k! s_k^{n_k}. Cubic orbit averaging reduces output to 10 orbit representatives, weighted their exact sizes.
Exact rational code check.py sums Gaussian total vector norm² 5.596600806560779. Thus true full residual norm
    **||R||μ ≤ sqrt(9.665 × 5.596600806560779) < 7.355.**
This is a genuine entire residual, not just gradient, and strictly improves prior controlled Bochner23.603. Independent raw Wick enumeration of all ordinary monomials for representative p=0, (1,0,0),(1,1,0),(1,2,2) verified exact same rank norm values (root crosscheck covers 0,b,122; independent reviewer 0,a,122), complex conventions audited.

## 2. Actual charge-weighted scalar score error

Let e=sμ−sγ centered under actual μ, A0=−L0, A1=A0+Hess U. Scalar gradient equation A0 e=−δμ R. Witten intertwining/Bessel gives
    ||e||² ≤ <R,A1^-1 R>.
Actual R vector output even field parity and charge p. Actual A1≥diag(A0+a_p^0); charge scalar even gap w(p,+)=9||p||1+least even≥max component for p≠0. p=0 includes constant and centered even gap≥2. Thus true weighted upper (no high-low independence)
    ||e||² ≤ 9.665 Σ_orbits count(p) ||R_p||²_γ/(K_p+1+w(p,+))
where w(0,+)=0 in conservative unshifted bound. Exact weighted sum 1.61227318958, so
    **||sμ−sγ||₂ < 3.948.**
Use for full physical J source (unit amplitude), not for fixed g=.02 true nonlinear score.

Improve further with actual known zero-mode mean. Eμ R_0 = −Eμ δγ M_0 because δμ row is divergence and integrates to0. Using actual refined powers,
    Eμ δγ M_0 = Σ_k a_k c_{k,0}(P_k−s_k) ∈[.272730040161,.480123897701].
Take rational α midpoint of exact certified interval ≈.376426969. Modify trial scalar sγ by +α X0 (no physical shift or parameter change). Then residual constant mean ≲.104, and centered zero row has even gap≥2 so denominator3 rather than1. Its actual variance ≤9.665×nonconstant Gaussian rank2+4 norm², subtracting Gaussian mean as comparison; other rows unchanged. Exact rational guard gives
    **||sμ−(sγ+α X0)||₂ < 2.255454.**
This is trial-score approximation error, not total actual score norm; never substitute it for total score amplitude unless the explicit trial is included in the response. The shifted trial remains centered by actual field inversion.

## 3. Reusable exact shifted full physical score polynomial for Agent3 Peano proof

Agent3 actual R3 curvature method uses mathematical translation X=Y+42g e0 (not tuning external field) and original physical tangent
    V_shift=β−42∇∂_0U = −V_J−Vλ−42∇(X0+∫φ³/6).
Gradient score exactly equals its centered potential, no approximation. With Vλ=∇∫φ|∇φ|², explicit actual shifted score trial
    **s_trial=−(sγ,J+α X0)−∫φ|∇φ|²−42X0−7∫φ³**
satisfies ||s_shift,μ−s_trial||₂<2.255454. score_trial.py constructs the exact rational polynomial by integrating V_J−δγM rowwise and verifies its gradient exactly equals the Gaussian physical gradient component (degree-three/linear), then includes the known gradient potentials. SHIFTED_PHYSICAL_SCORE_TRIAL.json gives all terms, not an empirical fit. No new physical observations.

In Agent3 gap/curvature.md Eq(9), for true residual M of the dynamic trial (distinct from Hodge primitive called M here), split μ(s M)=μ(s_trial M)+μ((s−s_trial)M), with s_trial part explicitly included in signed source polynomial J correction rather than discarded. The latter residual uses 2.256×||M||₂ instead of 17.614×||M||₂; δγ transfer as appropriate. Full second density residual ν still needs its own signed Poisson approximation. This does NOT by itself close Peano four-lag error or actual full A movie rank.

## 4. Scope
All exact arithmetic/moment bounds use original passive interaction and analytic Gaussian only as upper comparator. The new gradient/solenoidal error cap can also be substituted in previous actual R3 Hodge skew finite-gap error ledgers, but must recompute actual signed margins. No large-R global convexity or critical scale conclusion; no physical acquisition/confirmation. Gate D remains open.
