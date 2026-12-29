# Original actual R3 passive pure-J² A finite-gap feasibility: a concrete 23-dimensional quadratic Ritz certificate and score bottleneck

Source-only mathematical development. Original true passive base R3 r=u=D=1,H=0, 123 real Fourier modes, original camera A closure a=(1,0), b=(1,1), c=(1,2), a+c=2b, h=.004. No physical integration or altered camera, no independent field calibrated branch. Existing protected original R3 active density/power/triangle moments cannot be used as true passive μ moments; earlier passive audit fn_history_bc_odd_reachability/ACTUAL_PASSIVE_LOW_PROBE_RAYLEIGH_AND_RITZ_ZH.md confirms. This packet derives new true passive numeric bounds using exact Gaussian polynomial moments only as analytic comparator, not actual latent law or new data.

## 1. Certified actual passive density bound, same r=1
Let γ have precision K+m, m=5/2 explicit fixed rational (not static matching). σ²=Σ retained (K_p+m)^−1≈3.3845327622, d=1−m+σ²/2≈.1922663811. μ/γ=e^-W/Zrel, centered potential difference
    W=(1/24)∫:φ⁴:_γ+(d/2)(||X||²−σ²).
True pointwise W≥−C from ∫φ⁴≥(||X||²)² and minimizing scalar quadratic, C=(3/2)(m−1)²+σ⁴/8+(1−m)σ²/2≈2.26848.
Exact Wick network pair momentum convolution gives ||W||₂γ≤.19024862. Use e^-tW−1+tW≤[(e^(tC)−1−tC)/C²] W² for W≥−C (integral Taylor), centered W, Zrel≥1. Exact rational positive Taylor exponential upper yields
    **μ/γ≤9.665<10,  Zrel≤1.045,  χ²(μ||γ)≤.6181.**
χ² upper from Eγ e^-2W−1 and Zrel≥1. Strongly improved normalization bound vs mere density sup. All numerical guards in verify.py strictly rational.

## 2. Physical 23-probe passive quadratic block (actual A observation charge)
For q=2b=(2,2,0), take all unordered p,l in retained ball with p+l=q, quadratic f_{p,l}=X_p X_l. There are exactly 23 probes. F=X_a X_c and G=X_b² belong. Original raw arrow uses F and bar G (complex pairing), no new detector; circle invariance lets real part be tested. These quadratics centered by nonzero charge.

True Gibbs Dirichlet Gram E_ij=Eμ Γ(bar f_i,f_j) is EXACT diagonal (distinct unordered charge pairs share no Fourier leg); for distinct p,l diagonal E S_p+E S_l, repeated diagonal4 E S_p. BL upper E S_p≤1/(K_p+1) and inverse Fisher lower ≥1/(K_p+1+Σ(K+1)^−1/2). Zero Fourier leg real covariance handled same normalization. True covariance Gram Gμ not diagonal; actual anisotropic even Poincare (prior proven) gives upper Loewner Gμ≼G_r, Gaussian diagonal covariance at mass r=1, using exact Dirichlet row identity with inverse K+r and factor1/2 (even parity). No protected active moment used.

New strict LOWER Gram inequality by Jensen under weighted Gaussian. For F any linear combination of this fixed charge block,
    Eμ|F|²≥Eγ|F|² exp(−Eγ[|F|² W]/Eγ|F|²)/Zrel.
Here Gγ diagonal with norm s_p s_l for distinct, 2s_p² for repeated. Exact Wick matrix of W4 part is rank1: Eγ[bar f_i f_j∫:φ⁴:/24]=(s_p s_l)(s_{p'} s_{l'}). W2 part diagonal, divided by Gγ entry equals d(s_p+s_l). Rank1 norm and maximum diagonal give uniform ratio ≤.100141. Thus
    **.8657 Gγ ≼ Gμ ≼ G_r.**
This is an actual nontrivial finite-dimensional passive bound from fixed physical model, not a Gaussian approximation. We can derive conservative Ritz eigenvalue interval [24.64,218.08] for true A_L=Π(−Lμ)Π, where Π is actual μ-orthogonal projection onto this specific 23 basis, not assumed invariant.

## 3. Exact polynomial residual and true two-sided Ritz error price
For f=X_p X_l, Gaussian Lγ f=−λγ f with λγ=K_p+K_l+2m. True residual
    R_f=(Lμ+λγ)f=−2d f−[X_l :φ³:_p+X_p :φ³:_l]/6.
Full original 123-mode Fourier convolution, exact Wick ordinary product contractions, rational normal-order norms. Verify.py computes Eγ|R_f|² and EγΓ(R_f) for all 23 rows. True Ritz offspace C=Q A Π has C f=−Q R_f (anchor λ f lies in Π). Gram lower and density upper give Frobenius upper
    ||C||² ≤ (10/.8657) Σ_i ||R_i||²_γ/Gγ,ii,
with exact sharper factor in code. Result κ=||C||≤28.693. This is actual true passive finite-dimensional residual PRICE independent of knowing exact Gμ. For F,G within block, exact symmetric two-sided Ritz Duhamel (prior fn_history_bc_odd_reachability) has no single linear residual because Q orthogonality:
    |〈F,P_h G〉−〈F,e^−hA_L G〉| ≤ (h² κ²/2)||F||μ||G||μ.
Thus at original h=.004 relative normalized-to-endpoint-norm-product coefficient ≤.006587, and for actual closure endpoints absolute bound
    **< 2.3×10^-5**.
Actual true finite passive block propagation CAN be controlled substantially better than previous one-arm raw residual price, once its matrix is known. But actual Gμ entries not obtained by these bounds; offdiagonal closure element in normalized Gram permits both ±.1 under these Loewner inequalities (exact code guard; not claim both are actual physical distributions). True matrix therefore cannot be populated from inequalities alone.

Also test first corrected polynomial OU trial
    u_t=e^−λt f+∫₀ᵗ Pγ,t−s e^−λs R_f ds
(degree≤4; no physical trajectory). True residual ∂_t u−Lμu= D_drift·∇(correction), D_drift=dX+P:φ³:/6. Exact Gaussian D norm ≤1.8771296. Vector-valued Gaussian hypercontractivity for degree≤3 gives ||D||₄ ||∇correction||₄≤27||D||₂||∇correction||₂, latter ≤t||∇R||₂ by passive Gaussian dissipation. True L² defect integrated ≤√10·27 h²||D||₂||∇R||₂/2. Exact prices:
| endpoint | ||R||γ | ||∇R||γ | raw one-arm h√10||R|| | one OU correction |
|---|---:|---:|---:|---:|
| F=X_aX_c | .07064950 | .70542367 | .000893654 | .000904479 |
| G=X_b² | .10314582 | .98601593 | .001304703 | .001264248 |
Hypercontractive absolute one-correction not enough; do not keep extending polynomial degree without a tighter actual source norm. The true two-sided finite Ritz scheme is more promising for passive bilinear propagation but does not itself pay weak perturbation insertions.

## 4. Source-only reference scale for pure J² A closure, not actual sign
reference_closure.py adapts exact normal-order rational Dyson/Wick algebra from prior pure-J reference for this precise charge closure and same comparator m=2.5. Connected diagrams at two quadratic insertions with four external roots (a,c,−b,−b) form a tree: no nonempty proper subset of external charges sums zero, so no disconnected partition; all tree edge momenta are subset sums. Retain all allowed subset charges (11 including0), exact support for this second Gaussian coefficient; no target-score selection. Wick fields compensated for Gaussian mean; uncompensated pure J differs by constant zero-mode field. Shift Gaussian zero mode by g mean/m, visible nonzero modes unchanged; induced order-g² drift is scalar linear gradient (−2g² mean/m KX) and gives zero first-order stationary arrow. Thus same second Gaussian coefficient for uncalibrated pure J in this Gaussian reference only. Exact rational exponent intervals give raw closure skew coefficient
    **[.000192940320,.000192940321]**, positive.
This is reference, not true u1 result. Raw one-arm errors above 4–7 times this size (before true score/source factors); corrected OU not materially better. Actual passive double-sided Ritz error <2.3e−5 is comparatively promising for propagation alone, not a bound on actual weak second arrow.

Actual score Hodge debt: Gaussian cubic pure-J score trial sγ from exact Fourier Poisson, including possible linear mean-field score (constant drift is gradient and cancels in jγ); jγ=V−∇sγ has exact Gaussian L² upper52.099335. True passive score sμ variational equation gives ||∇(sμ−sγ)||μ≤||jγ||μ≤164.753 via actual density≤10. This is rigorous but coarse, not lower bound on score error. In true second weak spectral matrix ledger, both odd score s, true j, second q and physical D1/T1 mixed reached functions remain unknown. Weak first A arrow parity zero, so do not compare an irrelevant raw first-order score fee and call actual second arrow impossible. Need signed source-specific cross cancellations or true source norms, not global score size. Existing original active density/phase-current certs not passively transferable.

## 5. Precise next finite matrix burden, conclusion
The 23 even charge-2b basis suffices to represent original closure endpoints. True Gμ moments degree4, true Dirichlet moments degree2 (diagonal), actual residual norm bounds now paid. To evaluate actual weak A response via previously established second-score Gram/Dyson, additionally need actual passive odd charge-2b probes reached by T1/D1 (cubic, plus through s/score multipliers higher), true odd neutral stationary s Poisson variational Gram/forcing, even q endpoint or equivalent source dual, and actual mixed operator matrix/remnant norms. True spectral truncation of only quadratic block cannot substitute odd propagator. This ledger gives a feasible small initial even block, but no existing certified actual passive static Gram/mixed score rows. A degree3 charge-2b candidate odd block and neutral score basis possible, but genuine passive moment constraints through degree6/8/10 and score residual pricing would be needed, not newly inferred from active archives. **Actual finite-h pure J² original A weak sign remains INCONCLUSIVE.** No physical acquisitions; no large graph repeated.

Reproduce in this folder: python verify.py > LEDGER.json; python reference_closure.py > REFERENCE.json. Exact rational guards for true density, Gram/eigen/residual/error bounds and narrow reference intervals. JSON decimals are displays of checked rational enclosures; no confidence intervals. Gate D unchanged, not original finite-drive claim.

## Addendum: actual charge/parity spectral floor from root independent theorem
Root's actual passive Witten spectral charge shortest-path bound gives λ(2b,even)≥38, beyond crude Ritz matrix bracket. Since actual quadratic Ritz space and its residual C both lie in same even charge, and true P_t and Ritz E_t both contract e^-38t, exact two-sided simplex price improves by a common factor e^-38h=e^-.152<.859:
    raw passive Ritz closure pair absolute <2.3e−5 ×.859 <1.976e−5.
No charge crossing in this computation. Gaussian degree2/4 residuals in same charge have Gaussian rate≥41 (shortest two b masses), so raw one-anchor fee and one-OU correction fee can similarly each be multiplied by e^-38h (actual true passive contraction outer segment, Gaussian λ≥41 inner segment). This is modest actual strengthening, neither comparative charge spectral gap nor Ritz bound controls weak odd insertions T1/D1 or stationary s/q source. Their actual charge/parity floors can help time weights once source norms known, but not supply missing matrix elements. No sign claim changes.
