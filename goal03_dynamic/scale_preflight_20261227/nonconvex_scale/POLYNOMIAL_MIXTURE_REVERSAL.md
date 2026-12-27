# Direct polynomial sign-mixture KL upper with a constructive physical reversal coupling

Original positive-mass R3 continuous active model and fixed camera A, no physical field change. This is a new theoretical upper route, numerically unpriced. It avoids reverse-score reconstruction and exponential rare-tail losses. No scale or Gate D claim.

## 1. Global polynomial upper for equal sign Gaussian mixtures

After whitening detector noise and translating Q center, let P=½N(e+u,I)+½N(e−u,I), Q=½N(v,I)+½N(−v,I). Write w=v−u, a=u·Z0, q=w·Z0+v·e where Z0~½N(u,I)+½N(−u,I). The exact conditional KL is
    D(P||Q)=||e||²/2+(||v||²−||u||²)/2
             + E[log cosh(a)−log cosh(a+q)].
The global scalar bound sech²(s)≥1−s² (|tanh s|≤|s|) gives Taylor integral
    log cosh(a+q) ≥ log cosh a + q tanh a + q²/2 − q²(a²/2 + a q/3 + q²/12),
for all real a,q. Exact binary Gaussian posterior identity E[Z0 tanh(u·Z0)]=u, E tanh=0. Therefore
    D(P||Q) ≤ ½(||e||²−(u·w)²−(v·e)²)
              + ½ E[a²q²]+⅓ E[aq³]+(1/12)E[q⁴].
This is globally valid, no event restriction, no unknown likelihood or exponential moment, and zero if e=0 and contrasts agree. Take minimum with same-sign Gaussian bound ½(||e||²+||w||²), and with sign v→−v since mixtures unchanged.

Set A=||u||²,B=||w||²,C=u·w,E=v·e (scalar); conditional Gaussian elementary moments give exactly
    E[a²q²]=B(A²+A)+C²(A²+5A+2)+E²(A²+A),
    E[aq³]=C³(A+3)+3CB(A+1)+3E² C(A+1),
    E[q⁴]=C⁴+6C²B+3B²+6E²(C²+B)+E⁴.
Here E denotes scalar dot in the algebra, not expectation on left. In weak-drive regime e=O(g²), u,v=O(g), leading upper coefficient equals ½||e||²+¼||uuᵀ−vvᵀ||_F², plus higher powers, exactly leading conditional KL (not a loose ordinary transport cost O(g²)). Independent 1D quadrature verifies upper including large shifts; at sample a=.01, e=.5 a²,u=.7 a,v=.45 a, KL1.45660297e−9, polynomial upper1.45665057e−9 (ratio1.00003268). This is probability algebra, not a physical numerical example.

## 2. Constructive physical stationary forward/reverse coupling, no unknown μ conditionals

Take original passive continuous gradient diffusion Y on two-sided time in stationary Gibbs law. It is reversible; Y^r_t=Y_(T−t) has same stationary Markov law. Its innovation W^r reconstructed from (dY^r−B_0(Y^r)dt)/sqrt2 is Brownian in its reverse natural filtration. Forward W likewise. Original physical active drifts B_±g have verified global synchronous contraction for |g|≤.02. Define X_σ as its unique stationary pullback from W, and X^r_σ from W^r. Then the physical forward and literal reversed five-frame sign-pair films have a joint coupling, with a **common actual reversible passive path** anchor. At g=0, all four visible films agree exactly after reverse permutation. Camera A sign equality follows global inversion + half translation with odd kx, so each sign mixture is actual same A observation law. Detector noise remains original, independent of latent pair.

Condition on coupled latent paths, whiten means and form P/Q Gaussian mixtures; data processing gives camera I_A≤E[conditional polynomial bound]. This uses true stationary physical laws; does not require score model, static density ratio or conditional sampling of an approximate reverse. Pathwise stationary parameter derivative bounds at original fixed box from previous contractive tangent proof imply even shifts O(g²) and sign contrasts O(g) in every Lp. Polynomial formula then gives I_A=O(g⁴) with explicit coefficient bound from forward/reversed response derivatives, no rare-tail exponential. More precise asymptotic leading upper uses e2=(1/2)(second active response forward−reverse), d1P,d1Q first responses:
    limsup I_A/g⁴ ≤ E[½||e2||²+¼||d1P d1Pᵀ−d1Q d1Qᵀ||_F²].
Prove by polynomial expansion and uniform high moment derivatives, no Gaussian approximation to physical stationary law. This is fixed original box only; no uniform R claim and actual coefficient may be too pessimistic if latent coupling poorly aligned. Numerical confidence/error still needed.

## 3. Numerical reversal innovations pilot

Reversible passive MH trapezoid core at H_ref=0, exact-in-law Gibbs reference start. Each accepted passive transition x→y has reverse proposal innovation z^r=c^-1(F(x)−M(y)); conditional uniform reverse acceptance drawn on [0,α(y,x)]. On rejection x=y, redraw independent proposals and uniforms from q_x until rejection, producing exact reverse innovation conditional on rejection. Detailed balance gives same iid proposal/uniform law in reverse filtration. Reconstruct reverse steps at independent checkpoints (floating numeric root, not exact arithmetic). Actual numerical active ± split around same passive-MH proposal with common innovations, start from passive endpoints and burn independently forward/reverse; at g=0 identical anchor. This proposal is diagnostic numerical physics (no actual source change), not a priced physical kernel. Fresh seed606 n8 h=.004 burn1.6 both ends, sample.8, fixed five frames .004, original A noise; running. Evaluate prior χ²/min transport bound; new polynomial upper can be reconstructed conservatively from recorded moments. If too large, coupling is not a useful numerical certificate; do not keep tuning anchor indiscriminately.

## 4. Common stationary pullback antithetic witness MLMC pilot (original R3)

Fully implicit linear exact actual active kernels with same q=2.974+K, common Gaussian start, physical plus, physical minus via mirrored plus copy with **opposite stored initial** and innovations, and passive numerical baseline. At g=0 all physical copies exactly identical in ideal solver, so no reference rejection or late sign-lag noise. Use full frozen A movie and exact OU whole-window control at every level; finite-time control expectation has stationary limit because endpoint coboundary bias decays with burn. Fine burn4.0, coarse3.2, h=.004/.002, shared OU on overlap and terminal sample1.2, seed605 n12. (Initial seed604 aborted before meaningful outputs because mirrored initial sign was wrong; corrected implementation.)
- Individual plus raw fixed SE ≈3.66e−6. Antithetic passive-subtracted raw orbit SE≈4.00e−8, full OU antithetic orbit SE3.51e−8 (gain10874 variance relative raw fixed; ~2.14× over plus-only OU orbit).
- Antithetic OU full A mean2.10808e−8→2.07893e−8. Paired difference −2.914e−10±7.161e−10 empirical SE vs raw fixed delta SE2.686e−8 (1406.69× paired variance decrease). A actual mean remains unresolved; finite burn/continuum not certified.
- Avoid biased passive subtraction at one step: it is exactly valid in *continuum limit*. At each finite step subtract same passive numerical algorithm consistently across telescope. Reversibility holds for true continuous passive limit, not assumed for implicit numerical passive.

Mathematical exact estimator: h_l=.004 2^-l, T_l=T0+c l (c>log2 for physical contraction exponent1), same Gaussian starts independent of overlap innovations, exact coupled fine/coarse OU increments. Define Z_l=½(F_l(g)+F_l(-g))-F_l(0) including same OU control and fixed physical frames, average over fixed terminal interval. Strong uniform order1 and stationary pullback bound give ||Z_l−Z_(l−1)||₂=O(2^-l) as before. Strong first/second active derivative order1 follows by differentiating implicit monotone solve (A−DB)J=A J_old+D_a^0, (A−DB)K=A K_old+D²B[J,J]+2 DD_a^0 J; uniform polynomial derivative moments, local OU defects polynomial with centered martingale O(h^1.5), conditional mean O(h²); lower tangent error drives next stable equation. Pullback tangent burn error polynomial T_l² times e^-T_l. Central difference integral applied to coupled level difference gives ideal exact-solve ||Δ_l(g)||₂=O(g²2^-l). Random single level p_l∝2^-1.5l yields finite expected work and variance and unbiased actual continuum witness, with weak-drive variance O(g⁴) at fixed original model. Finite residual error O(h²) in state adds level error independent of g but summable; price separately. This does not yet give a numeric finite confidence interval or upper KL. 

## 5. Negative reversal-anchor pilot outcome
Seed606 reference acceptance .9944; 45 rejected forward proposals, 7576 conditional reverse attempts, reverse step consistency checks passed. Active finite-burn coupled shift upper screen: previous exponential/transport min mean15.3064 nat (not an actual KL), paired even shift squared mean15.093, rank2 contrast tensor difference norm² mean3245.73. New polynomial replay using only archived shift norms and maximizing over Cauchy interval of (e·v)² gives mean14.3888, combined14.3885, median1.5567. Far too large versus 1e−8 scale. **Do not use this particular reversible anchor shared-trajectory coupling for a numeric physical KL certificate**; continuous exact identity and global polynomial upper remain correct, but coupling must be far more closely matched at conditional camera level. No stationary physical upper or impossibility of all couplings established.
