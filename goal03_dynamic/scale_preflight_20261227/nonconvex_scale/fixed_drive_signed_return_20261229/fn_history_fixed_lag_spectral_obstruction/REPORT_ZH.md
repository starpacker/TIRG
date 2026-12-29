# Non-invariant observation: explicit passive Markov spectral obstruction at all four frozen lags, including affine sign-even weak second current

Original TIRG goal: true weak projected current nonzero at finite R does not automatically imply weak movie direction nonzero at original h=.004. Here give precise mathematical obstruction and an actual passive-spectrum sufficient certificate. No physical data, no changes to original camera, no M1 negative proof. Auxiliary example is a finite reversible Markov reference with affine perturbation and exact sign parity, not a Gaussian approximation.

## 1. Explicit spectral fixture (first order)
Fix actual h=.004. Choose δ=(log 2)/h, so z_j=e^(-δ jh)=2^-j, j=1,...,4. Use N=9 finite states with uniform invariant law. Observation consists of a 3-group partition, three states/group. Mean-zero observed subspace dimension2; choose orthonormal contrasts a,b in uniform L², orthogonal to constant. Pick five-dimensional subspace S in b^⊥ ∩1^⊥ containing a, orthonormal η_1,...,η_5 such that a=Ση_i/√5. Such an orthonormal rotation always exists, with four additional hidden directions. Observe only group, or a real code for group with independent Gaussian detector (then every conditional single-frame bounded observation test belongs to group subspace).

Define symmetric positive passive A=μ(I−Π_const)+δΣ_i i Π_{η_i}, L0=−A. Here μ>5Nδ ensures every off-diagonal of A is negative: −μ/N+δ B_ij, |B_ij|≤5; row sums zero. Thus L0 strictly positive off-diagonal irreducible Markov rates, reversible uniform law. b eigenvalue μ, η_i eigenvalue μ+iδ. Define skew operator
    T=Σ_i t_i(η_i b^*−b η_i^*),
with inner product uniform, T1=0 and T*1=0. L_g=L0+gT is Markov with same uniform stationary law for all sufficiently small signed g, since passive offdiag strictly positive. True passive positive exponential semigroup P_t=e^−tA. Projected weak current P_obs T P_obs can be nonzero.

First antisymmetric weak semigroup coefficient is 2∫ P_{t−s} T P_s ds. On two observed contrasts, only one skew matrix entry; half coefficient
    H(t)=〈a,∫₀ᵗ P_{t−s} T P_s b ds〉
        = e^−μt Σ_i t_i/(√5 iδ) (1−e^−iδt).
Choose polynomial p(z)=(1−z)∏_{j=1}^4(z−2^-j)=Σ_{i=0}^5 p_i z^i. Since p(1)=0, p(z)=Σ_{i=1}^5 (−p_i)(1−z^i). Thus t_i=−√5 iδ p_i yields exact
    **H(t)=e^−μt p(e^−δt).**
Then H(jh)=0 for every original j=1,2,3,4, yet H'(0)=−δ p'(1)=δ∏(1−2^-j)>0. Therefore projected current nonzero, but every bounded original partition detector two-frame test has zero weak direction at all four lags. The observation compression has constants plus two-dimensional contrast; skew constant entries zero, one scalar entry above exhausts. For arbitrary bounded joint test, pair group joint law weak skew matrices zero, hence same after independent Gaussian convolution. Nontrivial spectral cancellation, not simply existence of analytic zeros. No claim full five-frame test also zero in fixture.

## 2. Affine physical-sign perturbation fixture with observable R parity and nonzero WEAK SECOND projected current
Augment above x-chain by independent hidden z=±1 autonomous flip process with rates z→−z of λ(1−gc z), c>0, λ>0. Stationary π_g(z)=(1+gc z)/2, E_g z=gc exactly. Modulate x generator at given z by L0+g z T. Entire joint generator affine in g, Markov for small g, true stationary law uniform x ×π_g(z), since x generator preserves uniform at every z and z autonomous. Passive g0 reference symmetric reversible product. Internal involution z→−z exchanges drive signs g↔−g and fixes observed x-group movie. Thus exact observed R-even sign symmetry, no first weak direction.

Conditional on z(t) path, x has inhomogeneous actual generator L0+g z(t)T. Expansion to order g²:
* one T insertion g∫ E_g z_s P_{t−s}TP_s = c g² ∫ P_{t−s}TP_s, exactly since stationary mean cg;
* two T insertions order g² integrated with E_0[z_s z_v]; this kernel is symmetric after transpose (T*=-T twice) and reversing time simplex, because passive z stationary reversible and real correlation depends |s−v|. So no second arrow from this term.
Constant z0 law effect is already retained through E_g z_s. Consequently second antisymmetric observed pair coefficient is exactly 2c H(t) on a,b, and same zero at four lags, derivative at0 nonzero 2cδ∏(1−2^-j). This is a true **affine generator**, genuine stationary first score (z mean response), observed internal parity and sign-even g² projected current. It meets the abstract properties often invoked for original M1 weak theorem while disproving the universal implication. No Gaussian latent approximation or artificial g² generator needed. This auxiliary chain is not original M1 nor an actual critical counterexample. Full five-frame multi-gap tests may still show nonzero; precise obstruction concerns implication for at least one of the four two-frame lags.

## 3. Actual passive M1 two-frame weak spectral certificate (not computed)
Use actual passive μ, L0=−A selfadjoint, true stationary log density ratio ℓ_g=g s+g²q+o(g²), actual V·∇ perturbation, j=V−∇s, L0 s=div_μ V, L0 q=j·∇s as root. Conjugate actual stationary semigroup into true passive L²(μ) by multiplication exp(ℓ_g/2), not changing original observation. Exact generator expansion:
    L^U_g = L0+g(D1+T1)+g²(D2+T2)+o(g²),
    D1=−(1/2)L0 s (multiplication), T1=j·∇ skew,
    D2=(1/4)|∇s|²−(1/2)V·∇s (multiplication),
    T2=−∇q·∇−(1/2)L0 q skew.
Derive by conjugating L0+g V∇: drift gV−∇ℓ and scalar potential (|∇ℓ|²/4)−L0ℓ/2−g V·∇ℓ/2, then remove half passive divergence of added drift to split skew. Actual stationary endpoints transform F_g=e^(ℓ_g/2) F, G_g likewise, where F,G are original single-frame Gaussian-conditioned bounded detector tests (not changed observation). At finite R, true polynomial moment/localized weak domain and path expansion already established in root report, so time-integrated weak Duhamel in test pairings.

Define for passive P_t,
 I_B(F,G;t)=∫_{a+c=t}〈P_a F,B P_c G〉 da,
 I_{B,C}(F,G;t)=∫_{a+b+c=t}〈B* P_a F, P_b C P_c G〉 da dc,
where simplex variables nonnegative. Then true second weak pair direction contrast coefficient is
    **A2(F,G;t)=2 I_T2(F,G;t)+2 I_{D1,T1}(F,G;t)+2 I_{T1,D1}(F,G;t)
                       + I_T1(sF,G;t)+I_T1(F,sG;t).**
First coef 2 I_T1(F,G;t). Derive second antisym Dyson series: D2 symmetric cancels; two D1 and two T1 cancel under transpose and reversed simplex; mixed D1/T1 survive twice; true endpoint multiplier s/2 on each side times first coefficient gives last two terms. q stationary endpoint not omitted: T2 includes −∇q·∇−L0 q/2 and is exact skew piece. This is same content as root path martingale source in spectral form, not weak replacement of fixed-drive dynamics.

With actual orthonormal eigenbasis of passive A (or spectral resolutions), each one-insertion matrix element carries positive kernel
    k_t(λ_i,λ_j)=∫₀ᵗ e^−λ_i a−λ_j(t−a) da,
and each two-insertion element simplex kernel
    k_t^(3)(λ_i,λ_m,λ_j)=∫_{a+b+c=t}e^−λ_i a−λ_m b−λ_j c da dc.
Individual kernels positive, but actual signed matrix coefficients not generally common sign after original camera compression. Fixture proves positivity of kernels alone insufficient. If for a given actual F,G all combined coefficients share sign and some nonzero at chosen lag, this is one direct sufficient check, not known actual.

## 4. Specific finite spectral truncation residual ledger for actual fixed-gap proof
Let Π exact finite passive spectral projector, Q=I−Π and A≥Λ on ran Q. Use same actual original test functions F,G (including sF endpoint functions) projected mathematically for calculation. Compute finite spectral matrix T1,T2,D1 and coefficients F,G,sF,sG; evaluate above at t=h,2h,3h,4h. No physical simulator needed. To rigorously exclude zero it suffices some finite value magnitude > corresponding signed residual cap.

For one insertion, exact error by replacing F and G sequentially, using adjoint transfer for second term:
 |I_B(F,G)−I_B(ΠF,ΠG)|
 ≤∫₀ᵗ [e^−Λa ||QF|| ||B P_{t−a}G||
          +e^−Λ(t−a)||QG|| ||B* P_a ΠF||]da.
Can price either via sup true source norms times (1−e^−Λt)/Λ, or via true L²-time source norms with (2Λ)^−1/2. No B action directly on unknown discarded endpoint needed. Operator B may unbounded; certificate needs these actual polynomial/score source norms, not generic bounded T.

For double insertion define actual endpoint source residuals
 r_B(a)=||B* P_a QF||,    r_C(c)=||C P_c QG||.
Approximate by finite matrix with all three arms projected. Difference bounded exactly using triangle and passive contraction:
    ∫_[a+b+c=t] [
       r_B(a)||C P_c G||
       +||B*P_aΠF|| r_C(c)
       +e^−Λ b ||Q B*P_aΠF|| ||Q C P_cΠG|| ] da dc.
Last term is true middle high term because Π,P_b commute and Π/Q crossed pairings vanish. Endpoint residual norms may alternatively be bounded by shifting B,C onto opposite propagated sources (explicit one more composed operator) or certifying actual differences B*P_aF−B*P_aΠF directly. This is concrete finite-lag sufficient ledger with specific source classes (actual s,q, true first gradient and stationary score), no repeated small-gap extrapolation. Use weighted error sums with above coefficients. If finite Ritz chosen rather than exact spectral subspace, include its actual form/dynamical residual; do not assume commutation for approximate projectors.

Current existing original finite-R tail weak sources show nonzero local projected current, not this fixed-gap matrix and endpoint/inner source norm ledger. No actual passive low spectral matrices or certified residuals for all these terms found from existing files, so no fixed-gap proof by this route at present. Weak finite-R nonzero itself would still not prove original finite-drive p/J or critical uniform slope. Gate D unchanged, no data/new computation.
