# Actual weak-drive camera KL coefficient from conditional path response

Original fixed finite physical box, continuous stationary diffusion, actual fixed camera and additive Gaussian detector. External source remains zero. This theorem expresses the actual **weak-drive leading coefficient**, not the finite-g=.02 KL, nor a scale-uniform limit/critical exponent. It extends the passive reversal coupling in POLYNOMIAL_MIXTURE_REVERSAL.md, and removes latent hidden-path conditional overpricing at leading order.

## 1. Conditional response identity

Let L denote the shared stationary passive anchor path and both active pullback histories. The passive movie's clean visible mean is V(L), and C0=V+Σ^(1/2)Z, Z standard real Gaussian independent of L (proper complex detector treated in real orthonormal coordinates). The physical forward/reverse sign-mixture means have whitened deviations D_{P,±}(g), D_{Q,±}(g) from V. With original uniform contraction on |g|≤.02 and polynomial moment/tangent bounds, in all finite Lp,
    D_{P,σ}=σ g d_P+g² e_P+o(g²), D_{Q,σ}=σ g d_Q+g² e_Q+o(g²).
Here e is half second response; Q formed using same passive path reversed and stationary actual pullback from reconstructed reverse Brownian. At g=0 both anchors coincide. Camera A sign equivalence is exact by field inversion plus half translation, so these mixtures are the actual original A laws, not an augmented camera.

For each observed c, exact density ratio to passive observed baseline P0 is
    p_g(c)/p_0(c) = E[mean_σ exp(D_{P,σ}·Z−||D_{P,σ}||²/2) | C0=c].
Same Q. This is direct Gaussian convolution of actual shifted path, no reverse score or density approximation. Taylor coefficient of their difference at g²:
    S(L,Z)=(e_P−e_Q)·Z
             + ½ [ (d_P·Z)²−(d_Q·Z)²−||d_P||²+||d_Q||² ].
    s_A(C0)=E[S(L,Z)|C0].
This is a conditional response to **noisy observed passive camera**, not to hidden path nor clean visible frame alone. In particular it can remove much more cancellation than averaging a Gaussian-mixture KL for each hidden realization.

## 2. Leading coefficient equality despite potentially unbounded shifts

Claim at original fixed box:
    I_A(g) = (g^4/2) E_{P0}[s_A(C0)^2] + o(g^4).
Proof details: for small g and any fixed 0<α<1, define common latent good event G_g on which all four shift norms≤|g|^α. Because D=O(g) in every Lp, high moments yield complement probability decaying faster than any chosen power of |g|. The paired forward/reverse latent coupling and sign label is shared for both laws. Data processing conditional on common G and ordinary same-sign Gaussian transport show that bad-event contribution to upper KL is ≤½ E[1_bad average_σ||D_Pσ−D_Qσ||²]=o(g^4). On G use baseline conditional camera law P0^G; Z remains independent standard Gaussian conditional on latent and event.

For any bounded shift d with norm≤a=|g|^α, exponential likelihood L(d,Z) has Taylor expansion
    1+d·Z+½[(d·Z)^2−||d||²]+R,
with ||R||_(p,Z)≤C_p(a)||d||³ via exact Gaussian exponential moments. In sign mixture first terms cancel at order g. Conditional Jensen and actual smooth response moments imply under P0^G,
    r_{P,g}=1+g² k_{P,G}+o(g²) in every finite Lp,
and similarly Q. k_{P,G} is conditional expectation of e_P·Z+½[(d_P·Z)^2−||d_P||²]. Conditional scores on G converge in squared norms to unconditional k_P: if S any Lp variable and w=P(G|C), conditional E[S|C,G]−E[S|C] has squared integral against w dP0 tending zero by conditioning, splitting w≥1/2 and using higher moments on rare w<1/2. Baseline conditional weights w/P(G)→1 and uniform high moments justify limit. No claim about individual density ratio pointwise.

Control denominator without requiring untruncated exponential moments: r_Q≥exp(−a²/2) E[exp(−a||Z||)|C,G]≥exp(−a²/2−a E[||Z|||C,G]) by Jensen. Hence for any finite p,
    E_(P0^G) r_Q^(−p) ≤ e^(p a²/2) E exp(p a||Z||) →1.
Then conditional χ² divided by g^4 tends E s_A² using Hölder and inverse-moment bound. For KL expansion use f(t)=t log t−t+1≤½(t−1)²+½|t−1|³ for t≥0 (for t≤1 expand power series of 1−t; above1 use f''≤1). Cubic remainder O(g^6) by Lp expansion and inverse-moment control. This gives limsup ≤½ E s_A². Bad event adds o(g^4); no tail reconstruction.

Lower: for arbitrary bounded camera test φ, variational D(P_g||Q_g)≥g² E_P φ−log E_Q exp(g²φ). Gaussian convolution has bounded test derivatives after smoothing, or use the same good-event expansion and tail; E_P φ−E_Q φ=g² E_{P0}[φ s_A]+o(g²). Variance term tends Var_{P0} φ. Thus liminf ≥ E φ s_A−½ Var φ. Since E s_A=0, bounded approximations in L² attain supremum ½ E s_A². This proves equality at weak drive in original finite model. General B without sign averaging uses first-order shifts, similarly
    I_B(g)=(g²/2) E[s_B(C0)^2]+o(g²),
where s_B=E[(d_P−d_Q)·Z|C0] from true ±-unmixed forward/reverse response.

If both coefficients nonzero, log I_A−2log I_B has finite weak-g limit log(2||s_A||² / ||s_B||⁴). This reduction gives a target for matched-scale conditional response coefficients **only** if weak-drive limit and scale limit commute (not proved). At actual g=.02, no priced finite-g remainder.

## 3. Conditional norm route and why old pointwise anchor bound failed

Conditioning only on the clean passive visible trajectory V yields quartic limsup upper
    ½ E||E[e_P−e_Q|V]||² + ¼ E||E[d_P d_Pᵀ−d_Q d_Qᵀ|V]||_F²,
under same tail/expansion proof (conditional V). Conditioning on actual noisy C instead is stronger and gives equality. Conditional null controls E[Z_null|C0]=0 can be constructed from passive Gibbs+Gaussian noise path tangents (known passive score; no actual active score). For any such null, E s_A² ≤ E(S−Z_null)². Conversely any fixed observable polynomial regression is a lower variational norm, not an upper. This is why merely regressing noisy sample response is not a certificate.

Independent synthetic Gaussian audit: anchor variance3, shifts e_P=.4g²V,e_Q=−.2g²V, contrasts .7g,.45g. Actual observed coefficient analytically .2361352539, clean-anchor squared-moment bound .5606640625 (2.37× larger); quadrature I/g^4→.23613825 at g=.01875. Further equal conditional contrast second moment but different fourth moment gives vanishing g^4 coefficient, I=O(g^8). These are calibration checks only, not physical evidence.

## 4. Planning only: preserve symmetry if independent critical-field branch authorized

No new conjugate source has been approved or executed. If authorized, exact field inversion maps (g,H,r)→(−g,−H,r). Use paired odd H(g), even r(g), same camera settings for signs; do not apply same nonzero H to both signs. For the signed A law Δ_A and smooth calibrated H(g)=H1 g+o(g), r(g)=r0+O(g²), pure static H/mass perturbation satisfies Δ_A(0,H,r)=0 by equilibrium reversibility. Therefore the g² signed coefficient includes (1/2)∂gg Δ_A + H1∂Hg Δ_A at passive point; old zero-field coefficient not automatically reusable. B leading g coefficient unchanged by pure H first derivative at same passive r0, but r0 may differ. The weak-response theorem applies with actual calibrated tangent containing H1 and r2. 
Calibration Jacobian at passive point for odd statistic S and even Q (ξ/L) is diagonal by parity. ∂H E X0=Var(X0) exactly under passive Gibbs. ∂H centered third moment equals fourth cumulant, can be weak; use mean-zero for first conditioning precheck and skew validation, no camera KL in tuning. These are planning additions to existing unexecuted protocol, not permission to change external source.
