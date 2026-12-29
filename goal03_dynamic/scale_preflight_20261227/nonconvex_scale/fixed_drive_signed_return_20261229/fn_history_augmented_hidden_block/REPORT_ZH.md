# Original common movie: latent physical-forward short block saturates sign and exponentially removes joint C+D mismatch

This is exact analytical augmentation of actual original stationary two-drive, two-playback movie, same five frames h=.004 and detector. No added measurement, no simulation, no protocol change. Uses other-agent hidden path sign-estimator bound as a stated physical theorem (when its parameter hypotheses hold); below proves its consequence for full common movie and does not identify hidden sign with measured p_B.

## 1. Correct common conditional law at physical-forward oriented latent block

Pick any actual playback frame k, physical time τ=k h for ε=+ and τ=(4−k)h for ε=−. Let H_I=(X_{τ+t})_{−ℓ/2≤t≤ℓ/2}, with t increasing in **physical forward** time regardless playback label. Choose ℓ=O(R^-2), ℓ/2<h, strictly away from other exposures. At endpoint k=0,4 use the mathematical two-sided stationary extension; original movie unchanged. Original B cut Z is noisy readout at t=0 center of H_I. Stationarity gives joint law (σ,H_I,Z) independent of ε (conditional on σ the same physical-forward block law for both labels); this does not require time reversibility. Reversal-invariant choice of classifier is even stronger than necessary for this analytical orientation.

Given H_I,σ,ε, all earlier physical times outside block and all later physical times outside block independent by actual Markov property using the two endpoints (and independent detector noises). On playback reversal the roles of endpoint histories interchange; **do not assume same-time endpoints or reverse transition kernel equals opposite-sign forward**. Common cut b,c readout already fixed by Z, assign deterministically to one segment or treat O(z,X,Y) separately. No other observed frame within block by ℓ/2<h. Thus pre/post kernels ℓ_{σ,ε}(H_I), r_{σ,ε}(H_I) satisfy true conditional product at latent block, and the existing algebra for C_o+D_o applies to this larger conditioning variable without changing cuts Z, physical V_o,C_o,D_o. Indeed the collaborator decomposition at Z depends only actual movie marginal kernels, unchanged by which hidden conditioning used for analysis.

Let ν_z law H_I given Z. Sign posterior d_I(H)=E[s|H_I=H]; since Z depends solely on H center and independent detector noise, E[s|H,Z]=d_I(H). For fixed H use same augmented Hilbert sign projection, with probabilities (1±d_I)/2. At fixed z define:
 a_σ=ℓ_{σ,−}, b_σ=r_{σ,+};
 J flips σ at same H (formal kernel index only);
 δ_a=ℓ_{σ,+}−J a, δ_b=r_{σ,−}−J b.
Actual reversed windows generally depend on opposite endpoint, so these δ need not be small, no Duhamel closeness used. They are differences of probability kernels, hence TV≤2. a0,b0 mean equal signs probability kernels, δ_a0,δ_b0 equal-sign averages TV≤2.

## 2. Exact joint residual identity unchanged, with favorable saturation weight

All definitions from fn_history_joint_hidden_return_projection apply replacing x by H; m_a,n_a and m_b,n_b time-even/odd full state sign-marked prediction kernels, observed conditional means on Z still exactly A_s,A_o/B_s,B_o (pre odd sign convention). Conditional sign projector Q_z residual half difference C_o+D_o:

 **∫ ν(dz){ Cov_{ν_z}(m_a,n_b)−Cov_{ν_z}(n_a,m_b)
 +½ E_{ν_z}[(1−d_I(H)²)(δ_a0⊗b0−a0⊗δ_b0)] }.**

The proof is unchanged: Q_z=I−s E[s·|Z], raw sign swap term equals covariance of d_I a0 and b1 minus covariance of a1 and d_I b0. Rewrite marked means into time-even and time-odd, and combine residual mismatch terms; all e_a/e_b mean products cancel. Pointwise sign complement at full H yields (1−d_I²) times raw equal-sign average products. This relies only label probabilities and actual conditional independence of pre/post given H,s, not generator or endpoint closeness.

Call last term M_o^I. If true actual hidden short block permits sign classifier ŝ(H) with Pr(ŝ≠s)≤e_R, Bayes error (1/2)E(1−|d_I|)≤e_R. Thus E(1−d_I²)≤4e_R. Tensor TV norm product, δ0≤2 and a0,b0 mass1 gives

 **||M_o^I||_var ≤ 2 E(1−d_I²) ≤8 e_R.**

This is arbitrary bounded common full five-frame test simultaneously, no polynomial rank constraint. Under other-agent true hidden sign theorem e_R≤C exp(−c R³) under its stated physical parameter envelope/short-block conditions, mismatch TV exponentially small. This is not a bound using observed p_B; hidden classifier is analytic auxiliary only. We do not claim hidden classifier experimentally realized. If hidden theorem fails for a particular physical scale or its assumptions not verified, retain exact 8e_R implication only.

## 3. Core H_bc quadratic price: exact Gaussian smoothing of mismatch

For any actual fixed H_I, each segment probability kernel obtained by original independent Gaussian convolution of its noiseless latent conditional movie. This holds also for δ opposite-label/index difference, with same noise covariance. Thus each tensor product in M_o^I is independent Gaussian smoothing of signed noiseless segment-product measure (auxiliary product is mathematical, not actual sample pairing). Common cut reading is Gaussian from center of H_I, independent of outside segment noises and d_I; if living inside O as a deterministic function of Z, integrate Z using its actual conditional Gaussian to reconstruct full common movie signed measure. There is exactly one independent detector coordinate per observed frame, no duplicated cut noise. Hence M_o^I on full common movie is Gaussian convolution (after whitening) of signed latent measure with TV≤8 e_R. Its density therefore pointwise ≤(2π)^(-n/2) 8e_R in absolute value, n=20 common real dims.

True original common mixed observation density m(y) has lower bound from positive latent mass ball:
 m(y)≥κ (2π)^(-n/2) exp[−(|y|+M)^2/2]
whenever Pr(|latent common whitened movie|≤M)≥κ>0. Under actual standardized low movie moments subpower, may choose M=R^o(1), κ fixed, or more generally explicit known moment radius. On core |y|≤R^δ (fixed δ>0 with 2δ<3) one then gets
 ∫_core |M_o^I(y)|²/m(y)dy
 ≤ const κ^-1 (R^δ)^n e_R² exp[(R^δ+M)^2/2].
If e_R exponentially small as above, this is exponentially small (after possibly reducing c). No assuming cross-product segment law globally dominated by m. The genuine total posterior outside core obeys |w|≤1, so actual full observed tail can be paid using independent high-order standardized moments and finite-power lower target p_B² J_B². Do NOT need to bound individual mismatch ratio tail in isolation; restrict all terms to same core and estimate total posterior tail. These moment/target premises are separate, not established by hidden sign saturation. No uniform KL bound from TV alone.

## 4. Remaining core: hidden/nonpolynomial covariance not solved by saturation

The two covariance terms in (1) remain, even if hidden sign perfectly known. Indeed in saturated hidden block, m,n can still have large hidden conditional variation given actual camera, and opposite observed sign responses may cancel conditional means. No implication that p_B is hidden norm. Prior fixed visible polynomial transfer now projects n_a,n_b onto polynomials of **latent center visible x only**, with projection under H_I stationary law; original cut noise independent given H_I, so Hermite moment extraction and marked Gaussian derivatives unchanged. Under actual finite-degree Gram lower/tails this part p_B J_B priced. Hidden block-dependent/nonpolynomial n residual remains and may dominate. In particular increasing hidden block to longer data does not imply hidden covariance vanishes; cannot replace posterior residual by direct conditional sign error.

This exact augmentation eliminates one major mismatch debt in joint C_o+D_o under proven physical hidden sign estimator, and even yields negligible core L² without requiring endpoint closeness. The remaining hidden covariance, actual critical p_B and J_B scaling, original full A third mode and tails are separate research objectives. No new measurements, no phase/gate transition.
