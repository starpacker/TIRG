# Finite conservative mass pairing: exact time-even multiplier and short-window preparation correction

Original active continuous stationary finite box only, B_δ=B−δX, δ≥0 small, same cutoff and fixed nonzero Fourier cameras. This is a finite physical parameter perturbation rather than an independently calibrated ξ scan. No new simulation or confirmation, and no new camera KL bound.

## 1. The conservative tilt cancels the explicit path arrow change exactly

Let A=||X||²/2 and μ the true original invariant law. Write ν_δ^*=e^(−δA)μ/Z_δ. Let P_δ^* have the actual perturbed drift B_δ and this initial law, without assuming it is stationary. Its reversed movie law is Q_δ^*=R#P_δ^*. Relative to the exact original stationary path densities p,q in common coordinates, localized Girsanov and the Itô identity ∫ X·dX=A_T−A_0−NT give
    p_δ^*=W_δ p, q_δ^*=W_δ q,
    log W_δ=−log Z_δ−δ(A_0+A_T)/2 + δ NT/2
             + (δ/2)∫ X·B(X) dt − (δ²/4)∫||X||² dt.
The multiplier is exactly reversal-even. Therefore the latent time-arrow log ratio p_δ^*/q_δ^* equals p/q pointwise. The preparation, not the conservative drift change, is the source of the remaining antisymmetric correction. This identity is not equality of the observed KL: the weighting changes which paths each camera sees.

For centered active signs ± (fixed hidden .824 shift), normalizers agree by symmetry. Each sign obeys the same identity with its own A_σ and B_σ. Decompose W_σ=W_e exp(σΛ_o) where W_e is the common geometric multiplier and Λ_o half the log contrast. Then the ideal sign-mixed signed and mixture densities are exactly
    a_mix,δ^*=W_e[a_e cosh Λ_o+a_o sinh Λ_o],
    m_mix,δ^*=W_e[m_e cosh Λ_o+m_o sinh Λ_o],
where a_e/o=(a_+±a_−)/2, m_e/o likewise. Thus the dominant single-sign odd arrow enters only multiplied by the odd perturbation weight, rather than being paid separately. These are identities on the true common centered latent path density, not a Gaussian conditional approximation. They hold more generally for a conservative finite potential change ΔU with W from the same path action, including a parameter-dependent hidden translation, if the actual initial tilt e^(−ΔU) is priced. This calculation uses the fixed mass shift only.

## 2. Exact stationary bounded reference and residual

To avoid integrating the true remainder field against an unbounded tilt, set A_R=min(A,R²/2), c0=R²/4, and ν_R∝exp[−δ(A_R−c0)]μ. Use the original certified skew form cap F_c and true divergence-free residual w=v−δ_μ F_c from MASS_SCORE_RESPONSE.md. The drift
    B_ref=∇log ν_R+δ_{ν_R}F_c+exp[δ(A_R−c0)]w
has ν_R as a weak invariant law: both last terms are divergence-free in ν_R, and ∇logν_R is its reversible drift. Subtract actual perturbed B_δ:
    r:=B_ref−B_δ=δ(X−∇A_R)+δ F_c∇A_R
                  +(exp[δ(A_R−c0)]−1)w.
(Contraction sign for the skew form follows the chosen δ_μ convention; the norm bound is unchanged.) Density ratio of ν_R to μ is between exp(−δR²/2) and exp(δR²/2). Hence
    ||r||_(2,ν_R) ≤ δ exp(δR²/4) [ε_R+||FX||₂+(R²/4)exp(δR²/4)||w||₂] =: r_δ.
All moments on the right are previously certified actual original μ moments; no estimate of perturbed stationary density is assumed. The bounded caps can be smoothed along a sequence and the estimates passed to the limit. Local smoothness and weak invariance with integrable drift (true polynomial B_δ moments and r∈L²(ν_R)) give a stationary reference diffusion, e.g. by the finite-dimensional Fokker–Planck superposition construction. This reference is a mathematical device, not a modification of the original simulator.

## 3. Strict finite stationary preparation Hellinger price by contraction

The actual perturbed drift remains globally (1+δ)-contractive; put α=1+δ. Synchronous coupling of stationary reference with true perturbed dynamics gives W₂(ν_R,μ_δ)≤r_δ/α. Indeed the distance along the shared noise is bounded by the exponentially damped integral of |r| and true dynamics converges to μ_δ. On a time interval t starting at ν_R, localized Girsanov gives relative entropy ≤t r_δ²/4 between reference and actual dynamics, so H(ν_R,ν_R P_t^δ)≤√t r_δ/2. Here H=||√p−√q||₂ (no half).

For the actual contractive diffusion, log-Harnack from a shared-noise coupling with deterministic additional control u_s=d0 exp(αs)/∫₀ᵗ exp(2αl)dl, until meeting, gives
    D(P_t(x)||P_t(y))≤α||x−y||²/[2(exp(2αt)−1)].
Integrate over an initial optimal coupling, then forget it. Hence
    H(ν_R,μ_δ) ≤ r_δ/√α * [√s/2 + 1/√(2(exp(2s)−1))], s=αt.
At rational s=1.3 (or the selected grid value in finite_price.json), the bracket is <.770379. No LSI of the non-Gaussian tilted reference, nor stationary score of μ_δ, is needed for this bound.

The ideal tilt ν_δ^* is obtained from ν_R by another density multiplier exp[−δ(A−A_R)]. Normalizing the square root of a nonnegative weight f satisfies ||f/||f||₂−1||₂≤2||f−1||₂; use 1−exp(−u)≤u. Thus
    H(ν_R,ν_δ^*) ≤ δ||A−A_R||_(2,ν_R)≤δ exp(δR²/4)||A−A_R||_(2,μ).
By triangle, this gives a strict finite stationary preparation Hellinger upper, and the identical path Hellinger price for the actual perturbed and ideal perturbed forward laws (same drift, different initial measure). It carries through sign mixing and camera projection by contraction, but does not by itself preserve the small directional KL.

## 4. Short-window endpoint root correction, retaining conservative cancellation

There is a stronger short-time result than charging two independent preparation errors. Let P be true stationary perturbed path law; f_R=dν_R/dμ_δ. The two normalized endpoint-tilted path laws are f_R(X0)P and f_R(XT)P. A single stationary reference path law with invariant ν_R compares to both, at the same residual energy.

Indeed forward stationary path entropy relative to P is D(ν_R||μ_δ)+T||r||²_(2,ν_R)/4. The same entropy holds after reversing both paths. Chain rule and time-reversed Girsanov then give ||r^-||²_(2,ν_R)=||r||²_(2,ν_R), where r^-=2∇log(ν_R/μ_δ)−r is the reverse drift residual. Both densities smooth locally and positive; initial entropy finite follows from superquartic tails for original/perturbed μ (unchanged radial coercivity for δ≥0) and a polynomial lower bound on log μ_δ from the same scaled local elliptic equation used in density_form/PROOF.md: positive solution Harnack on balls of radius (1+|x|)^−3 with uniformly bounded rescaled coefficients, then a chain of O((1+|x|)^4) balls connects x to a fixed compact set. Thus ν_R bounded tilt of μ has ∫ν_R|log μ_δ| finite on the lower side; upper side bounded by tail regularity. Local Girsanov chain rule or finite-entropy drift decomposition justifies the reverse energy, without an extra unknown score norm.

Reference to true forward with initial ν_R, and its reversed law to true reverse with initial ν_R, each cost entropy T r_δ²/4. Triangle via the reference path gives
    ||√f_R(X0)−√f_R(XT)||_(2,P) ≤ √T r_δ.
For f_*=dν_δ^*/dμ_δ, transfer bounded to ideal tilt at the two stationary endpoints:
    ||√f_*(X0)−√f_*(XT)||_(2,P) ≤ √T r_δ + 2 H(ν_R,ν_δ^*).
This is a finite local mass perturbation analogue of the earlier infinitesimal endpoint correction. It uses a common preparation error and stationary reversal, not two unrelated distance bounds. For p_δ,q_δ actual perturbed laws, p_δ^*=f_*(X0)p_δ, q_δ^*=f_*(XT)q_δ. Writing u=√f_*(X0),w=√f_*(XT), the signed square-root likelihoods obey the exact algebra
    √p_δ^*−√q_δ^* = [(u+w)/2](√p_δ−√q_δ) + [(u−w)/2](√p_δ+√q_δ).
By reversal, the L² norm of the second term is ≤||u−w||_(2,P). The first is a common symmetric weighting, which still must be retained in a camera conditional comparison. Thus this is genuinely an antisymmetric endpoint fee, not a stand-alone KL upper. Its projection requires an additional conditional-likelihood/denominator bound; Hellinger cannot be silently identified with KL.

## 5. Actual outward finite costs and independent check

Use exact Gaussian MGF tails from earlier mass_score_response, centered radial action, cap residual and polynomial moments; finite_price.py prices a deterministic proof grid in R and c separately for stationary and endpoint correction. For δ=.001, stationary Hellinger≤.000334664, short-window endpoint root difference≤.0000609643; δ=.01 gives .003640867 and .000675325; δ=.05 gives .025665140 and .005184691. Endpoint bound is substantially smaller than two separate initialization errors, though still far too large alone for a camera A scale-ratio proof. Independent 70-digit two-coordinate noncommuting OU stationary Gaussian calibration verifies equal forward/reverse residual energies and the exact endpoint-root bound at five finite mass shifts.

No physical new trajectories, no changes to I_A/I_B fixed-box proof, no Gate D. The next useful computation should evaluate the common time-even reweighting signed residual and sign-cancelled odd multiplier under the original camera, not merely tighten the initialization Hellinger bound in isolation.

## 6. Prepared finite nuisance gauge (not yet the finite price)

The preceding numerical price is for fixed b=.824 hidden translation. An exact finite sign-centering variant is available. At perturbed mass δ, choose the new hidden shift c_δ as the unique positive root
    (1+δ+V/2)c_δ+c_δ³/6=(1+V/2)b+b³/6,
    V=Σ q_k^-1.
Then in the common centered Y-coordinates the conservative potential increment between original (0,b) and perturbed (δ,c_δ) is, up to a sign-common constant,
    ΔU_σ = [δ+(c_δ²−b²)/2]||Y||²/2 + σ (c_δ−b)∫:Y³:/6.
The entire odd linear Wick coefficient cancels exactly at *finite* δ, not just in a derivative. The active quadratic drift is unaffected by zero translation. Hence the time-even multiplier proof applies with ΔU_σ as its potential, preserving the camera exactly. At δ=.01 the secant dc/dδ is near −.276, consistent with prior infinitesimal −.2770624. Exact rational bisection intervals are in finite_gauge_map.json.

The current fixed-shift residual price cannot automatically be used in this new gauge. To give the analogous finite bound, price the clipped ΔU, gradient tails and the actual signed F contraction with ∇ΔU=[δ+(c_δ²−b²)/2]Y+σ(c_δ−b)Π:Y²:/2. That is a concrete next computation toward a smaller conditioned sign-weighted arrow difference.
