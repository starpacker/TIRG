# Actual finite R3 union-camera sign bound and static A-exclusive odd-sector gap

This is a new finite-box deterministic certificate using the **original archived Gaussian comparison bounds** stored in the recovered TIRG_Phase03_mixing package, not a simulated extra camera trajectory. The union A∪B is a mathematical coupling of the same original path and detector (matched shared readout). No extra physical observations, no confirmation use, no change to original h=.004. All physical-density assumptions are inherited from the archived conditional bound, not re-established here.

## 1. Exact odd charge energy of the union

The selected union modes are a=(1,0,0), b=(1,1,0), c_A=(-a+2b), c_B=(a+b). The original comparison Gaussian precisions are q_a=11.974, q_b=20.974, q_cA=q_cB=47.974 (full q_k=2.974+9|k|²). Drive inversion fixes a,b,c_A and flips c_B.

For a translation-invariant Hermite word, let signed exponent counts i,j,k,l refer respectively to a,b,c_A,c_B. Neutrality is i=k-l, j=-2k-l. Odd drive parity means l odd. The OU Dirichlet energy per squared word is at least |i|q_a+|j|q_b+(|k|+|l|)q_c; extra conjugate pairs cost the corresponding positive twice-frequency. If no A-exclusive slot, min is Q=q_a+q_b+q_c=80.922 (B triad). If A-exclusive degree is positive, two cases:

- k !=0: |k|+|l|>=2; if >=3 already 3q_c=143.922>140.870. For k,l in {±1}, the smaller weighted value is 2q_a+q_b+2q_c=140.870, the larger 3q_b+2q_c=158.870.
- k=0: any A slot must be paired with its conjugate, adding 2q_c; the minimum is Q+2q_c=176.870.

Thus the true reference **union** odd gap is exactly 80.922, while its odd subspace orthogonal to B-only functions (a genuine A-exclusive Hermite dependence) has exact gap 140.870. Equalities are attained by the actual neutral charge monomials. This is an OU reference sector calculation, not the interacting dynamical spectral gap.

## 2. Explicit inherited physical drift moment and union sign upper

The archived original positive-drive true stationary comparison has density L² radius sigma from raw/mass_checked.json. Write D=actual drift minus comparison OU drift and O_B, O_AB real conjugate-mode projections. The exact Wick calculation of gamma|D_k|² for the four positive representatives gives the numbers in RESULT.json. The archived B combined fourth-moment upper raw/joint.json and the c-shell individual fourth upper raw/moments.json are used. Since physical cubic symmetry exchanges c_A and c_B, the latter individual moment applies to c_A with the same original sign and q. Cauchy applied separately to Z_B=|O_B D|²/2 and Z_C=|D_cA|² gives

mu|O_B D|² <= 0.596241252357122144,
mu|O_extra_A D|² <= 0.142567138535437418,
mu|O_AB D|² <= 0.738808390892559561.

The three raw files are exact copies of allowed archived analytic moment bounds, with SHA-256 in RESULT.json. The recipe is the independent exact rational Wick second moment from the recovered original pilot.py, using upward rational square roots. No fresh Monte Carlo or dynamics run.

For the union true positive static marginal f relative to comparison product gamma_V, u=sqrt(f), the same stationary entropy identity as the original B archived r3/r3.md gives 4 gamma_V|grad u|² <= mu|O_AB D|². The actual stationary conditional drift projection and the comparison stationary integration by parts commute with selecting any fixed Fourier subset; no dynamics of the union assumed autonomous. Let u_o=(u-u∘R)/2. Translation invariance and the exact odd spectral gap above give 4||u_o||² <= mu|O_AB D|²/Q. Thus the initial sign posterior squared norm is bounded by this number (use the same binary entropy/Hellinger comparison from the archived B proof). With the same initial low marginal, compare each sign's projected path to the common OU transition via Girsanov on the true projected causal drift; Jensen over the conditional hidden state gives path KL cost <= T mu|O_AB D|²/4. Random playback, selecting the original five detector frames, and detector noise reduce information. The inherited sign information upper exactly extends to O_AB:

p_AB² <= (1/Q+T/2) mu|O_AB D|², T=.016.

Numerically p_AB² <= 0.015040350111898139 (p_B² upper reproduced as 0.012138028340167896); static noiseless sign upper 0.009129882984757663. From the earlier independently inherited p_B² lower 0.000086962963275196 (not the later stronger other-agent value) one gets a finite five-frame synergy ceiling delta=p_AB²-p_B² <=0.014953387148622943. This is **not** a small enough relative bound on delta/p_B² to close the hidden-row mechanism. The result bounds the joint sign information of the two frozen original cameras mathematically without new joint acquisitions. Do not substitute the conditional comparison assumption with a full statistically certified unconstrained true law, nor extrapolate to the critical family.

## 3. Exact odd conditional root component and the even residual

For the *static* union noiseless sign laws, write at each true B latent coordinate z, u_+(z,x)=sqrt(f_+(z,x)), u_-(z,x)=u_+(Rz,x) relative to product reference gamma_B gamma_A (x is the exclusive A field). Define α=||u_+||_{gamma_A}, β=||u_-||, e=(u_++u_-)/2, o=(u_+-u_-)/2. The marginal sign posterior is r=(α²-β²)/(α²+β²), full static posterior w=(u_+²-u_-²)/(u_+²+u_-²). The contribution to the squared conditional gain, integrated over x and with sign-mixed B marginal, satisfies exactly

delta_static(z)
 = 2/(α²+β²)^2 integral (β²u_+²-α²u_-²)^2/(u_+²+u_-²)
 <= 2/(α²+β²)||βu_+-αu_-||²
 <= 8 || o - proj_e o ||².

The final step uses nonnegative u±: determinant identity α²β²-<u_+,u_->²=4(||e||²||o||²-<e,o>²), and (1-cos θ)<=1-cos² θ. Zero norm endpoints handled by continuous limits. Thus *collinearity* of conditional odd root and conditional even root (not mere B-only odd Fourier content) removes synergy. Let bar denote gamma_A average, c(z)=bar o/bar e with 0 when bar e=0. Since |o|<=e, |c|<=1. Then

delta_static <= 8 integral [ sqrt(Var_gammaA o)+|c(z)|sqrt(Var_gammaA e) ]² dgamma_B.

The first term is exactly the A-containing odd reference Hermite subspace. Its integrated variance is <= gamma|grad u|²/140.870 <=0.001311152819785192 using the actual inherited energy above. The weighted even shape term may survive when the B sign score varies with A, and cannot be dropped. The table's odd-only number 0.010489222558281530 is not a full synergy bound; it applies to this coarse estimate only if the even shape contribution is proven zero. Static-to-movie requires additional actual causal conditional response; do not transfer this initial-frame inequality to the full movie without accounting for dynamic increments.

This is a concrete finite R3 comparison spectral/density certificate and a sharper static target. It does not demonstrate the real moving critical exponent, nor pay B02/B04 mean/gain competition. Gate D still OPEN.
