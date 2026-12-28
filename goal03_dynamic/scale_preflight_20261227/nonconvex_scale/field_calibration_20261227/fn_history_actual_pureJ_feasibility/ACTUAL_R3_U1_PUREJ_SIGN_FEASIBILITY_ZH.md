# R3 true u=1 pure J² fixed-gap sign feasibility: rigorous coarse-transfer barrier

Mathematics-only, no physical samples and no giant graph. Target actual positive-r passive quartic Gibbs and fixed b,c pure J tangent at h=.004. Proper Gaussian static-match reference a*=9/(4π² .280²) already gives strict sign F2γ∈[−.000062373464762,−.000062373464761] (full123 modes). Here test whether existing passive covariance/gap and exact observer source can transfer this sign to u=1. Result: **not certified**; concrete existing-bound prices too coarse. Does not assert actual sign or impossibility of a new sharp dual proof.

## 1. Scope: a useful actual Hartree comparator, NOT true static calibration

Use exact a=2.907814581572194 (upper endpoint of irrational matched interval), σ²=Σ_p (K_p+a)^−1≈3.2838479872947466, choose actual r_H=a−σ²/2≈1.2658905879248206>0 and u=1,H=0. This benchmark is a positive-r real quartic Gibbs, with Gaussian reference a matched to desired static ratio. Actual r_H is Hartree algebraic mass, not verified actual C=.280; actual independent field tangent H′(u1) also not given by Gaussian ΓV. Need actual passive M,C calibration before labeling sign of exactly matched u1 family. No parameters changed in original model.

At r_H, dμ/dγ_a=e^{-W4}/Eγ e^{-W4}, W4=∫ :φ⁴:_γ/24, EγW4=0. Pointwise Wick polynomial lower −σ⁴/4, hence dμ/dγ_a≤exp(σ⁴/4)<15 by Jensen. Last inequality proved exact rational positive Taylor+geometric remainder in script, no numerical confidence. This comparator is deliberately simple, not claim best possible. Existing original active/different passive calibration weak B certificates concern another drift direction and cubic witness; they do not pay the b,c pure J² even observed score.

## 2. Exact rational passive finite-gap propagation prices

For i=b,c let S_i=|X_i|², f_i=S_i−s_i^γ. Gaussian Lγ f_i=−2q_i f_i. True Hartree μ generator difference gives exact residual

    (Lμ+2q_i) f_i=−(1/6)(Xbar_i :φ³:_i + X_i :φ³:_−i)=R_i.

Full R3 Fourier convolution, exact Wick normal-order multiplication and rational orthogonal chaos norms (rank2 and4) computed in `gaussian_price.py`, no physics paths. Results:

|i|strict γ L² residual interval|strict μ L² upper via density≤15|safe h=.004 propagation upper|
|---|---:|---:|---:|
|b|[.072226,.072227]|.288908|.001155632|
|c|[.036906,.036907]|.147628|.000590512|

Duhamel actual contraction Pμ gives ||P_hμ f_i−exp(−2q_i h)f_i||₂≤h||R_i||₂, used upper sqrt(15)<4. Could improve h to (1−exp(−2q_i h))/(2q_i), but not order of magnitude. These are *upper* fees for a particular crude method, **not lower bounds on actual propagation error**, and raw F2 response also contains scores/current. Even these single raw power approximation fees exceed magnitude of reference signed response by factors 18.5 and9.5 before multiplying by score/current. Thus one cannot use these unweighted absolute propagation estimates alone as sufficient signed transfer to u1; exact signed cancellation needed.

## 3. Global Gaussian path-energy scale, not actual sign transfer

Exact rational Gaussian pure J scores/current: χ is rank3 Wick from Lγχ=divγ(VJ−ΓVJ), V covariance rank2. For ordered cubic triad coefficient χ_I, collect −q_p (K_l+K_k)/(q_p+q_l+q_k) over p+l+k=0; E||∇χ||²=−Eχ Lγχ, E||j||²=E||V||²−E||∇χ||². Script computes without physical paths. Strict intervals (rounded outward 1e−6):

    ||χ||₂=21.562788.., ||∇χ||₂=248.131272..,
    ||V||₂=253.410266.., ||j||₂=51.455169..,
    ||H_e||₂||H_o||₂ ∈[55.804174,55.804175] (T=h=.004,D=1).

This is rigorous size of the global energy proxy at the reference, not sign or lower bound of raw power arrow. Raw power test unbounded, so cannot directly interpret proxy as bound for that test without Lp fees; even a bounded test global norm route is far from a precision sign certificate. Need actual observer-specific signed overlap.

## 4. Minimal signed transfer criterion and actual remaining terms

Use previous exact pair observer source r_A and −L Φ_A=r_A, F2=E[V·∇Φ_A]. For μ true u1 and γ, exact comparison

    F2μ−F2γ=Eμ[Vμ·∇(Φμ−Φγ)]
               +Eμ[(Vμ−Vγ)·∇Φγ]
               +Eγ[(dμ/dγ−1) Vγ·∇Φγ].

Here Vγ includes Gaussian field normal-order, Vμ must include actual independent mean calibration if target asks matched family (H′ differs, needs actual mass/field response). Exact sign sufficient if *combined signed correction upper* <6.2373464761e−5. If one uses crude absolute first product and fixes same V, density estimate gives ||V||μ≤4||Vγ||γ≈1014, so permitted ∇Φ-transfer error would have to be ≤~6.2e−8 even if other two correction fees vanish. This is a sufficient-threshold illustration, not necessary condition for true error. The actual residual equation for representer difference contains r_A^μ−r_A^γ+(Lμ−Lγ)Φγ, including propagator P,K, actual χ solved Hodge, and high-score feedback F_A. Existing true passive B weak certificates not at this exact V/f/g nor same calibrated r; no protected signed estimate of this new residual. χγ residual under true μ is explicitly (Vγ−∇χγ)·∇W4 (up to sign according to which side), a quintic source, not zero. A local signed dual targeted to these exact sources would be needed, beyond this bounded feasibility.

Thus actual u=1 pure J² sign remains **INCONCLUSIVE**. Already rigorous small-u true interacting matched counterexample establishes insufficiency of universal symmetry; this new coarse-transfer calculation does not extend it to u1. No additional large graph or physical data run justified on this fee. No Gate D claim.
