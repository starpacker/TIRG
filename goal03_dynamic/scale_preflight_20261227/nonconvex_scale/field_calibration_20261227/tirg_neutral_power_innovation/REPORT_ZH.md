# 原真实 b,c 偶功率电影：非 Markov innovations 与共同可逆功率参考

数学-only。真实 full stationary diffusion X (原 M1 H=0, D=1 engineering)，true forward/reverse drifts b^± = Sρ drift ±v. 取原 distinct complex Fourier pairs b,c，各 S_i=|X_i|²=(x_i²+y_i²)/2 (real orthonormal convention), S=(S_b,S_c)。此处针对 shared neutral power movie；原 full complex A/B movie 还含 phases，不能声称本定理已证明全 A upper。

## 1. 真 power path diffusion，条件 filtration 漂移

Itô on physical full path:

    dS_i=(2D+∇S_i·b^±(X))dt + 2 sqrt(D S_i) dB_i,

不同 i 的 Brownian martingale cross zero (orthogonal mode noises), |∇S_i|²=2S_i。对只观察 clean continuous S 的 filtration ℱ^S_t，innovation representation

    dS_i=β_i^±(t)dt+2 sqrt(D S_i)dW_i^±,
    β_i^±=2D+E_{P±}[∇S_i·b^± | ℱ^S_t].

For S_i>0 use normalized martingale innovations; original smooth finite-dimensional additive-noise real pair does not hit origin (local absolute continuity to two-dimensional Brownian, localize smooth drift). 若在某 protocol boundary law changes, treat stopped version.

Actual one-time stationary marginal π(S) same for forward/reverse. Let
    b_i^stat,±(S)=2D+Eρ[∇S_i·b^±|S],
    c_i(S)=Eρ[∇S_i·v|S].
Passive symmetric actual drift Sρ = D∇logρ. Contraction of its Dirichlet form under power coordinate chain rule gives common reversible reference drift

    b_i^ref(S)=(b_i^stat,+ + b_i^stat,-)/2
                =2D[1+S_i ∂_i log π(S)],
    b_i^stat,± = b_i^ref ± c_i.

This is divergence form π^-1∂_i(2D S_i π ∂_i). Thus R specified by true π and reversible Markov power diffusion. Boundary zero flux follows pushforward Dirichlet form; require conservative realization for path comparison, no assumed Gaussian or product π.

## 2. Exact hidden-history vs instantaneous current cost

Define actual history correction h_i^±(t)=β_i^±(t)−b_i^stat,±(S_t), so E[h_i^±|S_t]=0. On any horizon T, same initial π and diffusion a_i(S)=4D S_i, Girsanov relative entropy to common reversible R (assuming integrability/absolute continuity; otherwise use stopped truncations with valid limit):

    D(P_S^± || R)= (1/(8D))∫₀ᵀ E_{P±} Σ_i [(±c_i+h_i^±)²/S_i] dt
       = (1/(8D))∫₀ᵀ E_{P±} Σ_i [(c_i²+(h_i^±)²)/S_i] dt.

Cross **exactly cancels by conditional tower**, not estimated by independent errors. The first term is true marginal radial current; second is hidden-history prediction variance beyond current powers. JS(P_S^+,P_S^−) ≤½[D(P_S^+||R)+D(P_S^−||R)] because mixture minimizes average KL. Likewise Hellinger via triangle. This is not directly Jeffreys KL forward/reverse upper without likelihood tail control; previous detector/entropy argument needed for that.

Despite inverse S_i in cost, simple conditional inequality c_i²/S_i≤2 Eρ(||v_i||²|S) holds since |∇S_i|²=2S_i. Likewise history uses normalized projected direction ∇S_i/√S_i of constant norm √2, and only existing drift moments for crude upper. For fine pressure use actual conditional signed cancellation; generic whole shell v norm not sufficient for critical exponent.

## 3. Real noisy even movie data processing

Given clean complex X_i at original frame times, independently circular Gaussian detector produces noisy power |Y_i|² with noncentral two-real χ² kernel depending only on S_i, not phase. Therefore noisy **power-only** pair histories are an actual Markov readout of clean continuous S path, time-reversal equivariant. Any divergence/data-processing bound for clean S carries to this even movie; cannot use it for full complex camera phase histories.

This identifies the precise missing A common neutral sector terms in a real fixed drive, not just Gaussian weak coefficient: instantaneous radial current c_i and causal history h_i. At thin safe shell, clamped active reference exact/effective reversible and previously proved force retardation motivate suppression, but full observed filter involves actual intershell flux; replacing β_i by clamped memory would be invalid. To prove neutral b,c no stronger than Jp, establish actual critical scale of the c/h quadratic costs or conditional likelihood tail; for raw signed pair test can use observer Schur bilinear source instead. No new physics integrations; original protocols and Gate D unchanged.
