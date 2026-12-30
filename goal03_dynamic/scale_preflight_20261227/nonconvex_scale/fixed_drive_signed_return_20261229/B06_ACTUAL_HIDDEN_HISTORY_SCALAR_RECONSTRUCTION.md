# Actual hidden-history reconstruction of the zero mode and probability-current spectrum
2026-12-30; original stationary continuous zero-field M1, fixed physical drive, −.222≤τ≤0. New theorem from the inherited actual pathwise long-window lower bound; no conditional Gibbs replacement, no new sampling. It reduces the current-growth question to the evolution of a deterministic scalar filter driven by only three actual nonzero-mode scalar histories. It does NOT establish bounded current power or exclude criticality yet.

## 1. Three hidden scalar observables suffice to reconstruct q
Use original physical s=9 t_phys, V=R³, a=.18√3, q=∫ψ, η=ψ−q, A=∫η², G=∫|D_sp η|², C=∫η³. Exact original zero-mode equation:
$$
 dq=[-(\tau+A/6)q-q^3/18+aG-C/18]\,ds+\sqrt{2/V}\,dB_0 .
$$
In particular all coefficients/forcing besides q are functions of η alone. Reconstruct from a window of past A,G,C by the scalar deterministic ODE
$$
 \dot u=-(\tau+A/6)u-u^3/18+aG-C/18,\qquad u(-NT)=0.
$$
Finite-horizon unique solution follows from finite-dimensional continuous actual paths and the stabilizing cubic. The estimator uses NO q value, mean m, q density score, or direct noise realization. This is a postprocessing map on previously authorized actual data, not a substitute dynamics nor a measurement protocol change.

**Claim:** There are fixed T,c_*>0 and C_*>0 (independent of R) and N=O(log V) such that, with final clipping at ±V^(1/4),
$$
 E|q(0)-\widehat q(0)|^2\le C_*/V,\qquad
 \widehat q(0)=\operatorname{clip}_{V^{1/4}} u(0).
$$
Consequently the actual conditional variance E Var(q(0)|σ(A,G,C on [-NT,0]))≤C_*/V. This does not say the actual conditional distribution given instantaneous hidden modes is narrow.

## 2. Actual same-path error, with a future-kernel fee that requires no random upper mass
Set e=q−u. Subtract, retaining the actual stochastic path:
$$
 de=-k(s)e\,ds+\sqrt{2/V}\,dB_0,\quad
 k=\tau+A/6+(q^2+qu+u^2)/18.
$$
For every u,
$$
 k\ge J_0:=\tau+A/6+q^2/24\ge-.234.
$$
This is the crucial actual restoring inequality, independent of the approximate copy. By the actual J0 window proof (worker round-5 POWER and the independent deeper J0 certificate in tirg_J0_reconstruction_20261230/README.md) there is a fixed T and d>0 (d=.00005 can be used across this window, d=.001 on −.21≤τ≤0) with P(T^{-1}∫_0^T J_0<d)≤V^{-p} for any prescribed fixed p by choosing T first. Use p=8. On each good window the exact homogeneous error multiplier is ≤ρ=e^{-dT}<1.

For a single length T interval reset its Brownian increment to B(0)=0. Variation of constants, followed by integration by parts of the adapted integrating factor, gives
$$
 e(T)=M e(0)+\sqrt{2/V}\left[B(T)-\int_0^T B(s) k(s)e^{-\int_s^T k}\,ds\right],
 \qquad M=e^{-\int_0^T k}.
$$
This is a pathwise identity, not an application of Itô isometry to a future-dependent kernel. Let b=.234. Because k_-≤b and the derivative in s of the exponential kernel equals k times that kernel,
$$
 \int_0^T |k(s)|e^{-\int_s^T k}\,ds
 =1-M+2\int_0^T k_-(s)e^{-\int_s^T k}\,ds
 \le1+2bT e^{bT}.
$$
Thus the noise absolute value is ≤√(2/V) (2+2bT e^{bT}) sup_{s≤T}|B(s)|. This avoids any upper bound on q,u or k. Doob gives a uniform L² cost per window proportional to V^-1/2. It is not necessary that η histories be independent of B_0.

## 3. Stitching the logarithmic history
Take N=max(1,ceil(log V/(2dT))). For all N windows good, the pathwise recurrence leads to
$$
 |e(0)|\le \rho^N |q(-NT)|+\sqrt{2/V}\,C_T
 \sum_{j=0}^{N-1}\rho^{N-1-j}\sup_{s\in[0,T]}|B_j(s)|.
$$
The L² norm on the good event is O(V^-1/2) by Minkowski, the geometric series and actual uniform second moment. No independence or conditioning inside the stochastic integral is invoked. The all-good event fails with probability at most N V^-8 by stationarity and the union bound. Clip the final u to ±V^(1/4). On the good event clipping increases the error by at most (|q|−V^(1/4))_+, whose squared mean is O(V^-3/2) by the uniform actual eighth moment. On the bad event
$$
 E[|q-\widehat q|^2 1_{\rm bad}]
 \le2(Eq^4)^{1/2}\sqrt{NV^{-8}}+2V^{1/2}NV^{-8}=o(V^{-1}).
$$
This proves the claim. The same filter can be evaluated at every t by translating the past window; actual stationarity gives the same error at every t. N grows only logarithmically in V, but the fixed constant T can be large and is not claimed computationally cheap.

## 4. Direct implication for the original critical and current-growth questions
Let S=Var q, χ=VS, S_hat=Var q_hat. Centering is a contraction in L²:
$$
 |\sqrt{S}-\sqrt{S_{\rm hat}}|\le\sqrt{C_*/V}.
$$
Thus if χ diverges, S_hat/S→1; more strongly, the hidden-history conditional expectation of q explains at least 1−C_*/χ of the actual zero-mode variance. Any possible critical amplification of q resides in the actual history of A,G,C rather than independent zero-mode Brownian uncertainty.

For a fixed physical time window L>0 define D_L(q)=L^(-1)∫_0^L E|q(t)-q(0)|²dt and D_L(q_hat) analogously. The triangle inequality on time×probability gives
$$
 |\sqrt{D_L(q)}-\sqrt{D_L(\widehat q)}|\le2\sqrt{C_*/V}.
$$
The already established actual forward/backward martingale identity (974a00d) gives 1+V P(j) ≍_L 1+V D_L(q). Hence, on the same actual negative-mass window,
$$
 1+V P(j)\asymp_L 1+V D_L(\widehat q),\qquad
 \chi\asymp 1+V S_{\rm hat}.
$$
This is a new causal reduction of the true current-power condition, not a claim that q_hat is reversible or that its increments are O(1/V). It removes the unknown high-dimensional stationary density/score from the *growth test*: a uniform bound on the actual filter increment variogram suffices to bound the original current power, with the proven reconstruction error already at the 1/V scale. It also gives an independent route to localize growth if actual scalar histories are available.

## 5. Limits and reproducibility
Pinned premises: worker a27605f168881a6725614e34f54bdbd9035225f5 round5/power/POWER_ZH.md (J_0 time-window restoration to −.21, uniform radial moments); independent J0 extension in tirg_J0_reconstruction_20261230/README.md reaches −.222; the deeper AUDIT_DEEP_ZH.md proves only the fixed-m secant K_m, not J_0, and cannot extend this reconstruction by itself, root 974a00d5657749ea82280967ef84a613ca8df5ed (actual current/variogram comparison). No external stochastic closure or independent hidden samples. Neither the conditional variance at a single time nor the current spectrum is controlled by a local conditional variance theorem. This proof uses a past window, not paired camera movies and not a new physical protocol.

Next: seek a true bound on D_L(q_hat) from actual hidden-history joint time series and/or nonlinear hidden-source propagation. If there are no previously authorized actual negative-mass scalar histories, this is an analytic target only; do not silently replace them by Gaussian or use new acquisitions. It does not relax Gate D, which remains OPEN.
