# Actual R3 contraction gives a computable Brownian-bridge a posteriori continuous/numerical error ledger
This is a mathematical certificate design, not executed physical pilot. Fixed actual Strang preimage covariance, actual continuous drift, original camera Gaussian detector, original h=.004. It does not require treating the numerical kernel as globally contractive (false for scalar large trapezoid). Old unordered snapshots have no step endpoints and cannot retrospectively evaluate this ledger.

## 1. Conditional Brownian bridge consistent with actual numerical OU noise
For one actual numerical substep δ, start x, end y (y deterministic function of x and the actual Gaussian preimage plus solver), diagonal q used by Strang, noise ζ=√2∫₀^δ e^(−q(δ−s)) dW_s, covariance Σζ=q^-1(I−e^(−2qδ)) in orthonormal real modes. Condition the same **true** Brownian motion on ζ. Exact Gaussian
 C_s=Cov(W_s,ζ)=√2 q^-1 (e^(−q(δ−s))−e^(−qδ)),
 E[W_s|ζ]=C_s Σζ^-1 ζ,
 Cov(W_s,W_t|ζ)=min(s,t)I−C_s Σζ^-1 C_t^T.
No fresh Brownian sample is needed for analytic conditional moment integrals.

Define a continuous interpolation through actual numerical endpoints:
 X̃_s=(1−s/δ)x+(s/δ)y+√2(W_s−s Wδ/δ),
 d̃=(y−x−√2 Wδ)/δ,
 so X̃_s=x+∫₀ˢ d̃ du+√2 W_s, endpoints exact. d̃ may depend on terminal Brownian, but pathwise difference to the true continuous trajectory has finite variation (same additive Brownian cancels); no illegal adapted stochastic integral is taken. Conditional on x,y,ζ, (X̃_s,d̃) is a known joint Gaussian, covariance diagonal per real mode. Residual R_s=d̃−b(X̃_s) uses **actual full original drift**.

## 2. True global contraction gives a pathwise weighted error upper
Let e_s= X^true_s−X̃_s; true R3 one-sided Jacobian contraction at rate r>0 gives along entire coupled interpolation
 d||e||²/ds≤−2r||e||²−2 e·R_s≤−r||e||²+r^-1||R_s||².
Thus across steps for any movie frame t,
 **||e_t||² ≤ e^(−rt)||e0||²+r^-1∫₀ᵗ e^(−r(t−s))||R_s||²ds**.
Conditioning on all numerical preimage noises/endpoints and then taking expectation leaves this true bound. Each substep conditional integral is explicit Gaussian polynomial moment: E||R_s||²=E||d̃||²+E||b(X̃)||²−2E[d̃·b(X̃)]; cubic/active quadratic b retain all Galerkin convolutions; cross term from Gaussian Stein
 E[d̃·b(X̃)]=mean(d̃)·E b+Tr(Cov(d̃,X̃) E Db(X̃)^T or index-consistent contraction).
Then exact Wick for two- and six-degree moments, deterministic time quadrature with certified remainder if desired. It may be smaller than global worst-case derivative constants, but not assume it tiny.

For original bounded movie F, couple numerical and true latent trajectories through their detector Gaussian laws, conditional Gaussian joint KL ≤½Σ||Γ^-1/2 C e_ti||², so
 |E F(Y_true)−E F(Y_num)|≤sqrt[Σ_i E||Γ^-1/2 C e_ti||²]
 (Pinsker and Jensen for |F|≤1). Stationarity init error enters e0 and actual continuous burn fee separately. A posteriori per-path math fee must still be integrated over true numerical population / independently justified finite uncertainty. For pathwise energy inequality above, continuous contraction rate holds regardless potential discrete instability; valid even nonadapted interpolation.

## 3. Limitations
This is a strong-error upper (nonnegative absolute residual); it can be conservative compared to proven weak order2 stationary structure, especially under rapid Brownian microsteps. No numerical path endpoints exist for old unordered snapshots. If and only if a limited new numerical pilot is authorized and executed, saved step endpoints/noises can support this mathematical postprocessing without new physical trajectories (pilot only development, not automatic acceptance). True mean/field calibration, typical .004 signed lower, full movie upper core and R-uniform Jp remain separate. Gate D NOT PASS.
