# R73 — 原零场真实场响应进一步重分析：负向共轭场在有限时软化波动，消除旧噪声误判

2026-12-31 10:46 Shanghai. Gate D OPEN. Only the existing authorized original zero-field R4/R5 static archives and the existing exact Gaussian innovation controls were used. Zero new physical integration, no external field applied, no R6 inputs, no confirmation. The independently field-tuned calibration branch remains separate.

## 1. Exact finite-window derivative and unbiased Gaussian controls

The archived coarse split obeys \(q_{i+1}=q_i+\beta b_i+\sqrt v\,\xi_i\). For a mathematical physical uniform drift increment F, holding the initial law and split kernel fixed, the exact score of an interval of length \(\ell\) is \(S=\sum_{j=i}^{i+\ell-1}\beta\xi_j/\sqrt v\). Thus for a fixed anchor c the derivative of \(E(q_T-c)^k\) is \(E[(q_T-c)^k S]\). The predictable initial term can be subtracted exactly. The original R59 reference y is the stationary Gaussian linear convolution with the **same recorded seed and innovations**, not an additional nonlinear trajectory or surrogate physical model. Its exact finite-window field response is \(r_T=(1-\alpha^\ell)/\mu\), its known variance \(\sigma^2=1/(Rm)\).
$$D_k^{CV}=E[((q_T-c)^k-(q_0-c)^k-y_T^k+y_0^k)S]+(r_T,0,3\sigma^2r_T)_k,\quad k=1,2,3.$$
For unperturbed finite-window endpoint moment \(M_k=E(q_T-c)^k\), analogous same-noise control adds the exact Gaussian expectation to the difference. The centered variance and third cumulant response are respectively
$$\partial_F\chi=V(D_2-2 M_1D_1),\qquad V^{3/2}\partial_F\kappa_3=V^{3/2}(D_3-3M_2D_1-3M_1D_2+6M_1^2D_1).$$
Every product of population expectations is estimated from *distinct independent chains* (ordered pair or triple average), avoiding same-chain product bias when chain ensembles have common distributions. Four chains, overlapping time windows, finite burn; delete-one ranges are descriptive, not confidence intervals. A finite-time equilibrium-style comparator \(V E[(q_T-c)^k(q_T-q_0)]\) is independently CV controlled, but is not assumed equal in the actual active process (R70/71). The new k=1 response independently reproduces the entire old R59 endpoint response to maximum difference \(8.89\times10^{-16}\).

## 2. An independent actual short-time continuous stationary identity

For the actual continuous model at its own stationary law, uniform force response of f is \(\int_0^T E[\partial_q P_t f]dt\). Expanding the generator at zero time, with \(E b_q=0\), gives the exact coefficient
$$\partial_F\chi(T)= V\,\operatorname{Cov}(q,\partial_q b_q)T^2+o(T^2)=-\frac V6\operatorname{Cov}(q,q^2+A)T^2+o(T^2),$$
\(A=\int (X-q)^2\). It does not assume equilibrium static reweighting, only genuine stationarity and true differentiability at T=0 (polynomial drift moments). We price this coefficient from the original static records with the R58 exact Gaussian polynomial moment control, extending it to \(q^2\) and covariance with q. Reference \(E q'^2=c^2+\sigma^2, E y q'^2=2c\sigma^2\); q'A uses the separately replayed existing nonzero Gaussian modes, not a physical acquisition. Both resolutions and every original tau retained.

| R | tau | fine raw coefficient | fine CV coefficient |
|---:|---:|---:|---:|
|4|−.234|−1.55081|−1.54905|
|4|−.200|−1.57901|−1.57849|
|4|−.175|−1.57359|−1.57275|
|4|−.15625|−1.54874|−1.54699|
|5|−.234|−1.89325|−1.56681|
|5|−.15625|−1.93157|−1.54841|

Matched R5/R4 raw magnitude ratios ~1.221/1.247 became ~1.0115/1.0009. All fine leave-one ranges remain negative (deep R4 [−1.573,−1.519], R5 [−1.649,−1.451]; shallow R4 [−1.565,−1.533], R5 [−1.634,−1.426]). Hence the earlier appearance of increasing instantaneous response curvature with R largely vanishes under the same analytically known noise controls. These are finite-step/burn nominal proxies for the continuous stationary identity, not true population bounds.

## 3. Actual finite-window physical field derivative: even variance softens in the opposite field direction

Coarse original physical windows around 1,2,4,8,16 and all taus were evaluated. Main matched rows for derivative of \(\chi(T)=V\,\mathrm{Var}(q_T)\) with respect to physical force F, raw to exact-CV:
| R | tau | T≈1 | T≈4 | T≈8 |
|---:|---:|---:|---:|---:|
|4|−.234|+1.277→−.887|−1.393→−5.931|−8.186→−10.733|
|5|−.234|−.465→−.852|+1.569→−12.022|−7.303→−29.146|
|4|−.15625|+1.706→−.904|−1.500→−6.726|−12.571→−14.651|
|5|−.15625|−.270→−1.143|+3.763→−17.056|−13.010→−43.780|

All six R/tau coarse CV estimates at T≈1,2,4,8 and all four leave-one subsets per row are negative. The independent time-even comparison has similar sign; at R5 T≈4 comparison derivatives −11.604 / −17.407, compared with true finite-window score estimates −12.022 / −17.056. The long-time estimates, particularly third-cumulant responses, are unstable; retain them in summary, no claim static susceptibility derivative or reliable higher normalized skewness. Larger R5 finite-window derivative magnitudes are not a proof of scale amplification: early-time coefficient is essentially unchanged after control and long overlapping-window noise remains.

Physical interpretation limited to these finite records: positive original mean q (about 1.25–1.63) increases under positive source, while **negative source tends to increase its fluctuation susceptibility** in the controlled linear-response diagnostic. This is consistent with R72's independent calibrated route requiring a nonzero negative source, not a way to infer the actual critical field by finite-amplitude extrapolation. R70/71 show full-law equilibrium reweighting is impossible, although particular short-time observable responses may be numerically close to the fluctuation comparator. Gate 1 actual population criticality still open; no mixing of the independently calibrated protocol with the original zero-field result.

Recompute only from the existing authorized archive root:
`python audit.py <root>` (stdout full derived results), `python short_time_static.py <root>` (stdout full static results). Compact summaries preserve all tau, horizons and estimators. Nothing adds physical integrations; the Gaussian lfilter is an analytic control from already acquired innovations. 
