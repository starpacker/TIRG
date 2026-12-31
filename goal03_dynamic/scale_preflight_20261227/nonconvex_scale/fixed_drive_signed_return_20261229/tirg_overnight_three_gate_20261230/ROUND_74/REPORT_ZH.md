# R74 — 原零场实际主动源与独立校准反场量级直接核对

2026-12-31 10:49 Shanghai. Gate D OPEN. No new integration or observation. Only archived original R4/R5 time-even static moments and separate previously frozen field-calibration parameter receipts. This is a quantitative diagnostic motivating a decision on the physical scan; it is not an estimate of a true critical field.

The original zero-field equation has positive spatially uniform source \(aG\), \(G=\int|\nabla X|^2\) in the R-normalized physical convention. For the original finite-burn static archives, R58's analytic known-noise Gaussian control gives an unbiased mean estimator \(G_{\rm CV}=\overline{G-G_{\rm ref}}+E G_{\rm ref}\), independent of any fitted feedback. Its output in the actual original fine-step records:

|R|original tau|raw mean aG|CV mean aG|CV mean q|
|---:|---:|---:|---:|---:|
|4|−.234|.12719748|.12704552|1.62840|
|4|−.200|.12845416|.12830468|1.46559|
|4|−.175|.12925230|.12910449|1.34456|
|4|−.15625|.12975991|.12961320|1.25445|
|5|−.234|.13025043|.13025977|1.63104|
|5|−.15625|.13281996|.13282218|1.26192|

The leave-one-chain variations of the controlled source across individual rows are <.00042. This does not quantify burn-in/stationary error or give a statistical CI. Importantly the source magnitude is robust to the stochastic control and changes little with bare mass across these actual finite samples, unlike the apparent raw scale enhancement of susceptibility and time response.

**Separately**, the already frozen independent zero-mean and length-ratio calibration used actual negative physical fields \(F_4=-.1287442443\), \(F_5=-.1378264338\), \(F_6=-.1444093619\) (R72). Its analytic predictor tends to −.1445947. The original R4 positive source interval of nominal values [.12705,.12961] is within ~1.32% of the independent same-R calibrated opposing source magnitude, and R5 [.13026,.13282] is within ~5.50%. These are different mass/field protocols; subtracting their source estimates is not an exact Ward residual, and the original mean q is far from 0. In particular no claim is made that \(F=-aE G\) tunes the true coexistence/critical field. The true cubic skewness and its field response may also be essential. R67's rigorous stationary mean equation \(E[\tau X+X^3/18]=F+aE G\) and original actual lower \(aE G>.107\) explain why an O(.14) compensating field is physically plausible rather than an arbitrary adjustment to the arrow.

Thus there is convergent, independent *diagnostic* evidence: original fixed drive supplies a finite positive bare uniform source; actual original finite response in R73 softens fluctuations toward negative field; separate field/mass calibrated R3–6 finite-box path already has matching static length and time-even clock and the compensating field of this magnitude. Neither the original zero-field no-go nor the criticality of the alternative has been proved. This evidence supports a scientifically meaningful recovery route without reusing calibration as original acceptance.

Recompute `python mean_source.py <existing-archive-root>` on prior original static receipts only. Script extends R73 static polynomial CV code with the direct first-moment source. Compact results retain all six fine-step rows and leave-one values. No physical data generated.
