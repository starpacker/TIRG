# Supplemental: actual multitime Hermite coefficient of a long record is a weighted sum, not the five-frame coefficient divided by time

**Analytical order-of-limits result, not actual fixed-detector long-time rate or Gate D PASS.** Original latent stationary interacting camera process, fixed physical lag h (may be original h_R). We do not alter observation or run acquisitions. A mathematical weak-readout scalar ε scales the latent signal only in this expansion, as in ROUND19. Assume fixed-R true L² mixing δ_R(jh) summable with the polynomial weight described below; exponential finite-box decay suffices (no uniform critical claim). True finite-R moments finite by quartic Lyapunov.

For n frames define the forward/reversed noisy laws, per-coordinate real standardized Gaussian detector, and their relative entropy I_n(ε). Charge selection plus stationary/inversion symmetry of two-time covariance applies for **any number of frames**, not just five. Thus d=3 for B (first possible nonzero order), d=4 for A. By analytic Hermite coefficient/Taylor proof of ROUND19, at each fixed n,
```
G_n := lim_{ε↓0} I_n(ε)/ε^{2d}
 = 1/(2 d!) Σ_{t1,...,td∈{0,...,n−1}} Σ_{a1,...,ad}
   [Δ E U_{t1,a1} ... U_{td,ad}]² .
```
Here ordered real indices account for repeated time/channel multiplicities; equivalent to multivariate multi-index squared moment differences divided by α!, no hidden gaussian assumption. If dth-order contrast vanishes, G_n=0. Δ is forward versus exactly reversed latent law; centered signal means zero. For A d=4, subtracting all disconnected pairings leaves Δ of connected cumulant exactly, because true two-time moments invariant under reversal. For B d=3, third connected cumulant equals moment.

Define ΔC_d(ℓ2,...,ℓd)=dth time-odd tensor anchored at t1=0 with integer lag offsets (possibly negative); p(ℓ)=max(0,ℓ2,...,ℓd)−min(0,ℓ2,...,ℓd). True stationarity counts exactly n−p(ℓ) anchor origins when p<n. Thus
```
G_n/n = (1/(2 d!)) Σ_{ℓ∈Z^{d−1}}
                  (1−p(ℓ)/n)_+ ||ΔC_d(ℓ)||_F².
```
This is an exact positive weighted sum at any n. Its coefficients increase monotonically with n; the observed five-frame coefficient per frame G_5/5 is not generally the long-record coefficient.

### Absolute summability from actual stationary mixing

Sort d times, split at their largest adjacent gap jh. For bounded-degree latent polynomial products F of the coordinates on one side, G on the other, conditional expectation on boundary states plus L² mixing gives |Cov(F,G)|≤δ_R(jh) ||F||₂||G||₂. For d=3 any split includes singleton of zero mean, so the full connected triple moment is this covariance. For d=4 split 1/3: first moment product is zero, and every subtracted pairing includes a cross-gap covariance; split 2/2: subtracting same-side product is exactly the split covariance, other pairings again contain cross-gap pair. Stationarity and fixed-R bounded latent moments therefore yield ||ΔC_d(ℓ)||≤C_R δ_R(jh) (even when repeated times on one side). No assumption that the projected camera process is Markov. The number of relative tuples with maximum adjacent gap j is O((1+j)^{d−2}) after anchoring, with fixed finite channel number. Hence if
```
Σ_j (1+j)^{d−2} δ_R(jh)^2 <∞,
```
the rate coefficient sum converges; with additional first-span weight (exponential mixing sufficient), truncation error O_R(1/n) follows.

Consequently the *iterated* true camera rate coefficient
```
lim_{n→∞} lim_{ε↓0} I_n(ε)/(n ε^{2d})
 = (1/(2 d!)) Σ_{ℓ∈Z^{d−1}} ||ΔC_d(ℓ)||_F².
```
Per physical time divide by h (duration n h asymptotically). B at each generic actual physical h in ROUND17 has a nonzero cubic contrast already in a triple of original frames, hence this coefficient strictly positive. For A degree-4 actual nonzero across generic h is still not proved. The Gaussian-independent/reference weak current in ROUND11 is not substituted for actual connected tensors here.

This gives independent, concrete long-record weak-readout coefficient to compare with original five-frame coefficient. It does **not** establish the opposite order of limits lim_(ε→0) lim_(n→∞) I_n/(n ε^{2d}), which requires uniform extensive remainder/cluster expansion or actual long-time filter likelihood control. It also does not establish fixed ε=1 original detector critical exponents or cross-R coefficient comparability; long lags can carry leading information even when 5-frame coefficient small. ROUND22 conditional test theorem gives a different actual long-time **lower bound** without exchanging this weak detector expansion and long time. No physical protocol changed.
