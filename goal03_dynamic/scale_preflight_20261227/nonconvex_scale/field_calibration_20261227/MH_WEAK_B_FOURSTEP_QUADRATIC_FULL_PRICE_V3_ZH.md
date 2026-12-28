# V3 complete actual signed-orbit quadratic fee (final milestone)

The V2 complete envelope and its frozen hash manifest remain unchanged. V3 replaces only the generalized nonharmonic gate-gradient × harmonic rejection mixed price; every complementary residual, exact common-gate scalar, true K hold/accept branch, and actual preparation commutator remains represented.

For local quartic part of actual log acceptance,
  grad_y ell4 = Π(x Δ²)/4 + Π(Δ³)/6 − h[Q Π(y³)+3 Π(y² Q y)]/12.
An independent FFT fixture of actual original-MH gradient vs the full harmonic, quartic and squared-N decomposition agrees to 1.335e−15. On the reference inner linear proposal, its OU inverse derivative produces a signed orbit mixed V polynomial of degree5, with common actual α1_(ell<0) scalar retained outside projection. Direct 6,851,232 Wick calls each weight; independent genuine K twin 147,780,720 calls, 58,601,844 degree5 groups. Accumulated coefficient absolute mass retained throughout gradient, raw, Wick and norm operations. 64-bit mantissa or better long double, NEAREST mode, finite call-count guard <1e9, 1e−8 relative absolute mass rounding cushions. No physical samples, no refit.

Exact Gaussian stratum moments are then directed through all finite actual **outer** nonlinear common-mean shift terms. L2 prices for V direct base ≤3.620213e−8, weighted outer ≤6.961956e−8, twin ≤3.857237e−8; actual hold/twin mixture≤5.290011e−8. Score L4 × scalar conditional rho L4 and edge symmetric mixed identity give **.024990 micro** combined (J .016879 micro), including both mixed orientations and real K propagation.

The **inner** nonlinear shift of quartic gradient is separately bounded via directed Taylor shifts plus exact polynomial mean-shift error in OU inverse derivative. The remaining N² log derivative, modewise positive-coefficient Πy⁵ dominance, and harmonic mean-shift error are retained. Gr remainder L2 a ≤2.821e−5, b≤1.931e−5; generic actual Gr×rhoH total combined ≤.524224 micro. This replaces the prior 1.614372 micro generalized nonlinear G×H overprice, adding the tiny signed quartic fee.

Final complete conservative actual quadratic residual envelope:
  |Q_J| ≤ **2.793696 micro**,
  |Q_(J+[H,K])| ≤ **4.252418 micro**.
All six-by-four disjoint residual component pairs (and any grouped replacements covering both directions) priced. Original true-K generic fee <131 micro; this V3 is substantially tighter (~47× J, ~31× combined relative to 130 micro reference coarse price). Still does not reach the desired <1 micro target, and the remaining dual propagation and actual preparation error differ from this quadratic term. No declaration of original four-step sign, IA<IB, critical exponent, or Gate D PASS.

Reproduce final new stage:
 g++ -O2 -std=c++17 mh_weak_B_fourstep_quadratic_OUq_harm.cpp -o /tmp/ouq
 /tmp/ouq direct base > MH_WEAK_B_FOURSTEP_OUQ_HARM_DIRECT_BASE.json
 /tmp/ouq direct outer > MH_WEAK_B_FOURSTEP_OUQ_HARM_DIRECT_OUTER.json
 /tmp/ouq twin base > MH_WEAK_B_FOURSTEP_OUQ_HARM_TWIN.json
 OPENBLAS_NUM_THREADS=1 python mh_weak_B_fourstep_quadratic_OUq_harm_directed.py
 OPENBLAS_NUM_THREADS=1 python mh_weak_B_fourstep_OU_grad_remainder.py
 OPENBLAS_NUM_THREADS=1 python mh_weak_B_fourstep_quadratic_full_price_v3.py
High-memory twin run is exact coefficient arithmetic with rounding guard; no big intermediate persisted. See previous common-gate and V2 reports/manifests for all dependencies and failed bounds.
