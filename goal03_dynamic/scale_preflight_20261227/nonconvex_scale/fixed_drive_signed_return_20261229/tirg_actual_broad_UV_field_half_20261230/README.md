# First gate: positive actual field from the full clamped upper 87.5% Fourier band
2026-12-30. Improves 9c8c497 from cutoff .7 to .5 by retaining the **actual derivative norm of the coupled error**, rather than replacing it by its full L² norm in the active terms. H is all .5≤|k|/R≤1, original full upper spherical band, fixed a=.18√3, τ∈[−.234,0]. At zero remaining background, its true interacting active stationary source is >.013 uniformly for sufficiently large R. The original full marginal is NOT identified with this clamped law.

## 1. Retain the actual kinetic energy
Use the exact same-noise active y versus OU Y on H, w=y−Y, z=(y+Y)/2. Define X²=E||w||², K²=E||Dw||², Q⁴=E||w||₄⁴, Z²=E∫z²w². Original secant and active gradient decomposition give
$$
 9K²+\tau X²+Q⁴/72+Z²/6
 \le F X+2a d_G Q K+(a/2)Q² K .
$$
Here F=a√E∫|DY|⁴+√E∫Y⁶/18 and d_G=(E∫|DY|⁴)^{1/4}. This follows from the exact stationary squared difference, not a covariance ansatz. The active mixed term uses ||Dw||₂, and self term −a/2∫w²D²w uses ||D²w||₂≤||Dw||₂. Crucially X≤2K because all w modes are in the upper half-band. Therefore
$$
 (9-4\cdot.234) K²+Q⁴/72+Z²/6
 \le [2F+2ad_G Q+(a/2)Q²] K .
$$
The kinetic absorption coefficient is still 8.064, avoiding the loose smallest-eigenvalue estimate 2.016 times the wrong active norm.

## 2. Actual comparison moments
n=dim H/V→7π/6≈3.66519, so 3.65<n<3.68 for sufficiently large R. Gaussian comparison OU at actual worst τ=−.234 has σ0²<.74 because exact radial Riemann upper for the limiting integral 4π∫_.5^1 r²/(9r²−.234)dr is .736865854916. Its total gradient power G_Y=(n−τ σ0²)/9<.429 and ≥n/9. Original radial band cubic symmetry gives E|DY|⁴=5G_Y²/3, and EY⁶=15σ0⁶. Rational arithmetic gives F<.31, 2ad_G<.465, a/2<.156, √σ0²<.861, √(n/9)>.636.

With B(Q)=.62+.465 Q+.156 Q², real coupled quantities satisfy
$$
 D_*=B(Q)K-8.064K²-Q⁴/72\ge0,\qquad Z\le\sqrt{6D_*}.
$$
Feasibility implies Q²≤√(18/8.064)B(Q)<1.495 B(Q), hence Q<1.65 and K≤B(1.65)/8.064<.225.

## 3. Exact 2D certificate
Actual gradient power EG_y≥(.636−K)² directly by derivative norm triangle. The actual cubic skew bound is
$$
 |EC_y|\le 3Z\sqrt{E||z||²}+\tfrac14Q² X
 \le3\sqrt{6D_*}(.861+K)+Q²K/2,
$$
using X≤2K and comparison EC_Y=0. Both are paid simultaneously, not separately optimized. The lower field margin 18a EG_y−|EC_y| is therefore
$$
 18a_{\rm lo}(.636-K)^2-3\sqrt{6D_*}(.861+K)-Q^2K/2 .
$$
Exact integer interval calculation covers [0,.225]×[0,1.65] with step .001, outward rounding the square root verified by integer square. All 371,250 rectangles accounted for: 191,082 excluded by negative D_* upper, 180,168 bounded. Minimum lower .240721604680>.24.
$$
 \boxed{a EG_y-EC_y/18>.013\quad (.5\le|k|/R\le1,\ \text{true active clamped high law}).}
$$
This proves an explicit strictly positive generated field from 87.5% of Fourier modes interacting jointly at the actual fixed drive, without treating them as independent infinitesimal shells. It is a new domain extension, not a Gaussian assertion. Run node check.mjs; exact result in RESULT.json.

## 4. What still must be solved to answer the first gate
Remaining physical lower sector |k|/R<.5 has negative bare mass modes and can be critical. Its actual full feedback, including complement-force and mixed cubic terms, may offset the positive broad-band source or shift the critical mean. The exact full complement transfer bound e67f2b1 identifies the signed debts; this proof does not assume them small. The first gate requires true original stationary criticality or rigorous full-field exclusion, not only a nonzero source in a clamped submodel. No new physical acquisitions; Gate D remains OPEN.
