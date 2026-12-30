# First gate: strictly positive true interacting active generated field on a broad UV band
2026-12-30. Original physical normalization, a=.18√3 fixed, τ∈[−.234,0], zero bare uniform field. **Not an infinitesimal shell:** H is the entire original spherical annulus .7≤|k|/R≤1, comprising asymptotically 65.7% of Fourier modes. The actual nonlinear ACTIVE clamped high process at zero low background has strictly positive uniform source >.01, uniformly for sufficiently large R. This does not yet transfer to the original full stationary law. No data acquisition.

## 1. Original restricted dynamics and comparison
Let n=dim H/V, A_H=−9D²+τ. Actual y is stationary for the restricted original high drift
$$
 dy=[-A_H y-P_Hy^3/18+aP_H|Dy|^2]ds+\sqrt{2/V}\,dB_H.
$$
A_H≥c=9(.7)^2−.234=4.176. Compare to stationary OU Y with rate A_H on the same noise. This is a mathematical coupling; no replacement of the actual stationary law. Finite-volume tight marginals and time averaging give a joint stationary coupling. Let w=y−Y and z=(y+Y)/2. Then the exact secant satisfies (y³−Y³)w=3z²w²+w⁴/4.

The actual stationary squared-difference equation, with exact secant and decomposition of |Dy|², yields
$$
 c X^2+\frac{Q^4}{72}+\frac{Z^2}{6}
 \le [F+2a\,d_G Q+(a/2)Q^2]X,
$$
where X=(E||w||²)^{1/2}, Q=(E||w||₄⁴)^{1/4}, Z=(E∫z²w²)^{1/2}, F=a(E∫|DY|⁴)^{1/2}+(E∫Y⁶)^{1/2}/18, d_G=(E∫|DY|⁴)^{1/4}. Derivation: by spatial and probability Hölder the mixed term 2a E〈w,DY·Dw〉≤2a Q d_G X using ||Dw||₂≤||w||₂. Self term a E〈w,|Dw|²〉=−(a/2)E∫w²D²w≤(a/2)Q² X. The Gaussian force is bounded by F X. No small-n expansion; the positive thermal term Z²/6 is retained and is crucial to price the cubic skew.

## 2. Explicit comparison moments and actual gradient/cubic bounds
By lattice Riemann convergence, 2.74<n<2.77 for sufficiently large R (limit 4π(1−.7³)/3). The actual Gaussian comparison point variance satisfies
$$
 \sigma_0^2=V^{-1}\sum_{k\in H}(9|k/R|^2+\tau)^{-1}<.44.
$$
For worst τ=−.234 the limiting radial integral 4π∫_.7^1 r²/(9r²−.234) dr is certified upper .43508690313 by a decreasing rational left Riemann sum and π upper. The strict gap permits the displayed .44 for sufficiently large R. Gradient total comparison power G_Y=(n−τ σ_0²)/9<.32 and G_Y≥n/9; cubic lattice symmetry gives isotropic gradient point covariance so E|DY|⁴=5 G_Y²/3. Also EY⁶=15σ_0⁶. Thus F<.193, 2a d_G<.402, a/2<.156, √σ_0²<.664 and √(n/9)>.551, all verified rationally. Put B(Q)=.193+.402 Q+.156 Q². The real coupled variables obey
$$
 D_*= B(Q)X-4.176 X²-Q^4/72\ge0,\quad Z≤\sqrt{6D_*}.
$$
Feasibility implies Q²≤√(18/4.176)B(Q)<2.077 B(Q); quadratic comparison gives Q<1.65, then X≤B(1.65)/4.176<.307. This is a uniform bound, not fitted to samples.

True active gradient G_y and cubic C_y obey
$$
 EG_y\ge(.551-X)^2,\qquad
 |EC_y|\le3 Z(.664+X/2)+Q² X/4 .
$$
The first is the triangle inequality on D y=D Y+D w. The second uses EC_Y=0 and y³−Y³=3z²w+w³/4 with actual joint-law Cauchy. Thus to certify positive generated field it suffices to bound below
$$
 18a(.551-X)^2-3\sqrt{6D_*}(.664+X/2)-Q²X/4 .
$$

## 3. Exact integer interval certificate
check.mjs covers every feasible rectangle X∈[0,.307], Q∈[0,1.65] with width .001. It rounds D_* up using B(Q_hi)X_hi−4.176 X_lo²−Q_lo⁴/72, excludes only strictly negative upper, rounds square root upward by exact integer square check, and evaluates the remaining margin downward using a>.31176, X_hi, Q_hi. The grid code uses rational scaled integers (10^-12), not stochastic sampling or approximate optimizer. It verifies:
- 506,550 rectangles total; 333,301 excluded, 173,249 bounded;
- strict worst margin ≥ .181304432120 > .18.

Hence
$$
 \boxed{a EG_y-EC_y/18>.01}
$$
for the actual broad high stationary nonlinear ACTIVE system at q=0 across τ∈[−.234,0], sufficiently large R. This is a physical s-time field magnitude. Both the reduction in G_y and the interaction-induced skew C_y are paid, not set to Gaussian values. Unlike the earlier thin shell, n does not vanish; the sign survives the combined high modes' internal coupling. Reflection reverses it for negative drive.

## 4. First-gate meaning and sharp limit
This proves that the majority high modes, *when the remaining original lower modes are clamped to zero*, produce a strictly positive uniform source at the true fixed drive, so the high sector alone cannot have zero effective uniform field at centered background. It is stronger than adding independent thin-shell tadpoles. It is NOT the true conditional law of the original full model: remaining low modes fluctuate, can shift critical center m, and can create signed feedback. The actual complement transfer identity in e67f2b1 still needs its true forcing/cross-cubic debt. In particular a positive drift at q=0 alone cannot rule out a shifted critical endpoint. No claim that the entire original zero-field model lacks or has criticality. First gate OPEN. No new trajectories.

Reproduction: run node check.mjs. Result saved as RESULT.json.
