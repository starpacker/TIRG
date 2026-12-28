# Proper static Gaussian ξ/L=.280 match: pure J² finite-gap b,c competitor survives independent mass/field calibration

Mathematical reference only. Original Fourier camera charges b=(1,1,0),c=(1,2,0), original h=1/250. Gaussian OU r>0, K_p=9|p|², unit diffusion. Pure J vertex V_J=2PφΔφ, λ=0 (Caballero–Cates eigenfield notation). Independent static mean and correlation-length calibration as specified, not fitting time-arrow. Not original interacting 3D u=1 or critical family. No physical samples.

## 1. Independent exact static anchor and tangent compensation

Set ξ/L=.280, r*=9/(4π² (.280)²). Machin identity π=16 atan(1/5)−4 atan(1/239), each arctan enclosed by 50-term alternating rational series, outward mass interval

    2.907814581572193 ≤ r* ≤ 2.907814581572194.

No fitting r to temporal sign. For fixed R construct a genuine smooth stationary perturbation family near Gaussian by auxiliary conservative quartic term κ J² (κ large finite-R, prior uniform contraction/tangent argument). This stabilizes quadratic J without changing first tangent. At J=0, independent static conditions M=μ X0=0 and C=ξ/L=.280 (or equivalent smooth even static correlation-length measure with nonzero mass derivative). Gaussian M_H=1/r*, M_r=0, C_H=0 by parity, C_r=−3/(4π r*^{3/2})≠0. Thus exact local static IFT gives H(J),r(J) without time-arrow information. Inversion X→−X,J→−J,H→−H (κJ² even) gives H odd, r even on unique local matched branch. In particular

    H′(0)=−Γ V_J,0,   r′(0)=0.

This follows also directly from mean equation at first order. Thus linear vertex is precisely Gaussian-normal-ordered V_J−ΓV_J. At order J², r″ is gradient tangent and H″=0, auxiliary quartic stabilizer is also gradient tangent. A first-order perturbation of a reversible diffusion by gradient drift remains reversible, so these second-jet terms contribute exactly zero to the time-arrow J² coefficient (stationary and dynamical both). Result applies to rigorous calibrated local family, not asserting unregularized pure quadratic drift globally stationary at u=0. A subsequent actual u>0 non-Gaussian extension requires separate continuity/proof; prior small-u theorem uses analogous stability arguments.

## 2. Exact finite-gap response with irrational static mass interval

Reuse previous rational Wick formula (source-only): for f=:X_bX_-b:, g=:X_cX_-c:,

    F2=μ2(f P0g−g P0f)+μ1(f P1g−g P1f)+μ0(f P2g−g P2f).

Script `static_match_interval.py` uses interval arithmetic for all rational stationary moments and Wick contractions, including r interval. OU exponential/integral time kernels evaluated by rational degree60 alternating Taylor bounds. I1/I2 kernels monotonic decreasing in each nonnegative rate by time-simplex representation; evaluate rate endpoint vectors at r_hi and r_lo to enclose them, avoiding divisions by near-equal uncertain rates. All source covariance rates q=K+r monotone. Output intervals rounded rational outward at 10^-15. Full original modes and charge-restricted supports produce identical interval fields for each of the three terms and total (R3 full123 vs7; R4 full257 vs9). Previous low-charge tree support proof applies at any positive r: 0,±b,±c,±(c−b),±(b+c if retained). Thus R≥4 fixed matched mass rates have identical pure J² result.

|R|exact outward interval for [J²]F_h|
|---|---|
|3|[−31186732381/500000000000000, −62373464761/1000000000000000] = [−0.000062373464762,−0.000062373464761]|
|4 and higher|[−78777425537/1000000000000000, −615448637/7812500000000] = [−0.000078777425537,−0.000078777425536]|

All exclude zero. Code and full/restricted JSONs in directory. These intervals include the exact irrational correct static anchor, not merely approximate decimal mass.

## 3. Necessary-condition implications

Even **independent exact field+mass static tangent matching** fails to eliminate pure J² finite-gap two-power competitor in this Gaussian anchor. Thus a universal algebraic symmetry/static matching selection rule that would force all pure J² camera responses null cannot be generally valid. In Caballero–Cates one-loop eigenfield picture, if pure J decays less fast than λ, a rigorous physical Jp dominance theorem must establish a genuine interacting RG cancellation/suppression of this competing camera direction, not merely calibrate mean/correlation length or suppress high UV. The exact coefficient here is at fixed r* and engineering h; actual critical family may change dynamic normalization and renormalized amplitudes, so no exponent or 3D nonperturbative claim. No Gate D PASS.
