# Actual full-field strictly positive transformed zero-mode source at fixed drive
2026-12-30. **Original continuous zero-field finite-cutoff interacting M1, full stationary law.** No high-shell clamping, no Gaussian substitution, no weak-drive expansion, no new trajectory. This is an exact microscopic change of observable, NOT a claim that a renormalized critical conjugate field has been determined. It eliminates the direct gradient term from the averaged drift and obtains a uniform positive mean of the resulting source even if the original cubic skew is uncontrolled.

Let c=a/9, a=.18√3, Z=∫ψ², Q=∫ψ⁴, M_j=∫ψ^j, G=∫|Dψ|², G_1=∫ψ|Dψ|², n=dim(P)/V. Original b_q = −τq−M_3/18+aG (+h if an independent uniform field is inserted). Exact finite-dimensional Ito:
```
L (Z/2) = n − 9G − τZ − Q/18 + aG_1 (+h q).
```
This uses the actual orthogonal Galerkin projector and no locality approximation. Define composite field φ=ψ+cψ²/2 pointwise, **not projected** because only its spatial moments are being used, and composite zero-mode q_tilde=∫φ=q+cZ/2. This is an observable, not an assumed globally invertible change of stochastic variables. Exactly
```
L q_tilde = −τ q_tilde − ∫φ³/18 + H(ψ),
H(ψ)= c n − cτ Z/2 + c Q/36 + c a G_1 + c² M_5/24 + c³ M_6/144
      (+ h (1+cq)).
```
The original aG cancels **exactly** with −9cG. The polynomial identity uses ∫φ³=M_3+(3c/2)Q+(3c²/4)M_5+(c³/8)M_6, so no projector defect or approximate gradient elimination enters the spatial average. In finite R moments exist by the actual confining diffusion, and stationarity of Z gives
```
E H = a E G + c τ E Z/2 + c E Q/12 + c² E M_5/24 + c³ E M_6/144 (+h).
```
If h is included, the h q term from radial stationarity cancels the h c q term. We only claim the numerical bounds below for h=0.

## Sign certificate
For every real x and c>0,
```
c x⁴/12 + c² x⁵/24 + c³ x⁶/144
 = c x⁴ ((c x+3)²+3)/144 >= c x⁴/48.
```
Jensen E Q≥(E Z)². For −t≤τ≤0,
```
E H >= a E G + c (E Z)²/48 − c t E Z/2
     = a E G − 3c t² + (c/48)(E Z−12t)²
     >= a (E G − t²/3).
```
Use the strictly proved **actual unclamped** all-mode gradient lower from 018c2e0, not the high-band clamped comparator. This yields for all sufficiently large R:
| original mass window | full actual EG lower | transformed E H strict lower |
|---|---:|---:|
| τ≥−.234 | .353 | .1043 |
| τ≥−.30 | .3429 | .0975 |

At actual stationarity τ E q_tilde + E∫φ³/18=E H. In particular an unshifted full *microscopic* reflection-symmetric composite field with vanishing transformed mean and odd third moment is incompatible with this bound. A putative shifted/emergent infrared-symmetric critical point may have nonzero microscopic odd composite moments, so this is not an exclusion of such a point. It cannot justify altering the physical external field without permission. The formula identifies a strictly positive microscopic transformed source irrespective of skew in the original ψ, and why finite-noise field calibration cannot be bypassed by passive reflection symmetry. It is not a Wilsonian magnetic coupling or proof of actual critical field. The actual original infinite-scale conditional restoring feedback and independent spatial/temporal scaling remain unclosed. First gate INCONCLUSIVE.
