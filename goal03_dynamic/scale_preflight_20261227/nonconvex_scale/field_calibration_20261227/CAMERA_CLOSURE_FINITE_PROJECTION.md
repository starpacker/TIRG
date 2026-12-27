# Low-cost exact closure projection and conditional KL witness bound
This extends the exact phase-fiber chain rule, with no physical observations or new gate.
For translation-invariant monomial movie functions, net mode charge is n q where primitive q3=±1. Rotating only the third mode by α across the entire movie multiplies a monomial by exp(i n q3 α). Thus:
- two rotations 0 and π, signed difference divided by 2, select all odd closure harmonics; the equal average retains even harmonics (not neutral-only in general). This projects B's whole weak first-order sector by sign parity.
- for any translation-invariant polynomial of total degree ≤8, |n|≤floor(8/||q||1)=2 for either camera. Three rotations by 0, 2π/3, 4π/3 therefore extract exactly n=0. This finite three-point projection is **not valid as a neutral projection for clipped/non-polynomial scores**, whose higher harmonics may survive; for exact neutral law use continuous uniform whole-mode phase scrambling.
- these rotations commute with time reversal. Detector conjugate partners rotate oppositely. A symbolic integer charge audit and synthetic monomial test confirm numerical implementation.

## Strict finite-drive conditional closure lower bound
Let forward law P, reversed Q, neutral quotient Z, full KL I decomposed I_Z+I_close as above. Define hybrid R=P_Z Q_(χ|Z), so D(P||R)=I_close. For any frozen |f|≤1 with f∘time-reversal=−f, E_Q f=−E_P f. Because R and Q share the conditional χ given Z, TV(R,Q)=TV(P_Z,Q_Z)≤sqrt(I_Z/2). If |E_P f|≥m_L and I_Z≤U_Z are independently certified in the same physical protocol, then
 |E_P f−E_R f|≥2 max(0,m_L−sqrt(U_Z/2)).
Pinsker and bounded f give
 I_close≥2 [max(0,m_L−sqrt(U_Z/2))]^2.
Unlike direct whole-arrow Pinsker, this lower-bounds the conditional closure contribution even if the neutral marginals differ. It requires a numerical neutral upper U_Z; formal even-g onset is insufficient. No valid U_Z has yet been supplied for a new scale, and no new finite-drive lower bound is claimed. Future use is a preregistered analytic control after static calibration, not a change of original Gate D.
