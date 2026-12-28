# True passive original R3 hidden probe spectral mass at exact frame interval

Use independently derived actual passive bounds in fn_history_bc_odd_reachability/ACTUAL_R3_RAYLEIGH_BOUND.json, original r=u=D=1,H=0,R3, 123 real modes. Not Gaussian reference, not active data. Actual odd neutral scalar A=−L. For any normalized trial H with R_H=〈H,AH〉/||H||², its positive scalar spectral measure ν_H obeys ∫λ dν_H=R_H. Thus for Λ>0:
 **ν_H([0,Λ])≥max(0,1−R_H/Λ)** (Markov), and true stationary passive normalized correlation
 **〈H,P_h H〉/||H||²=∫exp(−hλ)dν_H≥exp(−h R_H)** (Jensen).
These control actual spectral mass of the *probe* and survival, not spectral amplitude of reached physical sources.

At original h=.004, Λ=h^-1=250, apply strict rational upper R_H from actual Gibbs IBP:
- Hidden zero H=X0: hR_H≤0.012335590765 (approx, use outward rational), low spectral mass ≥0.9876644, normalized one-frame covariance ≥0.9877401 (conservative alternating Taylor lower 1−x+x²/2−x³/6).
- Hidden d− neutral triad F=X_b X_−c X_−(b−c): hR_H≤0.448601320524, low spectral mass ≥0.5513986, normalized covariance ≥0.6369739. Complex Hilbert extension, or at least one real or imaginary component with Rayleigh no larger than bound.

This is stronger than saying small hidden directions exist: their actual true passive probe spectrum carries substantial mass below inverse frame gap. Q_bc sector contains them even though direct P_bc odd-neutral projection vanishes. Still not a statement about how actual F_a=A_e P_a f or T P_a g excites them. An exact necessary coupling relation: for any actual reached F,
 ||Π_{≤Λ}F|| ≥ ( |〈F,H〉|/||H|| − ||F|| sqrt(R_H/Λ) )_+.
Proof split the inner product into low and high spectral projection, high H norm bound by above. Independently calibrated physical overlapping source could therefore certify real slow spectral excitation rather than assume it; no such reached overlaps verified yet. This would still not prove a signed antisymmetric memory lower because cross terms can cancel. To establish relative Jp need actual measured/analytic reached rows and critical growth, not simply dropping all odd modes.

Rational arithmetic verification script included. No new physical integrations, original protocol unchanged, Gate D remains unproved.
