# Actual critical sharp-cutoff broad-return route: signed mask difference recovers thin intersection attenuation

This is a deterministic sharp-index estimate to use in the actual conditional-field Schur return, not a new simulated model. Root's earlier O×I obstruction (outer fixed shell O_R and broad safe interior I_R) is real: for |ℓ|~R, #O_R∩(I_R+ℓ)=Θ(R²); uniform L² of the actual multiplier f alone cannot suppress absolute cross transfer. The useful distinction is the *signed external low-momentum change of the broad mask*. No new cutoff or field assumption.

## 1. One changed broad mask is a thin shell even for high transfer

Let O_R lie in a shell of bounded width about R. Let I_R be a concentric broad annulus with radii r_-(R),r_+(R)≤CR (e.g. safety radius and buffer radius R−W). Fix q∈Z³, |q|=O(1). Denote U_q Fourier shift and D_q=P_I−U_q P_I U_q^*. Its diagonal support lies in the union of two bounded-width shells about r_±, since ||k+q|−|k||≤|q|. For every ℓ,
    # {k∈O_R : D_q(k−ℓ)≠0} ≤ C_q R²/(1+|ℓ|).
This holds also at |ℓ|~R and arbitrary unequal shell radii. Proof: enclose each lattice point by disjoint unit cubes, enlarging widths by √3. In coordinates parallel to ℓ of length d>0, the difference of the two squared radial distances restricts the parallel coordinate to interval length O_q(R/d). Cross section of the fixed outer annulus has area O(R) (including near pole). Their intersection has volume O_q(R²/d), combined with O(R²) single shell count at small d. The center of the axial interval changes with the inner radius but not its length. No asymptotic independent-cap approximation.

Thus for the actual conditional multiplier f, arbitrary Fourier coefficients,
    R^-2 ||P_O M_f D_q||HS² ≤ C_q Σ_ℓ |f_ℓ|²/(1+|ℓ|).
For f−f_K with tensor Fejer filter as in prior actual thin-shell proof,
    R^-2 ||P_O M_(f−f_K) D_q||HS² ≤ C_q (K+1)^−1 ||f||₂².
In contrast, replacing D_q by P_I does NOT have this bound.

## 2. Quantitative signed direct return, with an actual coefficient

For any multiplier f,g (possibly true conditioned coefficients, not fixed reference) the trace difference of direct broad return is exactly
    Tr[P_O M_f (P_I−P_(I+q)) M_g P_O]
      = Σ_ℓ f_ℓ g_−ℓ Σ_{k∈O} D_q(k−ℓ).
For large transfer |ℓ|≥K the normalized absolute bound is C_q/(K+1) ||f||₂||g||₂. If just one coefficient is replaced by Fejer error, C_q (K+1)^−1 ||f||₂||g||₂ also follows from |1−χ_K(ℓ)|/(1+|ℓ|)≤C/K. E|Q| times this bound is legitimate whenever the actual weighted L² product is bounded; this is independent of the angular sign of Q. For f=g real, each signed coefficient is |f_ℓ|², but the mask difference can have either sign. Fixed diagonal bounded weights on O or safe I preserve high-transfer bound, and shifting a smooth physical I stiffness by fixed q costs O(|q|/R) away from the mask boundary with bounded derivative. Hence the direct *change* may reduce to actual fixed transfers even if the unsigned broad return remains O(1).

Exact integer check.py records O radius [R−1,R], I radii [.6R,.9R], ℓ=(R,0,0), several q and R to192; direct overlap Θ(R²), absolute change grows only O(R) in this fixture. This is exact geometry, not the actual field weight distribution or a numerical bound on the full Schur covariance.

## 3. Exact dressed boundary feedback still must be priced

For actual positive H=a+α M_f, H≥c>0 on safe region, write embedded inverse L_J=ι_J H_JJ^-1 ι_J^*. With J=I∩(I+q), E=I\J, elementary Schur complement yields
    L_I−L_J=Z_E S_E^-1 Z_E^*,
    Z_E=ι_E−L_J H ι_E, S_E=H_EE−H_EJ H_JJ^-1 H_JE≥c.
Use both E_+,E_- to calculate L_I−L_(I+q) as a difference of two exact PSD return terms. At the outer sandwich,
    P_O H (L_I−L_J) H P_O=(P_O H Z_E) S_E^-1 (P_O H Z_E)^*,
    P_O H Z_E=P_O H ι_E−P_O H L_J H ι_E.
The first, direct, boundary injection is covered by the signed-mask thin intersection estimate. The latter is *dressed interior feedback* with actual H_JJ inverse. It shares the same coefficient f; cannot be replaced by independent random phases or removed by the direct lemma. High intermediate transfers may cancel in net displacement so a naive all-steps high-transfer suppression is false. A legitimate next condition is a mixed signed contraction bound on the dressed P_O H L_J H E, or a finite-path expansion with the low net-transfer loops retained as an effective bulk vertex. Also if external q changes the true conditional field, its change needs independent pricing; the lemma compares masks holding actual f,g fixed.

This sharply distinguishes the prior broad unsigned obstruction from a provable external-low-momentum cancellation on direct terms. It is one actual geometric pricing step toward the |k| surface and σ/E mixing competition, not full actual active fixed-drive Schur cancellation, critical θ, IA/IB exponent, or Gate D PASS. No new physical data/confirmation.

## 4. Common routing shifts: full dressed Schur covariance is Lipschitz without bounding f∞

There is a stronger cancellation when *all* nested masks are shifted by the same fixed q. For the actual positive convolution multiplier H=a+α M_f on safe physical shell, Fourier translation U_q commutes exactly with M_f on the unrestricted index space. Between two finite shifted compressions,
    U_q^* H U_q = H + Δ_q a,
    Δ_q a(k)=9(|k+q|²−|k|²)/R².
At |k|≤CR, |Δ_q a|≤C_q/R. If both domains are in the safe region and H≥c, then on original finite space
    (1−ε)H ≤ H+Δ_q a ≤ (1+ε)H, ε=C_q/(cR).
This estimate uses no sup norm of f, no factor from high number of modes, and no approximation of actual conditional coefficients.

For any disjoint masks O,I, write S_O(H;I) for the exact Schur complement (positive effective stiffness after eliminating I). Its quadratic form is min_y <(x,y),H(x,y)>. Thus the same relative Loewner inequalities apply to S and reverse inequalities to S^-1. Exact translation covariance of elimination implies
    U_q^* S_(O+q)(H;I+q)^−1 U_q
      = S_O(H+Δ_q a;I)^−1,
    ||S_O(H+Δa;I)^−1−S_O(H;I)^−1||op ≤ ε/[(1−ε)c].
This prices *all* broad dressed inverse paths under common routing shift, including arbitrarily high transfer, without termwise expansion. For O fixed-width outer band and any uniformly bounded signed test T on O,
    R^-2 |Tr T (U_q^* S_(O+q)^−1 U_q−S_O^−1)|≤C_q ||T||op/R.
True low weight Q can be included by E|Q|. This statement concerns a mathematical comparison of shifted domains for the **same** actual conditioned multiplier; if shifted mask exits the original hard cutoff, the shifted comparison must be interpreted as mathematical finite compression of the same f, not as a new physical mode. Relative shifts of only one mask are NOT included.

Consequently routed chains related by a global index translation may be canonicalized at O(R^-1) absolute trace price, reducing all geometric competition to relative mask shifts and conditioned-field differences. The direct high-transfer difference of relative masks is handled by §§1–2. The relative dressed boundary motion of §3 remains genuinely unpaid. This does not exclude a nonlocal |k| term that arises from *relative* outer clipping.
