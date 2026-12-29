# B04 collaboration aid: exact mixed routing, not an outer-leg symmetry assumption

This is a small route audit for the existing B04 owner, not a parallel reallocation or a new physical experiment. The active actual conditioned dressed feedback remains open.

Original unoriented charge lines: a=(1,0,0), e=(0,1,0), b=(1,1,0), c_A=(1,2,0), c_B=(2,1,0). Coordinate exchange tau: x<->y fixes b, swaps c_A,c_B but swaps a,e as well. No spatial orthogonal map preserving both shared lines can swap c_A,c_B: a and b have different lengths, so each shared line must be fixed separately, whereas |a dot c_A|=1 and |a dot c_B|=2. Unconditional cubic symmetry is therefore insufficient to identify *the two original camera-conditioned* dressed terms.

For an actual routed scalar F(s,c) that includes all source legs, both actual projectors/masks, and conditioned noisy-history weights, assume joint equivariance F(a,c_A)=F(e,c_B) and F(a,c_B)=F(e,c_A). Then

F(a,c_A)-F(a,c_B)
 = 1/2 [F(a,c_A)-F(a,c_B)-F(e,c_A)+F(e,c_B)].

Thus any piece depending only on the shared short axis or only on the outer leg cancels *exactly*. The e configurations are mathematical relabelings, not added camera experiments. For a lifted pair K_B(phi)=K_A(tau phi) under an invariant base law, E[W(K_A-K_B)]=1/2 E[(W-W∘tau)(K_A-K_B)]. If the actual conditional weight cannot be conjugated, keep that discrepancy as a separate signed error. The four actual weights/masks must be written together before applying either identity.

For one single-shift shell cap, C_w(q)=∫_{S²}w(omega)(q dot omega)_+ dΩ. If the actual even angular profile is proved to have w=w0+omega^T M omega+epsilon(omega), with symmetric M and bounded even residual, then

C_w(c_A)-C_w(c_B)=3π/(4√5)(M_yy-M_xx)+E, |E|≤π√2||epsilon||∞.

Proof: for q≠0 rotate the polar axis to q, integrate omega_i omega_j (q dot omega)_+ over its upper hemisphere; the tensor is π|q|/4 (I+qhat qhat^T). Equal q lengths cancel constant and trace; xy product equal, the difference is 3(Myy-Mxx). Even residual replaces each positive part with half absolute value and | |cA·omega|-|cB·omega| |≤|(cA-cB)·omega|; the latter integrates to 2π |cA-cB|. Only the tau-odd part of the profile contributes. This is NOT a theorem that the actual profile is quadratic or close to it, nor a bound on multiple simultaneous masks or the entire dressed resolvent. The exact remaining quantity is the mixed conditioned angular/route moment.

Suggested use in ongoing B04: choose one highest-margin actual dressed term, lay out four tau-related sources, weights and masks, determine whether every factor is jointly conjugate; only then take the signed mixed difference. For a verified single-cap profile insert the displayed anisotropy plus certified residual. Compare with independently established actual p_B J_B scale, not the finite R3 center. Keep B02 mean direction / B03 true movie transfer / B06 independent scales distinct. No change to original M1, h=.004, fixed drive, or confirmation.

