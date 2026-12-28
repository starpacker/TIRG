# Actual hidden-only nonlinear coordinate Ward: no camera readout derivative; split measured and hidden noise rows

Original finite Galerkin u>0 passive base, L=DΔ−G·∇, actual physical drift V=V_J. F=.5Pφ² vector, M=DF=P(φ·) symmetric. Let C be projection onto the actual measured real Fourier coordinates (b,c for their pair, or all actual camera coordinates for the full movie); Q=I−C. Both commute K and field sign. Keep original cutoff. Define F_H=QF, F_C=CF. The hidden transform is mathematical coordinate change of the same process, not a physical apparatus intervention or change of observed fields. Use smooth localized flow to justify true finite-R mixed derivatives; all identities on polynomial form core with actual quartic moments.

## 1. Decompose missing noise by observed vs hidden index, exact no readout derivative

For arbitrary F_H,
 [L,A_H]=W_H·∇+D S_H:∇²,
 A_H=F_H·∇, S_H=DF_H+DF_Hᵀ=QM+MQ,
 W_H=D ΔF_H−DF_H G+Hess U F_H.
Compared with full previous W=DΔF−M G+Hess U F,
 **W_H=QW+[Hess U,Q]F.**
Since linear kinetic and mass commute Q, only actual quartic Hess B contributes [B,Q]; explicitly observed component C B QF, hidden component −Q B CF (all sharp projection exact).
Split full missing noise tangent N_miss=−2D M:∇² into
 N_H=−D(QM+MQ):∇², N_C=−D(CM+MC):∇².
Thus N_H=−[L,A_H]+W_H·∇. N_C has at least one measured row/column (finite number fixed), no pure hidden-hidden diffusion row. This distinction is not a smallness estimate; N_C coefficients/other index can involve all modes.

For actual noisy camera test O, F_H has no measured components, so O'_{F_H}=0 even for the full multiple-frame detector functional. Exact whole-path mixed coordinate Ward including true stationary initial law:
 **M(V,N_H;O)=L_{[V·∇,A_H]}(O)+M(V,W_H·∇;O).**
There is no thermal readout derivative of hidden transform (unlike full F transform). The physical commutator drift
 G_H=DF_H V−DV F_H = Q G_full +[Q,DV]F,
 G_full=DF V−DV F as previously derived. Mixed-index sharp terms cannot be dropped just because F_H hidden. Real fixed h no h→0 step.

## 2. Matching reversible mobility: coordinate term differs by actual gradient

For any smooth vector F_H (DF_H not necessarily symmetric) define reversible mobility tangent
 Q_H = (D/μ) div(μ S_H ∇).
Selfadjoint under actual passive μ; stationary score zero. Exact drift subtraction:
 Q_H−[L,A_H] =
  [D div S_H−S_H G−D ΔF_H+DF_H G−Hess U F_H]·∇
 = **∇(D div F_H−F_H·G)·∇**.
Reason div S_H=ΔF_H+∇div F_H and ∇(F_H·G)=DF_Hᵀ G+Hess U F_H. Define s_coord,H=−div_μ F_H=−div F_H+F_H·G/D. Gradient difference =−D∇s_coord,H, corresponding score −s_coord,H. Consequently
 **M(V,Q_H;O)=−L_{[V,A_H]}(O)+M(V,−D∇s_coord,H;O).**
This connects true physical hidden-only reversible mobility response to a scalar score and direct Lie commutator, no readout chain rule. It does not set either term to zero: actual mobility has stationary score zero but affects dynamics.

Combining the two identities for Q_H+N_H recovers exactly its drift, so cannot claim free cancellation of all hidden noise in original pure J drift decomposition. Correct use is to isolate measured-index finite-rank noise, hidden coordinate-gradient response, and actual physical mixed commutator. If independently bounding hidden mobility by actual safe high transport, this yields observable bound on s_coord,H without direct measured readout derivative; Q includes hidden zero and low triads if C is camera, so no universal safe high gap and no relative smallness. Could instead restrict F_H to safe spectral high projection (still unobserved) to invoke true passive high gap, but corresponding N_C now includes all remaining low index rows, not only camera. Both variants retain same true model. No new physical acquisitions, Gate D unchanged.
