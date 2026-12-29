# Original actual B static p_B>0 at finite R3–6: recovery and independent exact replay

No physical simulation. Prior actual theorem already archived at tirg_static_drift_draft/nonconvex_scale/field_calibration_20261227/ACTUAL_B_PARITY_SECTORS_NONZERO_ZH.md §1, with true tail principle in fn_history_tail_b_projection/ACTUAL_TAIL_B_PROJECTED_CURRENT_ZH.md. We recovered same exact script and ran it in a separate directory; regenerated JSON byte-identical (cmp success). This is not a new scientific result but independent re-verification and clear connection to user's original p_B. Script copied unchanged, exact symbolic cosine-block algebra.

## Audit

At B with a=(1,0,0),b=(1,1,0),c=(2,1,0)=a+b, equivalent to current e,b,c by cubic xy swap, visible pure c cosine ray E_c satisfies G(E_c)=u E_c/4 for R3–6 since 3c not retained. Unique quartic hidden minimizer at ray has hidden zero. H=D²U4, χ3 cubic homogeneous transport G·∇χ3=B2·G. Differentiating once and twice at ray with α=u/4 gives (H+2αI)d=H B2+α DB2^T e_c and Sylvester H C+C H+α C=RHS. See prior proof. Since e_c and a,b chosen cosines, spatial inversion symmetry splits sine/cos Hess; graph tangents J_a,J_b cosine only. H couples only shifts ±2c, so finite exact blocks used. d supported zero/2c block; script asserts all off-block B/DB terms vanish and G pure ray exact on every retained cosine basis; sine automatic by inversion. This zero/2c block is entirely hidden (does not include a,b,c). Hidden projection second derivative y_ab=−H_hh^-1 D²G_H(J_a,J_b), with D²G=u P E_c J_a J_b. Effective visible Hessian of χ3∘quartic minimizer graph is
 J_a^T C J_b+d_h·y_ab = J_a^T C J_b−z0·D²G_H(J_a,J_b), z0=H_hh^-1 d_h.
The recovered script includes both terms with this exact minus sign, not simply ambient Hessian.

Independent regenerated exact values:
 R3 27√2/10; R4 −2151√2/70; R5 −981√2/20; R6 6093√2/68 (unit g, u cancels).
 All nonzero. Exact original cutoff, no Gaussian substitution.

## Consequence for original full observed drive label

For original zero-field physical sign partners ±g related by global field inversion, the visible quartic minimizer map is odd, U4 even and χ3 odd. True prior tail gives log ρ_{+,B}(t e)−log ρ_{-,B}(t e)=2t³χ3(x*(e))+O_R(t²) (even lower terms may cancel further; not needed). Effective Hessian nonzero guarantees some e with χ3(x*)≠0. Thus actual B stationary marginals differ strictly. Nonzero physical g scales χ3; r,H are lower-order and do not enter this cubic transport (use original H=0 for parity partners). The same conclusion holds for original normalized e=(0,1),b=(1,1),c=(1,2) by cubic swap. Original independent detector Gaussian with invertible gains has nonzero Fourier multiplier, hence distinct noisy one-frame marginal laws. In full four-label movie mixture, randomizing playback leaves each sign's single-frame stationary marginal unchanged. Therefore E[s|Y_B] nonzero, with p_B>0 by conditional tower over that frame, **for any actual h including frozen .004**. This is true finite-R qualitative positivity, not a uniform finite-power lower, not conditional Jp dominance. The nonzero tail direction can be rare with constants depending R. For R≥7 pure c ray fails because 3c enters; no extrapolation.

Verified files:
 physical_B_static_parity_tail.py SHA d28b08db1f8fa8969f320a8ec62e60ad8c52e829a2fa822765f2458264eb8498
 PHYSICAL_B_STATIC_PARITY_TAIL.json SHA 040091cfac7774c41af0480ae39ba757cb70d449e9ab79aad8de6efaf9f69843
 REPLAY.log SHA 097534c973f162ca103d8ec3f21b60a8ada2e091340afc906101697655bb2884

Gate D unchanged, no data.
