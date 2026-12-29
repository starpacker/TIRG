# Actual reached fixed-charge signed gain: exact common-camera parity selection and centering away low-known high forcing

Original M1 true same-sign stationary full low-history filter, R≥4, original fixed h=.004. No data or added detector. Builds on root actual joint/weighted gain returns and actual low-power quartic cancellation. Uses fn_field ACTUAL_ADAPTED_PAIR_TENSOR_FILTER_BSDE_ZH.md for the raw pair-tensor PSD damping and adaptation warning; not claiming to price that prior BSDE. New results here are parity selection, conditional mean-centered forcing cancellation, and precise output restoration.

## 1. Exact source parity including a real measured low-history mark
Let symmetry ℛ=−τ_{π x} act on full field, where translation has phase χ_p=(-1)^{p_x}; this maps actual σ to −σ, fixes common b,c and flips original B third mode e=c−b. Low/high shell split commutes with ℛ and actual low histories map bijectively onto sign partner histories. For any fixed real Fourier charge q, h_q=∫e_q H², l_q=∫e_q L² transform by χ_q; X_q transforms −χ_q, so f_σ=h−l+(2θ/(σg))X_q transforms by χ_q as well. Root R'_σ=Lf_σ+κθh−low-known transforms by χ_q (any arbitrary low-known difference drops in covariance). Actual gradient Γ(f,F), conditional gains, and reached F_s=P_s g0 inherit symmetry exactly: if sign-specific real g0 satisfies g0,−(ℛX)=η_g g0,+(X), then G_f maps χ_q ℛ_L G_f, G_s maps η_g ℛ_L G_s. Orthogonal ℛ_L factors cancel in the gain inner product.

If an actual low-history mark w qualifies for weighted root kernel and w_−(ℛ lowhistory)=η_w w_+(lowhistory), then C_{w,−}(s)=χ_q η_g η_w C_{w,+}(s); all weighted source terms (including mark drift/innovation) have same parity since the true low innovation transforms by ℛ_L. This is a statement about the actual conditional history law, not identifying its sign posterior with original B observed mark. A detector-smoothed single-frame measured sign mark retains its reflection parity because original Gaussian detector equivariant; ordinary time label is parity even, sign×time label is parity odd.

Hence for q=e=c−b or k=b+c, χ_q=+1. For unweighted common-only invariant g0, drive-marked difference (C_+−C_-)/2 is exactly zero at each s including original .004. On full B, drive-marked term requires parity-odd third-leg test. For w odd, these selection sectors swap. More generally σ^n prefactor swaps parity for odd n. Thus this is true source selection, not a claim that unmarked even source or actual product including σg vanishes. Does not supply amplitude pJ on surviving parity sector.

## 2. Source-specific L³H support and exact low-known high forcing center cancellation
In root R' bulk term the problematic linear high contribution is +(2u/3)∫eL³H. Given true full low past, a_L=P_H(eL³) is known:
    Covπ(F_s,∫eL³H)=a_Lᵀ Covπ(H,F_s).
If high shell inner radius ρ_H, every contributing L³H monomial has some low leg |p|≥(ρ_H−|q|)/3. Proof triangle inequality on output p1+p2+p3±q in H. Thus three fixed infrared camera legs alone never form this actual high source at large R. But containing a middle mode is not by itself a true conditional norm or mixing estimate. Full cubic low forcing b_H(L,0) is low-history known (−u/6 P_H L³ plus actual low-only active force). This suggests centering the tensor rather than retaining raw H in the high observable.

Write m=π_t H, z=H−m, ̄F=π_t F_s, dF=F_s−̄F. Define true conditional D_t(s)=π_t(z dF) and K_t(s)=π_t(zzᵀ dF). Then exact **output restoration**
    Covπ(h_q,F_s)=Tr(M_q K_t(s))+2 mᵀ M_q D_t(s).
No extra subtraction of πzzᵀ needed since π dF=0. The second term is essential; deleting it would silently change physical h_q.

General true filter third central moment identity for arbitrary smooth scalar state functions f_i,f_j,f_k: let δ_i=f_i−π f_i, G_i=Covπ(f_i,b_L)+2π∇_L f_i, H_jk=G_{f_jf_k}−π f_j G_k−π f_k G_j. Conditional drift of π δ_iδ_jδ_k equals
    Σ_cyclic π[(L f_i−π L f_i) δ_jδ_k]
     +2 Σ_cyclic π[δ_i Γ(f_j,f_k)]
     −(1/2) Σ_cyclic G_i·H_jk.
Proof expand raw third moment −Σ π f_i π(f_j f_k)+2∏π f_i, use conditional product Ito with normalized innovation dI and gains G/√2; terms involving μ_i G_j·G_k cancel exactly. Its martingale gain is obtained by same expansion. Finite-R localization polynomial H and true reached smooth bounded F justified as prior filter polarization. Time-dependent s(t)=τ−t removes L F_s contribution through ∂_tF_{s(t)}=−L F_{s(t)}.

Now apply to H_i,H_j,F_s. Constant Γ(H_i,H_j) contributes zero since π dF=0. Other diffusion terms are 2π[z_i ∂_{H_j} F_s+z_j ∂_{H_i}F_s]. The high generator contributes
    π[(b_{H,i}−πb_{H,i}) z_j dF + z_i(b_{H,j}−πb_{H,j}) dF].
Thus **every low-known high forcing b_H(L,0), including pure L³H counterpart, disappears exactly**; not bounded by a raw conditional force norm. Write actual b_H=−A_L H+b_H(L,0)+N_H, with A_L=K_H+r+(u/2)P_H M_{L²}P_H, known matrix and positive ≥cR² on actual safe split. Then the above term is −A_L K−K A_L +π[(δN) zᵀ dF+z(δN)ᵀ dF], retaining all nonlinear residuals. Same cancellation in equation for D:
    drift of D_t(τ−t)=−A_L D+π[(N_H−πN_H)dF]+2π∇_H F_s−½ G_H G_F,
with G_H matrix of conditional high–low drift covariance (since ∇_L H=0). Both equations exact and contain no b_H(L,0).

For K, gain terms are −½ times G_H,i·H_{H_j,F}+G_H,j·H_{H_i,F}+G_F·H_{H_i,H_j}; conditional H_{H_i,F}=Covπ(z_i dF,b_L)+2π[z_i∇_L F], H_{H_i,H_j}=Covπ(z_i z_j,b_L). Thus actual aligned low-known forcing has been removed only by transferring physical output to mean-centering correction and true third innovations. Full tensor adapted-dual future dependence remains exactly prior fn_field warning; cannot delete martingale correction merely because A_L contracts.

## 3. Actual weighted restoration bound and remaining power debt
Let actual mark |w|≤1,Ew²≤p² (the root valid measured mark construction, not arbitrary low-history sign posterior). Let actual reached test g0 bounded and E g0²≤J² (if a genuinely measured normalized directional prediction). True contraction gives E Varπ(F_s)≤J² for each s. Since ||m||²≤π Z and E||z||²|π≤π Z,
    |mᵀ M_q D|≤||M_q||op (π Z) sqrt(Varπ F_s).
By actual radial tail, πZ≤C0R except exp-small low-history probability: πZ≤(C0/2)R+π[Z1_{Z>(C0/2)R}], and Markov on the latter; choose C0 large. On good region, E|w|sqrt(Varπ F_s)≤pJ by Cauchy, not independence. On exceptional set use bounded test, true E(πZ)²≤E Z²=O(R²) and exponential bad probability. Therefore
    **|E[2 w mᵀ M_q D_t(s)]|≤C R p J+C||g0||∞ R e^(-cR³).**
This pays actual p and J jointly but with an R factor, no positive R suppression. Need actual sharper mean/linear covariance in this direction (or cancellation with K and other source) before it establishes required physical relative bound. Removal of direct L³H in centered equation alone is not removal in original signed output. Likewise PSD damping of centered tensor is not proof of adapted source/gain control. No actual sampling; full Gate D open.
