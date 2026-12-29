# Actual fixed-frame weak Jp criterion as a generalized Gram quotient (two independent physical static sources)

Original interacting finite-R passive reference, original complete A/B movie detectors, all five frames h=.004 (no changes). Physical tangent V=v_λ Vλ+v_J VJ with Vλ conservative and VJ the independently defined actual active direction. This reformulates the full weak signed response into a small, basis-aware set of actual functions and gives a noncircular uniform criterion. It is NOT a finite-drive critical proof.

Use genuine centered passive scores s_λ,s_J (L0 s_i=divμ V_i), j_J=VJ−∇s_J solenoidal, j_λ=0. Define the first even stationary path scores S_e^i of each physical direction exactly as in tirg_actual_weak_movie_path_label_interaction (s_i(X0)+1/√2∫∇s_i·dB); pure J odd direction score S_o^J=1/√2∫j_J·dB. Actual endpoint score q_i solves L0 q_i=j_J·∇s_i, time-odd Q_o^i=(q_i(X0)−q_i(X_T))/2. The true weak second time-odd whole path source for a static direction i paired with pure J is M_i=S_e^i S_o^J+Q_o^i; exact martingale bracket cancellation already proved. All original detector noise is integrated by actual conditional expectation, no independent fake films.

On true passive full B movie define
  u_i(Y_B)=E_0[S_e^i|Y_B],    w(Y_B)=E_0[S_o^J|Y_B].
On true passive full A movie define
  k_i(Y_A)=E_0[M_i|Y_A].
A is internal parity-even, so fixed sign and sign mixture have the same original A law. Define actual finite matrices and dynamic scalar
  G_{ij}=E_{0,B}[u_i u_j],
  C_{ij}=E_{0,A}[k_i k_j],
  D=E_{0,B} w².
Every expectation is on the correct original noisy movie (not latent conditioning, not field coordinates at a single time). In particular k_i includes genuine stationary q endpoint and conditional product; the latter cannot be replaced by u_i w. These are fixed-gap objects from the physical weak path, not large-ray or instantaneous-current proxies.

## 1. Exact leading weak response and quotient

Consider physical perturbation amplitude a times v=(v_λ,v_J), with both physical coefficients held fixed as a→0. Coefficient-level identities from the actual centered label expansion:
  measured U_B=a(v_λ u_λ+v_J u_J)+o(a);
  measured direction W_B=a v_J w+o(a);
  original A direction posterior=a² v_J(v_λ k_λ+v_J k_J)+o(a²).
For fixed finite R where the required movie DQM/second-order density differentiability in the relevant L² holds (or read simply as squared leading coefficient norms):
  p_B²/a² → v^T G v,
  H_B/a² → v_J² D,
  H_A/a⁴ → v_J² v^T C v.
Here H_B is fixed sign direction posterior variance; leading sign×direction mark has the same first coefficient. For v_J ≠0, D>0 and v^TGv>0, the leading operational product comparison is exactly
  **R_weak(v)=(v^T C v)/(D v^T G v).**
This includes both cross λJ and pure J² in actual measured normalization. A finite-R nonzero pure J² far-ray current does not supply C_JJ at frozen h; a nonzero single-frame score supplies only a lower direction of G. No R-uniform remainder is asserted.

If G positive definite (actual static B rank proof implies its weak whole-film Gram is at least that single-frame Gram: E[S_e|prior one frame] is the corresponding stationary score projection, e.g. initial frame s_i(X0); exact tower under passive path), then simultaneous weak upper control for all source combinations is precisely
  **λ_max(G^-1/2 C G^-1/2)/D.**
A uniform lower for all would use λ_min; for the true independently chosen v_R use only its Rayleigh quotient (no need require uniform lower on a direction irrelevant to the physical path). At R3,R4 the independent true static score rank gives G≻0. D at frozen h is still an actual spectral assertion, not assured by small-gap nonzero projected current. C contains no pure λ² *amplitude response* unless paired with current J; its λλ Gram is the squared mixed-response coefficient when J is present.

## 2. Static operator identification without tuning to direction result

A nonsingular change of static physical basis v→M v conjugates both G,C by the same congruence, so the generalized eigenvalues are invariant; individual raw coefficients are not. The dynamic direction is fixed separately by actual j_J. For the static-only quotient α=G_Jλ/G_λλ (or using the independent single-frame Gram, or nuisance Schur quotient), the residual k_⊥=k_J−α k_λ is compared against u_⊥=u_J−αu_λ, using α determined by static observations/physical normalization, never arrow. A physical λ/J matching may have only one source path v_R, but this gives a sharp transparent check for the residual J² channel rather than dropping it.

To infer the desired critical product dominance at weak scale one needs (i) actual p_B,J_B finite-power normalization along independently matched ξ; (ii) actual R_weak(v_R) between ξ^{-o(1)} and ξ^{o(1)}; (iii) true finite-gap score matrices / their signed conditional covariance tails. Uniform generalized upper is sufficient, not necessary. To infer fixed-drive Gate D, additionally control true higher-order response/nonperturbative whole-movie C_o+D_o and normalization at the fixed physical amplitudes; weak limit and large R cannot be exchanged for free. Pure J static nonzero and pure J² current nonzero in R3–R6 are scientifically useful but not asymptotic.

No physical parameter selection, new simulation or detector change; no acceptance threshold changed. Gate D remains open.
