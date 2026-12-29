# Improve B05 low-path route: price only the signed true reached low-history direction

The preceding J_low criterion prices all projected low-path direction drift. That may be too strong, since the original five-frame camera discards most continuous low-path information. Here we transfer the exact full-state conditional-bridge comparison to the *actual non-Markov low process*, retaining its causal-filter mismatch and the negative bridge correction. This avoids the full low-path Q_low cost and all detector-whitening prefactors. No physical sampling or added observations.

## Actual conditional low bridge

Use the same true low path Z and causal drifts beta_+, beta_- from REPORT.md. On each finite interval the two stationary low laws have the same initial marginal and are equivalent to Brownian with that marginal, via actual full-law absolute continuity and projection. This gives the low natural filtration the martingale representation of the reference Brownian filtration with initial coordinate; equivalent changes of measure preserve this representation. Define on the same low history d=beta_+−beta_-.

For a fixed original movie y, f(Z)=∏_j exp(-|y_j-D_C Z_{t_j}|²/2) in (0,1], S_+=-log E_+ f. The true forward conditional *low* path Q_y has density e^{S_+} f with respect to P_+^{low}. Let M_t^+=E_+[e^{S_+} f | low history], and define u(t,Z) by dM_t^+=sqrt(2) M_t^+ u·dI^+ (continuous positive martingale; time zero contains the actual low initial state). Itô entropy gives

S_+=D(Q_{y,0}||rho_L)+E_{Q_y}[-log f]+||u||_y²,

where ||·||_y²=E_{Q_y}∫_0^T |·|²dt. In particular ||u||_y²<=S_+. This reasoning does not require Z Markov or identify u with a gradient of instantaneous low state; it is the actual predictable readout innovation of the whole low history.

For the reverse low law define f^eps as product of eps+(1-eps) per-frame factors and M_t^{-,eps}=E_-[e^{S_-^eps}f^eps|low history]. Its stochastic log coefficient z_eps, dM^{-,eps}=sqrt(2) M z_eps·dI^-, is evaluated on the same low history. Actual finite-box equivalent laws and regularized bounded positive likelihood allow localization; the identities below may be obtained via stopped energy and then limit wherever the indicated pairing norms are finite. If no finite comparison bound is supplied, the sufficient inequality is interpreted as vacuous.

Under Q_y, dI^- = dI^{Q_y}+(d/sqrt(2)+sqrt(2)u)dt. Tracking log M^{-,eps} gives the exact signed relation

S_-^eps-S_+ = <d,z_eps>_y-||z_eps-u||_y²
 -D(Q_{y,0}||Q_{y,0}^{-,eps}) + E_{Q_y} log(f/f^eps).       (3)

Initial comparison is between actual forward and reverse low initial conditioned marginals, not full hidden states. Derivation: the expected log martingale increment under Q_y is <d,z_eps>+2<u,z_eps>-||z_eps||²; terminal log density equals S_-^eps+log f^eps, and initial expected log is D(Q_{y,0}||rho_L)-D(Q_{y,0}||Q_{y,0}^{-,eps}). Subtract the forward entropy identity. Both last terms nonpositive. All signed causal drift differences included before pairing.

An equivalent derivation with no regularization when integrable uses
L_y=E_{Q_y} L_low-D(Q_y||Q_y^-),
and the conditional-path divergence equals initial divergence plus E∫|d/2+u-z|². The negative square in (3) is exactly the cancellation of the path information which the original camera cannot see. It cannot be deleted in a lower-bound argument.

## Reached direction bound and original KL tail

Define

ell_y(d)=liminf_{eps downarrow0} [<d,z_eps>_{y,+}/||z_eps||_y],

with zero quotient when denominator zero. Completing the square using ||u||_y<=sqrt(S_+) gives from (3)

L_y<=sqrt(S_+) ell_y + ell_y²/4.                            (4)

For each regularized coefficient, if s=||z||, r=||u||, max_s(ell s-(s-r)²)=ell r+ell²/4. Take the subsequence for the liminf; S_-^eps→S_- by bounded monotone convergence. This is a sufficient estimate, not necessary, since an actual negative square could be substantial. The d vector is *unwhitened* low physical drift mismatch; all detector whitening resides inside the actual reached readout martingale z.

With true original w, H=E_p w², J_reached=E_p[w² ell_y(d)²], use the finite-dimensional original Gaussian density bound E_p[w² S_+]≤C_d H[1+log((1+E|Y|²)/H)] (same elementary entropy-tail bound proved in Agent3 bridge). The original pair reversal then gives

2H<=I<=2H+sqrt(C_d H B_H J_reached)+J_reached/4, B_H=1+log((1+E|Y|²)/H).

If E|Y|² grows at most polynomially and H has independent finite-power lower, it suffices to prove J_reached<=H xi^{o(1)}. No requirement that the stronger low-path entropy Q_low have this size. Taking ell_y<=||d||_y recovers the cruder path energy criterion, but the point here is preserving the actual *reached* signed pairing.

## Actual M1 meaning

Insert exact d=(pi_+-pi_-)R_L +2 pi_- v_L, with R_L containing only the true hidden low-high cubic and active products after all low-known drift terms cancel. This is the true pair of causal filters along the same low history. The required sum to estimate is

E_{Q_y}∫ [(pi_+-pi_-)R_L +2 pi_- v_L]· z_eps dt.

Neither beta_- nor z_eps can be substituted with a forward filter or conditioned on an artificially observed extra hidden variable. B01/B02 conditional centered and mean-direction gain results can feed this expression only when their marks, conditioning and propagation correspond to this actual low causal history. B03 actual noisy cut tools should be used for the y-weighted pairing; actual physical J² competition remains distinct. This is an alternative to Agent3 full Hodge current/closure-phase route, not a quantity to sum with it. It provides a true low-dimensional reached pairing criterion without pointwise detector phase or total latent current moment. Still OPEN for actual critical conditional bounds, no Gate D pass, no acquisitions.
