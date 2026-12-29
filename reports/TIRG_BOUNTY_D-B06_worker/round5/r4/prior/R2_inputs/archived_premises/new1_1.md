# Actual static marginal current: hidden Hodge divergence cancels, dynamic filter memory remains

This pays a particular static low-gradient component in the reached low-history KL criterion; it uses the true M1 stationary marginal, not a passive surrogate. It also separates the real non-Markov debts. No detector or physics changes.

## 1. Exact static/dynamic split

Let Z be the selected original pre-whitened low Fourier real coordinates, U all omitted modes, rho(Z,U) true stationary density, rho_L its marginal, and mu_z true stationary conditional hidden law. Write b=s+v with s=grad log rho and v true stationary solenoidal current. Then

bar b_L^+(z)=E_mu[b_L|Z=z]=grad_z log rho_L(z)+bar v_L(z),
bar b_L^-(z)=E_mu[b_L^*|Z=z]=grad_z log rho_L(z)-bar v_L(z),
div_z(rho_L bar v_L)=0.

The score identity follows by integrating derivation of rho over U; the current divergence follows by integrating the full stationary continuity equation over U. Finite-box localization and the actual confining tails justify the identities in distribution/weak form. All true static conditional renormalizations of conservative force are contained in the same marginal score on both arms; the marginal need not be a known Hamiltonian and Z need not be Markov.

For the actual causal filters of REPORT.md, let m_+=beta_+-bar b_L^+(Z), m_-=beta_--bar b_L^-(Z) on the *same mathematical low history*. Then exactly

d=2 bar v_L(Z)+m_+-m_-,
m_+=(pi_+-mu_z) b_L, m_-=(pi_--mu_z)b_L^*.

Every instantaneous static conditional mean (not just the low-only known drift) cancels in the memory differences. In particular the expectation under the true mu_z of the high cubic or pair forcing may be subtracted inside both filter deviations, even if it represents a large mass renormalization. This is not permission to replace the actual filters by mu_z, since their signed difference is the real remaining dynamic effect.

## 2. Projecting a full Hodge current keeps only low-low rows

Take any smooth antisymmetric full-state two-form N with v=delta_rho N+r, delta_rho N_i= -rho^-1 sum_j partial_j(rho N_{ji}). Exact static marginalization yields

bar v_L=delta_{rho_L} bar N_LL+bar r_L,
bar N_LL(z)=E_mu[N restricted to the two selected low real legs |Z=z],
bar r_L=E_mu[r_L|Z=z].

All high-index divergences drop by integration over U; this is a weak identity for compactly supported low tests using full stationary integration by parts, with cutoff then limit for polynomial N. No term involving an unobserved high derivative remains in this *stationary projected current*. N may depend on all latent variables; the derivative of bar N_LL includes the true conditional-state score automatically. Neither N nor its mean needs to be the true full current primitive: the residual bar r is retained exactly.

Apply the existing explicit R3/critical Hodge trial M full Fourier matrix N=chi_cut M[phi] with a smooth actual full radial cutoff supported |X|²<=C R (equal to M on an inner region). Its selected finite low rows and columns obey ||M_LL||_op<=C_L |g_R|sqrt(Zfull)<=C_L' there, since g_R²=.0012/R. Thus bar N_LL has uniform operator bound by conditional Jensen. The unselected/high-tail trial piece is part of the exact residual r=v-delta_rho N; not set to zero. This does not rely on a sharp projection L4 estimate or identify R with xi.

## 3. Actual conditional low marginal Fisher score

Let Q_y be the true forward physical path conditioned on the original full noisy movie; eta_t(z) its selected low marginal, sigma_t(z,u) its full time marginal. Write s_eta=grad_z log(eta_t/rho_L). Conditional expectation of the full relative score gives the exact identity

s_eta(z)=E_{sigma_t}[ (grad_z log(sigma_t/rho)) |Z=z]
          + E_{sigma_t}[grad_z log rho|Z=z]
          - E_mu[grad_z log rho|Z=z].

Thus **marginal relative Fisher is not automatically bounded by full relative Fisher** when the reference rho has coupled low/high coordinates. The second difference is an actual posterior-vs-stationary conditional force difference. This is a real missing term; the frequently used inequality under a product reference is invalid here. To avoid accidental approximation, define directly
F_low(y)=int E_eta |s_eta|²dt.
A sufficient estimate F_low(y)≤C(1+S_+(y)) up to subpower factors would follow if the signed conditional score correction in the displayed identity is paid, but is NOT inferred from the full true bridge Fisher bound alone. Alternatively prove F_low from the true low Markov proxy only after paying its memory discrepancy. This identifies the precise additional condition for static Hodge payment.

For any actual gradient test k_t(z)=grad_z G_t(z), integration by parts now yields
E_eta[(delta_{rho_L} bar N_LL) dot k_t] =
E_eta[s_eta^T bar N_LL k_t].
Hence |<delta_{rho_L}bar N_LL,k>_y|<=||bar N_LL||∞ sqrt(F_low(y)) ||k||_y, no detector gain factor, with actual residual <bar r,k> separately.

## 4. Exact residual for the reached non-Markov innovation

In REACHED_LOW_BRIDGE.md the actual reverse readout innovation z_eps is a history-dependent predictable vector, not an instantaneous gradient. For each y,t let k_eta(t,Z_t)=E_{Q_y}[z_eps(t,low history)|Z_t]. Orthogonally project k_eta in L²(eta_t) onto closure of state gradients, k_eta=k_grad+k_sol. The static current pairing only sees k_eta, since bar v is a function of current Z_t. Exactly

<d,z_eps>_y = 2<delta_{rho_L}bar N_LL,k_grad>_y
              +2<delta_{rho_L}bar N_LL,k_sol>_y
              +2<bar r_L,k_eta>_y
              +<m_+-m_-,z_eps>_y.

The first part has the conditional static Hodge payment above once F_low is bounded. Gradient projection cannot increase norm. The other three are real debts: non-gradient reached innovation, actual projected current residual, and signed true causal memory difference. In particular the solenoidal projection is with respect to eta, not rho_L, and the trial divergence is not orthogonal to it; do not discard that term. This is an exact low-dimensional Hodge split, not a claim that all memory is small.

## Why useful

M1 actual selected low rows are explicitly small in the true stationary marginal, while all high-index divergence contributions cancel in static projection. The genuine work is now dynamic: price matched actual opposite filters and a true conditional score correction/non-gradient reached readout, not static mean forces or arbitrary full high modes. If Agent3/B01/B02 results supply the relevant low-history covariance, use them only with matched true history and original mark. No new data; Gate D remains OPEN.

