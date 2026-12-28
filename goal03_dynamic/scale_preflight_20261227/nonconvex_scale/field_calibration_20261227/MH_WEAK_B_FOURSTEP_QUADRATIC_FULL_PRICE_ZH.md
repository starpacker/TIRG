# Four-step quadratic residual: complete actual upper envelope, not full sign

Use exact twin-neighbor identity and disjoint residual components as in MH_WEAK_B_FOURSTEP_QUADRATIC_COMMON_GATE_ZH.md. All computations are mathematical polynomial bounds and static quadrature, with original R3 h=.001 model; no physical acquisition, no changed thresholds or fitted trial.

## Complete partition

With r0=.045, conditional rejection rho=r−r0, and unadjusted mean m=x−hG, write exact residual e_a=P_a+T_a+rho H_a+rho N_a+rho U_tail_a+G_a, e_b=P_b+rho H_b+rho N_b+G_b:
- P = low-degree deterministic proposal residual plus r0 times low-degree U.
- T_a = h²r_p r_q − r0 h²N_pN_q (absolute polynomial tail upper; T_b absent).
- H = harmonic U, N = first nonlinear U, U_tail_a = −h²N_pN_q.
- G = actual OU-inverse gradient term with exact accepted gate derivative, including inner nonlinear mean.
Each 6×4 actual bilinear term of Q is included once. No off-diagonal terms assigned to zero. For each partial grouped certificate we keep the earlier full generic price if not improved. True Markov contractions and stationary accepted-edge measures used throughout.

## Notable refinements after common-gate report

- NN gate mean: decompose physical N=(Σs/2)x+W3 under ν. W3×W3 actual generic bound .313623µ combined; linear-linear orbit .001624µ, linear×raw-N orbit .008186µ. Since linear×W3 = linear×rawN−2LL, complete NN ≤.326679µ rather than .858793µ. J-only .210042µ.
- Both P×rhoN mixed orientations: P0×N exact orbit .018811µ combined; nonlinear P_N=(r0−1)U_N+E, where E coefficient ratio ≤.0007/min(d0) times U_N. Signed Wick-linear part .032145µ, W3×W3 generic .627245µ, coefficient difference .000647µ. Total **.678847µ** combined / .447914µ J; previous 1.23106µ combined.
- Harmonic OU derivative × harmonic rho U, exact same conditional gate and independent inner/outer noises shared scalar, full orbit. Price **.093413µ** combined; inner actual cubic shift and quartic/N² remainder separate. Harmonic OU × rho Nlinear .013161µ; harmonic OU² .001416µ; harmonic OU × P0 .018358µ (but its complementary generic split was no cheaper than previous G/P price, so that grouped refinement is not selected).
- Actual nonlinear N² log-gradient per-mode coefficientwise positive Wick domination by −h/24 Π(y⁵) (absolute), rather than global vector bound. All reference polynomial coefficients nonnegative in absolute; applying exact source/noise contractions and actual finite mean shift gives per-mode G nonlinear remainder max L2 ~1.014e−4 (a),8.052e−5 (b), L4 .000366/.000190; inner harmonic shift separate ≤1.722e−6 L2 (a),1.174e−6 (b). These dominate actual conditional Jensen norms for the remaining gate-gradient terms. Exact log-gradient scalar formula fixture checked independently.

## Full prior and V2 actual upper price

The first complete source split with signed common gate and guarded refined G moments gives
  |Q_J| ≤ 4.062741 micro,
  |Q_(J+[H,K])| ≤ 6.159901 micro.
See QUADRATIC_FULL_PRICE.json.

V2 includes full P×N refinement and harmonic OU² / harmonic OU×Nlinear signed refinements plus every complementary component; no missing term:
  |Q_J| ≤ 3.492388 micro,
  |Q_(J+[H,K])| ≤ 5.317578 micro.
See QUADRATIC_FULL_PRICE_V2.json. The signed Q mathematical QMC values remain around 1e−11; these upper prices are conservative analytical fees, not estimates of actual error.

The remaining bottleneck is nonharmonic OU × rho H (combined 1.614372 micro under V2), then nonlinear bulk×N .678847, aggregate G×P .715343, G×N .695324. No unconditional full four-step sign, no original KL or critical-scaling gate passing is inferred.

Reproducibility: all source and small JSON outputs in manifest; large intermediate sparse maps generated in RAM only, not needed as disk artifacts. Source input frozen trial 8351 and MH_LOCAL5_MODES.txt in preceding manifest. Most scripts run with OPENBLAS_NUM_THREADS=1. C++ degree5 sparse maps use exact ordered Fourier sums and conservative 1e−8 accumulated absolute mass guard, IEEE long double check and call-count limit. True mean shift uses directed tensor contraction bounds (50 digit interval arithmetic).
