# Balance the direction test over a true time-even observed static statistic

This is an alternative to proving all slow components of the *unweighted* direction witness source small. It changes only the mathematical postprocessing used to detect direction from the original continuous records, not the camera, dynamics, physical frame times, number of frames, or the KL/H defining Gate D. The actual conditional strength and hidden source still need physical proof.

Let w=(p-q)/(p+q), mixture M=(P+Q)/2 on one original block, H=E_M w²>0. Choose an actual original-film time-even statistic S=S(RY) (for example a frozen midpoint amplitude statistic, or another verified physical slow-observable statistic). Let h_S=E_M[w²|S]. Both arms have the same distribution of S; conditional on S under M, w is odd under time reversal. For any nonnegative measurable k(S) such that E_M[k² h_S]<infinity, the odd witness f(Y)=k(S) w(Y) satisfies

E_+ f = m = E_M[k h_S], E_- f=-m, E_+ f²=E_- f²=V=E_M[k² h_S].

Conditional forward mean given S is k(S)h_S. Choose k=H/h_S on h_S>0 when h_S>0 M-a.s. and E[1/h_S] finite. Then m=H, V=H² E[1/h_S]. Hence if the harmonic moment H E[1/h_S] is subpower, V<=H xi^{o(1)}, with exact constant conditional mean H across all observed static strata. This need not follow from E h_S=H by Jensen; rare strata with h_S near zero are a genuine obstruction. The criterion uses a physical original observed S, not hidden full state or independent restart.

For robust bounded weights use k=H/max(h_S,epsilon H), 0<epsilon<=1. Then
k h_S=H min(1,h_S/(epsilon H)),
m≥H Pr_M(h_S≥epsilon H), V≤H/epsilon, and
Var_M(k h_S)≤H² Pr_M(h_S<epsilon H).
No new acquisition or selection of camera/protocol; existence of such a useful S may be analyzed from existing exact laws/archivel. A practical estimated k must be separately calibrated with frozen training/verification to preserve mean, variance, and no confirmation use.

## Actual common source and detection bound

For this square-integrable odd test, define a_f=E_+[f-m|Z0], b_f=E_+[f-m|ZT] and c_f=a_f+b_f. Under reversal c_−=-c_f and the symmetric block operator K is unchanged. Exactly the same forward/backward block martingale proof, now with variance<=V, gives for either physical orientation

Var(Σ_{i=1}^n f_i)^(1/2) <= (sqrt(n)+1) sqrt(V)+(3/2) sqrt(n) B_n(c_f).

The sign test errors each are bounded by [(1+n^-1/2)sqrt(V)+(3/2) B_n(c_f)]²/(n m²). If m=H xi^{o(1)} with a subpower lower, V≤H xi^{o(1)} and B_n(c_f)²≤H xi^{o(1)}, it provides an actual continuous detection upper cost H^-1 xi^{o(1)}. If using the crude spectral mass bound n||Pi_delta c_f||², slow coherent mass must be small enough *relative to m*, not merely same power; see SLOW_NEUTRAL_OVERLAP.md.

## Exact observed slow-source cancellation

For a centered physical slow state test v, write F=v(Z0)+v(ZT), Fbar=E_M[F|Y]. Time symmetry yields exactly

<c_f,v>=E_M[k(S)w² Fbar]+E_M[k(S) w Cov_M(sigma,F|Y)].

Decompose Fbar=E_M[Fbar|S]+e, with E[e|S]=0 and E Fbar=0. Under exact balancing k=H/h_S the first piece is
E_M[k h_S E(Fbar|S)]=H E Fbar=0.
The remaining observed piece is E[k w² e] = E[k (w²-h_S) e]. In particular it is exactly zero if this slow test's true observed boundary prediction is S-measurable. For clipped balancing the uncanceled first part is at most H sqrt(Pr(h_S<epsilon H)) ||E[Fbar|S]||₂ by centered Cauchy. The second, hidden posterior overlap remains, and is bounded by sqrt(V) ||Cov_M(sigma,F|Y)||₂. No operation on observed S can delete it without a genuine physical covariance proof.

Thus if the slow neutral state functions relevant to time-arrow clustering are already predictable from a small observed static statistic, one can remove their **observed** coherent contribution without paying any static global critical slow-mode inverse. True hidden residuals and unobserved energy modes still matter, and harmonic-model condition is independent. A counterexample is a slowly switching hidden macrostate with h_S very small/zero in one class: balancing cannot magically create direction information there, and continuous record detection may be limited by visits to informative states. This illustrates why the physical critical question cannot be answered solely by five-frame H.

This is a prospective mathematically admissible diagnostic for the same actual observed movies. It does not prove an actual useful S or harmonic lower bound for original M1, does not redefine I_C or H_C, and cannot change the frozen calibration/confirmation protocol. Gate D remains open.
