# Exact true passive obstruction: arbitrary bounded-L4 low background can force O(1) thin-shell energy

Physical normalized real Galerkin ψ=X/√R, V=R³, ũ>0 fixed, K′=K/R², a_H=K′+r̃ safe with c≤a_H≤C. Original Fourier sharp ball R. Analytic split outer shell H={R−1/2<|p|≤R}, density n=N_H/V→0 (lattice unit-width shell O(R²)). Low complement full. This is true original passive conditional Gibbs, mathematical background test rather than a sampled or modified device. Earlier slow-background high-energy O(n) bound crucially required P_H x³=0; this exhibits why it cannot be applied to arbitrary reached low conditional backgrounds, even uniformly bounded L4.

## 1. Exact resonant conditional minimizer

Take integer sequence R=3m, k=(m,0,0) retained low. Choose deterministic low background x=A cos(k·r), A>0 fixed, ||x||₄=O(1), actually ||x||∞=A. The third harmonic 3k=(R,0,0) lies in H, while 2k is low and 4k outside cutoff. In high conditional potential U_x(y), restrict to y=B cos(3k·r). The full conditional derivative in H is a_{3k} B cos3k + (ũ/6)P_H(x+y)³.
Because products only produce integer harmonics of k and the sole retained high harmonic among them is 3k, this gradient is exactly in one cosine direction:
 P_H(x+y)³=[A³/4+(3/2)A²B+(3/4)B³] cos3k.
(no harmonic 3k in AB² term, by cos²3θ=½(1+cos6θ)).
Thus the scalar condition
 **a_{3k}B+(ũ/6)[A³/4+(3/2)A² B+(3/4)B³]=0**
has unique B<0, since derivative a_{3k}+ũ A²/4+3ũ B²/8>0. Full high conditional U is strongly convex a_H≥c, so this is exact unique all-high minimizer, not an ansatz; other high directions have zero gradient at this field. With a_{3k}≤C, fixed A,ũ, its magnitude has a positive lower independent R (e.g. unique positive root at a=C, smaller than or equal to |B|). Therefore deterministic high minimizer has ||y_*||²=B²/2≥c_A>0.

## 2. Genuine high conditional Gibbs concentration about forced minimizer

At fixed low x, actual conditional ν_x ∝exp(−V U_x) with strong convex c. True radial IBP about y_*:
 Eν[(y−y_*)·∇_H U_x(y)]=N_H/V=n.
Strong monotonicity ∇U_x(y_*)=0 gives Eν||y−y_*||²≤n/c. Consequently
 **(Eν||y||²)^½≥||y_*||−√(n/c),**
and for large R actual conditional Eν||y||²≥c_A/4, although shell density n→0. No Gaussian approximation. Conditional high fluctuations about y_* small, but mean forced third harmonic persists. Thus merely imposing bounded low amplitude or total Q4 cannot prove O(n) actual high shell energy on all low backgrounds. One must control resonant spectral support of the actual *reached* low field or its distribution/conditional current, not rely on strong convexity only. This does not imply the actual passive marginal typically has this resonant background (no probability lower), nor that observed fixed b,c response has nonvanishing high correction. It is an exact uniform-estimate obstruction, no new integration, Gate D unchanged.
