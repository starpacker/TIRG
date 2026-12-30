# Exact shrinking-signal moment hierarchy for the original Gaussian cameras; separate detector scale from irreversibility scale

2026-12-30, independent pure analysis. Original actual five-frame A/B camera coordinates, fixed physical drive and reversal, Gaussian detector; no added integrations, no confirmation or collaborators. This general result is conditional on actual regular critical static amplitude scaling for the asymptotic exponent application. Neither actual criticality nor the actual moment decay powers are inferred from it. Gate D OPEN. The separate finite R3 conditional A<B receipt 94ecc4c3 is unchanged.

## 1. Full camera law: Hermite hierarchy with a rigorous polynomial remainder (no latent Gaussian or exponential tails)

Let P=law(U+N), Q=law(T U+N) where U is an ACTUAL full latent finite-dimensional movie in whitened detector units, N independent standard Gaussian, T orthogonal time-reversal permutation satisfying T²=I. For the original circular independent detector noises, whitening commutes with T and with the spatial rotations of sine/cosine partners. Scalar dimension fixed (five frames, three complex modes = 30 real coordinates). Assume for the following asymptotic lemma
  U=epsilon X, epsilon->0, sup_R E||X||^p<infinity for every fixed p.
The standardized X need not be Gaussian, Markov, or have an exponential moment. Its dependence across frames and its distribution may vary arbitrarily with R. Assume finite norm truncation preserves exact zero mean; for the actual cameras this follows from spatial translation invariance and norm invariance. We use no truncation as a replacement of the original full camera law.

Define uncentered symmetric tensor moment differences
  M_n=E U^tensor n − E (T U)^tensor n.
All norms below are Euclidean Hilbert-Schmidt tensor norms in whitened units. These are time-antisymmetric tensor parts, not cumulants of a marginal stationary frame.

**For every fixed integer m>=1, constants independent of epsilon and R give**
 c_m sum_(n=1)^m ||M_n||²/n! <= I(P||Q)
 <= C_m sum_(n=1)^m ||M_n||²/n! + C_m epsilon^(2m+2).

Proof lower: write p,q densities, Mmid=(P+Q)/2, d=(p-q)/(p+q). Reversal implies I(P||Q)=I(Q||P)=E_Mmid[2d artanh d]>=2 E_Mmid d². Let H_n be probabilists' multivariate Hermite tensor for standard Gaussian, defined by exp(u dot y−||u||²/2)=sum_n (u^tensor n : H_n(y))/n!. Conditional Gaussian expectation gives E_P H_n=E U^tensor n and E_Q H_n=E (T U)^tensor n. For a deterministic unit symmetric tensor B,
  |B:M_n|²=4|E_Mmid[d (B:H_n(Y))]|²
             <=2 I E_Mmid (B:H_n(Y))².
The last second moment is uniformly bounded by the assumed fixed 2n moments and unit tensor norm (fixed dimension). Optimize B and sum finitely many n. This lower is for the actual full noisy movie; the Hermite statistic is merely a theoretical test, not a new measurement protocol.

Proof upper: define reversal-invariant central event A0={||X||<=epsilon^(-1/2)}, tail probability alpha. Moment assumption yields alpha=O(epsilon^N) for arbitrary fixed N. P=(1-alpha) P_c+alpha P_tail and similarly Q, with identical weights by T invariance. Gaussian coupling of each actual X and reversed X plus joint convexity of KL gives
  alpha D(P_tail||Q_tail) <= 2 epsilon² E[||X||² 1_A0^c]=O(epsilon^N)
for arbitrary N (take enough moments). Central latent signal ||U||<=sqrt(epsilon); conditional central mean is zero by exact symmetry, E_c ||U||²=O(epsilon²). With standard Gaussian density gamma, Jensen gives q_c/gamma>=exp(-E_c||U||²/2)>=exp(-C epsilon²) pointwise.

In Gaussian L²(gamma), Hermite orthogonality gives the exact bounded-central-signal identity
  integral (p_c-q_c)²/gamma = sum_(n>=1) ||M_(n,c)||²/n!.
For n>=m+1,
  ||M_(n,c)|| <= 2 epsilon^((n-m-1)/2) E_c||U||^(m+1)
                <= C_m epsilon^(m+1) epsilon^((n-m-1)/2).
Thus the entire higher-order squared sum is O(epsilon^(2m+2)); for n<=m the central conditional M_(n,c) differs from actual M_n by O(epsilon^N) for arbitrary fixed N, by the actual tail moments and alpha. D(P_c||Q_c)<=chi²(P_c||Q_c)<=exp(C epsilon²) integral (p_c-q_c)²/gamma. Joint convexity and the actual tail price complete the proof. In particular this avoids the invalid general assertion that an unbounded latent Gaussian mixture always has finite Gaussian L² likelihood ratio.

## 2. Exact leading coefficient and independent-restart detection constant (when polynomial KL is nonzero)

Let K_m=sum_(n<=m)||M_n||²/n!. Suppose along the actual family K_m is polynomially nonzero in epsilon and epsilon^(2m+2)=o(K_m). Then the same proof gives the SHARP asymptotic
  **I(P||Q)=(1/2+o(1)) K_m,**
  **H²(P,Q)=(1/8+o(1)) K_m = (1/4+o(1)) I(P||Q),**
where H²=1-integral sqrt(pq). This is stronger than an exponent bracket; it requires the stated actual small-signal moment regularity and nonvanishing, not just static second moments.

For details, on ||y||<=epsilon^(-1/4), bounded central ||U||<=sqrt epsilon implies p_c/gamma and q_c/gamma tend to 1 uniformly. On the complement, ||(p_c-q_c)/gamma||² integral against gamma is superpolynomially small, since |p_c/gamma|+|q_c/gamma|<=2 exp(sqrt(epsilon)||y||); q_c/gamma and p_c/gamma both bounded below by exp(-C epsilon²). Reversal gives I_c=(1/2) integral(p_c-q_c)log(p_c/q_c). The mean value expansion on the central y region thus yields I_c=(1/2+o(1))K_m and H_c²=(1/8+o(1))K_m, with all neglected remainders o(K_m). Full P,Q are within alpha in TV from P_c,Q_c, so Hellinger triangle implies H_full²=H_c²(1+o(1)) by choosing alpha=o(K_m). The actual KL upper is by mixture convexity and tail coupling; lower I>=4H² follows from the exact reversal quotient in 943d655. No division by a possibly infinite full Gaussian chi².

A further consequence for the original independent-restart problem: let N_R I_R -> c in (0,infinity), with I_R the actual nonzero KL above. Under P_c the single movie log ratio ell_c satisfies
 E ell_c=I_c,  E ell_c²=(2+o(1)) I_c,  E|ell_c|³=o(I_c).
Indeed ell_c uniformly tends to zero on the central y region and behaves there as (p_c-q_c)/gamma, and on the far tail |ell_c|<=2 sqrt(epsilon)||y||+O(epsilon²+epsilon), with superpolynomial Gaussian moments. Under Q_c its law is the negation by time reversal. The independent triangular-array Lindeberg condition follows from the third absolute moment. Hence the actual sum log LR at N=c/I_R converges under P_c to N(c,2c), under Q_c to N(-c,2c). If N alpha->0 (choose the tail order using polynomial nonvanishing), the entire actual product observation laws differ from the truncated products in TV by at most N alpha. Thus their optimal equal-prior Bayes errors have the same limit, even if a heavy untruncated latent could make a higher log ratio moment large:
 **lim e_(N_R) = Phi(-sqrt(c/2)).**
For the exact minimal independent movie count at fixed 0<delta<1/2,
 **N_delta I_R -> 2 [Phi^-1(1-delta)]².**
Monotonicity in N and bracketing c on either side of the continuous strictly decreasing limit give this last claim. At delta=.2 the constant is approximately 1.41665. This is an actual asymptotic test under the stated inputs; no continuous observation-duration claim or sliding-window independence is implied. The finite-box conditional 16581/71218 results of 74fc292 remain separate.

## 3. Exact original camera symmetry selection: measured moment degrees 3 versus 4

Use the actual selected nonnegative representatives a=(1,0,0), b=(1,1,0), c_A=(1,2,0), c_B=(2,1,0), with their real sine/cosine conjugate partners in each of five frames. Translation invariance of the original homogeneous stationary M1 path law implies that a complex Fourier monomial can have nonzero expectation only when the sum of its signed spatial charges is zero. The original |Dpsi|² drive preserves spatial inversion and translations, even at fixed nonzero drive; we do NOT assume field-sign symmetry at a fixed drive.

First moments vanish. For second moments, translation only allows opposite charges of the same mode. Stationarity gives C_k(-s)=overline(C_k(s)) for E X_k(t+s) X_-k(t), and spatial inversion makes C_k(s) real. Hence the complete multi-frame covariance is time-reversal invariant; this includes sine/cosine covariances and unequal modes. Whitening commutes with the symmetries. Thus M_1=M_2=0 for BOTH A and B exactly, with no approximation.

Half-period spatial translation along x maps all three A positive modes (odd x index) and their conjugates to minus themselves. The actual A latent movie therefore has sign-symmetric joint law across ALL frames, so every odd-degree moment is zero, in particular its time-odd degree-3 Hermite tensor is identically zero. For A the nontrivial balancable fourth charges include a+c_A=2b (two b conjugates); paired-conjugate intensities also allowed. No conclusion that a fourth time-odd coefficient is actually nonzero.

For B the third-degree zero-sum charge a+b−c_B=0 and its conjugate (and permutations) are allowed. This is the only nontrivial cubic relation among its six signed charges. Exact enumeration of ordered charge tuples over these six modes gives:
| camera | degree 1 | degree 2 | degree 3 | degree 4 | degree 5 |
| A |0|6|0|114|0|
| B |0|6|12|90|360|
Each charge tuple can have 5^n frame assignments; symmetry/reversal reduce the unique coefficients further. Count code archived; this is a selection rule, not an actual cubic/quartic irreversibility measurement.

The original additional drive-sign relation uses field inversion composed with half-x translation. It maps +drive to -drive, fixes all A readouts and fixes a,b of B but flips c_B. In any B zero-sum monomial the number of odd-x legs is even; hence the count of c_B legs has the same parity as total degree. Therefore B odd-degree moments are odd in the drive sign and B even-degree moments even; all A allowed moments even. This exact parity constrains a regular weak effective-coupling expansion if one is actually established. It says nothing by itself about the magnitude of a coefficient at fixed original a or uniformity of an RG expansion.

## 4. Original fixed detector units: explicit conditional information-exponent formula and its diagnostic risk

Write eta_stat for the true static anomalous exponent, not the field eta=psi-q. For original physical psi=X_field/sqrt(R), at fixed L/xi, usual independently proved static soft-mode scaling Var(psi_k)=R^(-1-eta_stat+o(1)) would give raw engineering signal standard deviation epsilon=R^(-eta_stat/2+o(1)). If actual original Gaussian detector covariance is fixed in these raw units along the critical family, epsilon in whitened units has the same exponent. If detector scaling is instead prescribed relative to the critical signal, use its actual whitening exponent; DO NOT silently hold raw noise fixed when the protocol does not, or rescale noise afterward to rescue acceptance.

Even without regular higher moments, for fixed detector covariance the direct Gaussian coupling gives I<=.5 E||U-TU||²<=2 E||U||². Thus positive eta_stat alone under the above fixed units forces I=O(R^-eta_stat+o(1)) in both cameras, even if their latent reversal shapes fail to become reversible. This is potentially a TRIVIAL detector/SNR contribution; it must not be sold as the main new physical theta mechanism.

With eta_stat>0 and the actual regular standardized latent moment assumptions of section 1, the exact A/B selection proves conditional upper bounds
 I_A=O(epsilon^8), I_B=O(epsilon^6)
from allowed minimal degrees. Equivalently theta_A>=4 eta_stat, theta_B>=3 eta_stat if finite power exponents exist. This alone does NOT rank I_A and I_B. The positive θ due only to weak detector signal and structural symmetry is not equivalent to physical Jp dominance.

For each camera C and each permitted n, suppose the normalized actual reversal tensor has a power exponent beta_(C,n):
 ||E X_C^tensor n−E(T X_C)^tensor n|| = R^(-beta_(C,n)+o(1)),
beta=infinity for exact zero or faster than all polynomial. Here X_C is normalized latent movie in the above units, including the ACTUAL time-scaled temporal law. All beta>=0 under the uniform moment assumption. If any beta finite, section 1 with m sufficiently large (since eta_stat>0) gives the exact exponent transfer
 **theta_C=min_(n>=1) [n eta_stat+2 beta_(C,n)].**
Indeed the Hermite moment sum is nonnegative with no cancellation between tensor degrees, and the remainder exponent (m+1)eta_stat can be made larger than the minimum. If all orders superpolynomial, the same family has superpolynomial I. If individual beta limits fail, retain the finite tensor bounds rather than fitting this formula. An actual finite polynomial I_R also implies at least one finite-order tensor cannot be superpolynomial by the remainder theorem. This identifies a finite, theoretically controllable hierarchy for the actual final KL, without using a Markov approximation, a Gaussian dynamics approximation or a single selected witness as an upper bound.

This makes the target mechanism test more precise. If (and ONLY if) the leading A degree is 4, B degree 3, and normalized irreversibility amplitudes are respectively J_eff p_eff and J_eff with decay exponents omega_J+omega_p and omega_J, then under fixed RAW detector units
 theta_A−theta_B = eta_stat+2 omega_p.
The detector term eta_stat is not a new universal dynamical exponent; it comes from different first tensor degrees. If the theoretical operator exponents are already defined in actual whitened readout units then it must not be counted twice. If the detector amplitude is kept fixed relative to critical signal, epsilon need not shrink and this particular weak-signal theorem does not apply. The desired original relation 2(Delta_E−Delta_sigma) cannot be asserted from sign parity alone without pricing this detector convention. Also the allowed A bare J² contribution at quartic order would compete with Jp by min(4 eta_stat+4 omega_J,4 eta_stat+2(omega_J+omega_p),...); a nonzero finite-R weak current is NOT a uniform beta bound. Higher degrees could dominate if a low-degree coefficient is further suppressed. This is why simply setting the lowest allowed weak-drive order to the observed theta is insufficient.

If true physical clock Tcorr~R^z differs from fixed engineering h=.004 mapped to physical duration proportional to R², then normalized time increments and each beta must be evaluated at its actual scaled lag, not at an assumed fixed fraction of Tcorr. For example if actual normalized movie increments are O(R^-d_time) in all fixed moments, tensor telescoping gives beta_(C,n)>=d_time for any n, and the degree-dependent upper implies theta_A>=4 eta_stat+2d_time and theta_B>=3 eta_stat+2d_time. But d_time and the leading time-odd tensor powers can differ, especially across orders. This is a separate actual-clock debt and not a chosen re-timing.

## 5. Remaining first gate

This is an exact noisy-camera moment/exponent and detection theorem conditional on real critical inputs, plus actual finite-R symmetry forbiddances. We have NOT proved original fixed-drive zero-field criticality, eta_stat or z, actual uniform standardized moments, the actual asymptotic A quartic/B cubic coefficients or Jp dominance. No actual critical θ pair, no Gate D PASS. The current first-gate bottleneck remains the actual endogenous low hidden-field response and the true physical critical family. The theorem is useful precisely because it makes the detector-convention contribution and the required irreversibility moment tests explicit, so a spurious theta due solely to SNR cannot be passed off as the main physics.
