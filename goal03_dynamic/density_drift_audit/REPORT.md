# Independent checks of the last drift and the common density bound

The reported interval for the same-time terms and the static part of
the first early transfer is reproduced. A rational reserved-energy
calculation at the published four parameters gives
\([22.6577463770409338056993,\ 54.8395670951972890702636]\)
in micro-units. In the notation of
[the target report](../density_full_drift/REPORT.md), the remaining
\(J_{\rm mark}\) is still additive. This check is conditional on the
upstream static and density proofs and the floating-point assumptions
in [ROUNDING.md](../density_full_drift/ROUNDING.md). It does not price
the marked histories.

## Vertex and spectator checks

[test.py](test.py) uses thirteen synthetic polynomial inputs through
eight slots. The coefficients are small integers with repeated modes,
multiple zeros, opposite pairs, and unequal slot weights, including
repeated-mode groups. No trajectories or empirical samples are used.

For a chosen derivative position \(i\), select labelled contractions
\(C\) from the remaining old positions. Enumerate all *ordered*
surviving tuples \(U\) of size \(r\) and momentum \(i+\sum C\).
The corresponding increment, including the slot coefficient \(m_i\),
is
\[
 m_i\,\frac{(|C|+r)!}{r!}\,
 b_{|C|+r}(-C,U)\prod_{j\in C}q_j^{-1}.
\]
This inserts the labelled contractions among all new positions. The
C code instead enumerates sorted surviving tuples and sums all choices
of derivative among a fixed deleted set. There are
\(r!/\prod n_k(U)!\) distinct orders. This verifies the factors for
equal pairs and triples as well as the signs of all ten types of
vertex. A negative contracted momentum must enter the quadratic
kernel, and
\[
 b_2(y,z)=-.412-.09\big(|y+z|^2-|y|^2-|z|^2\big)
\]
implements the correct sign using the norm of the derivative direction.
For a cubic with two surviving legs the ordered coefficient is
\(3(-1/6)=-1/2\). With three distinct labelled contracted positions
and no surviving leg it is \(-1\).

The reference calculation forms integer numerators before projecting
to the 48 signed-axis permutations. It checks all 3,373 output labels
of degrees zero through seven in both the dynamic and joint columns.
The largest observed coefficient difference from drive.c was below
\(1.80\cdot10^{-12}\). This is an algebraic spot check, with the
uniform rounding argument checked separately below.

For the rank-eight pair term the reference explicitly expands all
oriented six-position spectators \(R\), retaining both orders of the
fresh pair. A seven-position input supplies \(u_R\) from one deletion.
An eight-position input supplies
\(-m_i/(2q_j)\) for each ordered deletion \(i\ne j\), summed to \(v_R\).
The missing direction \(x=-\sum R\) is fixed. When it lies outside
the sphere only the cubic term remains. In the partially symmetrized
tensor norm the ordered new pair contributes
\[
 \frac{8!}{6!}\,
 \frac{\nu(R)}{q_a q_b(\lambda_R+q_a+q_b)}
 \big(u_R b_2(a,b)+v_R\big)^2,\qquad
 a+b=-\sum R .
\]
Here \(\nu(R)\) is the variance of a single oriented Wick word. On
regrouping the spectator orbit sums this replaces \(\nu(R)\) by
\(\nu(R)/o_R\). Since the sum and the individual shell norms determine
the kernel, no angular weight is lost by transforming the spectator
and fresh pair together. The test evaluates all three separate
quadratic terms, their signed sum and the linear diagonal. The mixed
inner product is about 388.345. Maximum absolute discrepancy was below
\(2.95\cdot10^{-12}\) over these five values. Only the hash allocation
and associated addressing constants of lateral.c are reduced for this
tiny test. The actual expressions are compiled from the production
sources in a temporary directory.

## Rounding checks

[cost.py](cost.py) independently counts balanced invariant multisets
by Burnside. For each signed-axis map, every cycle of modes must occur
with a common multiplicity. The recurrence adds any number of that
cycle to the degree and total momentum, discarding partial states
whose momentum norm exceeds three times the number of slots left up
to degree five. The orbit counts in degrees zero through five are
\(1,1,10,54,782,10745\). Thus 847 in the original control depth bound
is conservative for degree four. The tighter count is 150,182,249
allowed controls emissions. A fixed-momentum unordered triple has
at most \(\lfloor(123^2+3\cdot123+2)/6\rfloor\) choices by averaging
the fixed counts of the six permutations. A pair has at most 62
choices.

The checked coefficient depths for the main accumulator, controls,
and spectator values are 147,833,672, 150,182,249 and 52,460,303.
The positive-sum lengths checked are 16,160,453 and 894,020,780.
The control and drift accumulators are separate up to one final
addition. With \(u=2^{-52}\), the upper coefficients
\(Nu/(1-Nu)\) for \(N=2\cdot10^8,2\cdot10^9\) are below
\(10^{-7},10^{-6}\), including the stated local-operation margins.

The constant and linear drift expressions are bounded by their
absolute paths. Their norms are below 4.530 and 7.139. For degree
two, taking absolute values *inside* the kernel would give norm
2.63505, exceeding the cap of 2. The production argument first
evaluates the signed kernel. The minimum absolute value over all
retained input pairs is \(13/250\), and the maximum condition ratio
\((.412+.18|y\cdot z|)/|.412+.18 y\cdot z|\) is \(193/13<15\).
The shell subtraction is exact integer arithmetic. This validates
the local relative treatment before taking the absolute value.
The resulting Wick norms of the quadratic and cubic kernels are
below 1.530 and 1.729.

For the input norms, replacing each slot by its absolute value before
group averaging is covered by the same sum of labelled squares, by
Cauchy on repeated directions. The two arithmetic orders
\((g-a)+z\) and \((g+z)-a\) differ by at most two copies of
the combine_roundoff bound of
[density_slot_error](../density_slot_error/PROOF.md). The vector
envelope has room for that difference. For each output degree the
same per-slot error bound applies to either order. The common scalar
input-error bound sums the per-degree squares once. For the spectator
pair all norms are taken before final symmetrization, so the same
absolute tensor contraction bound applies. Subsequent projection
cannot increase the norm.

## Independent frequency calculation

[dual.py](dual.py) reads the original five directions, the inverse
correction matrix and residuals, coercivity margin, and adjoint
frequency histogram. It does not call the production charge or
optimization routines. It uses the fixed parameters in enclosed.json
and the existing upstream certificates. It reconstructs the operator
envelope using the squared multiplicity
\(m!j!d!/[l!(m-l)!(j-l)!]^2\) and obtains the same rank caps and
low fee. In particular the positive root involving the density
variance uses [mass_checked.json](../density_mark_center/mass_checked.json),
while the energy uses [combined.json](../density_outer/combined.json).

Let \(A\) be direct plus inverse, \(S=\sum_{n=6}^{10}N_n^2\)
and \(U_n\) the squared frequency shift in the
[upstream Fenchel certificate](../density_fenchel/REPORT.md).
In degree \(n\ge6\) with \(R=L^\dagger g\) the fixed source has
positive-frequency coefficient \((1+t)R\). The negative-frequency
reserve uses the low direction \(lR\), so
\[
 U_n=\sum_{\lambda>144}\frac{(1+t)^2\lambda R_I^2}
                                  {((1+\alpha)\lambda-144)^2}
      +\sum_{0<\lambda<144}\frac{l^2R_I^2}{\alpha^2\lambda}.
\]
Both sums vanish in degrees nine and ten. The trial \(g\) has
degree at most four, hence its inner product with all five unknown
degrees is zero.

Choose one rational \(\tau>0\) near
\(\sqrt{\alpha A/S}\), and reserve \(k\delta_n H\) for the unknown
in each rank. Charging the original frequency shift with the
reduced coefficient \(k(\alpha-\delta_n)\) increases its cost by
\(\alpha\delta_n U_n/(\alpha-\delta_n)\). Young on the reserved
portion charges \(\tau^2 N_n^2/\delta_n\). If \(U_n=0\), the
whole \(\alpha\) is reserved and the first charge is zero. Thus both
signs obey
\[
 |\mu T|\le
 \frac{A+\sum_n(\alpha\delta_n U_n/(\alpha-\delta_n)
                         +\tau^2N_n^2/\delta_n)}{4k\tau}.
\]
The rational multipliers and reserves are stored in dual.json. The
result 16.0902201583872602114651 agrees to within \(10^{-17}\) with
the direct common-norm calculation. Rounding each already certified
rank bound upward at twelve decimals before this same calculation
instead gives a conditional interval
\([22.66463609618545,54.83267737605277]\). This secondary calculation
does not change any acceptance rule.

## Reproduction

From this directory, run the following commands. The test requires a
C compiler supporting signed 128-bit integers and the project Python
environment. It compiles only the small synthetic tests. No large
historical streams, trajectories or confirmation data are accessed.

    python -B test.py
    python -B cost.py
    python -B dual.py

Default execution verifies the receipts. The optional --write flag
only creates a previously absent receipt.
