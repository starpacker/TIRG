# Independent Gaussian check of the first early transfer

The complete exposure-only static endpoint of the first transfer, averaged
in the comparison Gaussian, is in
\([11.7033381755636175787666690287513453915726,\,
11.7033381755636175787666690287513453915727]\)
in units of \(10^{-6}\). Large signed terms cancel. The largest two are
\(+27.73268\) for the single early \(a\) and \(-17.41858\) for the single
early \(d\).

This tests the propagation and exposure normalization used for the actual
three-dimensional generator. The endpoint under the physical stationary
law also contains the density correction. In addition, the marked
histories are still needed. This check supplies no estimate of either
correction, no preparation term and no inference about KL or critical
exponents.

## 1. Which mean is computed

Use the four Fourier legs \(a=(1,0,0)\), \(c=(1,2,0)\) and twice
\(d=(-1,-1,0)\), the original 60 nonzero frame words and weights after
translation, and \(h=1/250\). Each occupied frame contributes
\(f_B=\prod_{i\in B}X_i\). Since no proper nonempty submultiset has zero
momentum, each such product is Wick ordered, including repeated \(d\).
On the 123 retained mode labels write \(X\) for the field shifted by
\(-\beta e_0\), \(\beta=103/125\), \(q_i=1487/500+9|i|^2\).
The comparison generator \(A\) has eigenvalue
\(-\lambda_H=-\sum_{i\in H}q_i\) on \(\Phi_H={:}X_H{:}\).
Its law \(\gamma\) has covariance \(\delta_{i,-j}/q_i\).
Write \(D=L-A\), using the actual fixed-drive \(L\).

Let the earliest of three ordered insertion times be \(x\) in frame
units. In the first early transfer the static term places the roots
\(E\) earlier than \(x\) at \(x\) and multiplies them by
\(\exp[-h\sum_{i\in E}q_i(x-t_i)]\). Under stationary OU, the conditional
expectation of those earlier observations given \(X(x)\) is exactly this
factor times \(f_E(X(x))\). Conditional covariances among the earlier
observations vanish because no two of their momenta are opposite. The
Markov property therefore converts this Gaussian endpoint to the
following finite coefficient for a three-frame word, in chronological
order \(E_0,M,T\) and frame gaps \(s,t\):
\[
  \frac{10^6 w}{h^2}\,[u^3]\,
  \gamma\big[f_{E_0}\,e^{hs(A+uD)}
       (f_M\,e^{ht(A+uD)}f_T)\big].
\]
For two frames there is only one semigroup. Here the coefficient means
the ordered Dyson integrals on polynomials, so no analyticity for
nonphysical \(u\) is presumed. Each of the three \(D\)'s can add at most
two ordinary zero-mode slots. This calculation includes all sectors from
zero to six jointly. There is no insertion before the first frame.
Replacing the earlier part by OU is justified here only for the stated
Gaussian average of the transferred endpoint.

If all insertions lie in one of two intervals, OU across the other
interval contributes \(e^{-ht\lambda_T}\) or \(e^{-hs\lambda_{E_0}}\).
This merges the two frames on that side. Thus there are eight cores
with three insertions in one interval and twelve cores with one or two
insertions in the later interval. The group label in checked.json is
the multiset \(E\) before the earliest insertion. The weights are read
from goal03_sigma/propagation.py. No target values or projection tables
are loaded in solve.py.

## 2. Complete three-step Wick sum

With \(g=1/50\), the ordered symmetric Wick drift kernels for a
derivative of momentum \(i\), supported on inputs summing to \(i\), are
\[
\begin{aligned}
 b_0&=-\beta-\beta^3/6+\sum_j (9g|j|^2-\beta/2)/q_j,\\
 b_1&=1487/500-1-\beta^2/2-\tfrac12\sum_j1/q_j,\\
 b_2(y,z)&=-9g\,y\cdot z-\beta/2,\qquad b_3=-1/6 .
\end{aligned}
\]
The extra terms of \(b_0,b_1\) come from Wick ordering the quadratic
and cubic drift. The sums include both signs and the zero label once.

Starting with \(\Phi_H\), choose one derivative slot \(i\), and a
labelled subset \(C\) of the other slots to contract with the new
force. Let \(U\) be the remaining new multiset, with
\(\sum U=i+\sum C\), \(j=|U|+|C|\le3\). The output is
\((H\setminus(\{i\}+C))+U\), with coefficient
\[
       \frac{j!}{\sigma(U)} b_j(-C,U)
           \prod_{k\in C}q_k^{-1},
       \qquad \sigma(U)=\prod_k m_k(U)! .
\]
The factorial counts the ordered positions for all labelled
contractions and the remaining unordered outputs. Multiplication by
a middle root \(x\) appends \(x\) or deletes \(-x\) with factor
\(m_{-x}(H)/q_x\). At the Gaussian end only \(Z=-E\) survives, with
factor \(\sigma(E)\prod_{i\in E}1/q_i\).

The C program walks the first two drifts from the latest frame. It
constructs the third drift backwards from \(Z\). For each *distinct*
submultiset \(U\subset Z\), write \(W=Z\setminus U\). Enumerate all
contracted multisets \(C\) of size at most \(3-|U|\) and solve
\(i=\sum U-\sum C\). If retained, the input must be
\(H=W+C+\{i\}\) and the labelled multiplicity in the previous formula is
\[
        m_i(H)\,\frac{\sigma(W+C)}{\sigma(W)\sigma(C)}.
\]
The reverse middle multiplication deletes one copy of \(x\) if present
or adds \(-x\) with the corresponding *input* multiplicity. Multiplication
lies on the forward side after one late insertion, or on the backward
side after two. Exact equality of the two meeting words selects all
paths with their signs. No orbit-size factor, symmetry reduction over
axes or random selection is used.

## 3. Arithmetic and time enclosures

Each force numerator uses scale 1500. Quadratic and cubic numerators
are \(-270\,y\cdot z-618\) and \(-250\); lower degrees retain \(b_0,b_1\)
as formal symbols. Each internal covariance contributes a base-six
digit count for its squared shell. If \(p=|E|\), degree balance forces
\(2c=1-2p+\sum j\) for the total internal contractions \(c\), including
the middle multiplication. Thus \(c\le5-p\le4\). The ten digits use
less than \(2^{26}\), followed by two bits per lower-degree symbol.
Scalar denominators are cleared in Python with
\(1500^3\,\mathrm{lcm}(500 q_i)^5\,
\mathrm{lcm}(\mathrm{den}(b_0),\mathrm{den}(b_1))^3\)
before applying the endpoint factor. Rates of intermediate words use
nine bits each, encoding degree plus eight times the sum of squared
shells. At most seven slots occur. Multiplicity and mode are retained
exactly in the meeting word with a leading sentinel and seven bits per
slot. Spatial momentum is encoded in base 32. Comparisons in the drift
lookup involve at most four unit-ball labels of radius three, giving
coordinate differences at most twelve. Hash collisions are resolved
with full key comparisons.

The largest absolute integer force multiplier before marked or
backward multiplicities is bounded by \(6\cdot3048\). For the reverse
derivative the multiplicity is at most \(7\binom63=140\), and at most
two middle factors, each at most eight, occur. Hence the separate
multipliers fit signed 32 bits. The two forward forces are multiplied
in signed 64 bits, bounded by \(64(6\cdot3048)^2\). The third product
and checked addition use signed 128 bits. Unsigned hash multiplication
wraps by design. The stats arrays in checked.json count backward rows,
first drift emissions, second drift probes, matching row pairs, formal
labels, nonzero formal labels and surviving rate tuples. Summing over
the 20 cores gives 149,292,562 probes, 7,197,762 matches and 19,484
surviving rate tuples. SHA-256 covers the deterministic packed labels
and signed integers before time integration.

For an interval of \(\ell\) frames with \(j\) ordered insertions,
let \(I(r_0,\ldots,r_j)\) be the integral of
\(\exp(-\sum r_i t_i/500)\) over nonnegative physical durations
summing to \(\ell/250\), with one duration eliminated. Here
\(r_i=500\lambda_i\) are integers. Sorting the rates is allowed by
simplex symmetry. Integrating the first and last durations at fixed
sum gives, for distinct extremes,
\[
 I(r_0,\ldots,r_j)=500\,
 \frac{I(r_0,\ldots,r_{j-1})-I(r_1,\ldots,r_j)}{r_j-r_0}.
\]
If equal, the answer is \(e^{-\ell r_0/125000}
(\ell/250)^j/j!\). Physical durations already include powers of \(h\).
Every exponential uses the exact Taylor polynomials of orders 127
and 126 as lower and upper bounds by the signed remainder for
nonnegative arguments. Every divided difference is rounded outward
on a \(10^{-70}\) grid. Independent checks for one rate tuple per core
and each associated gap integrate the Taylor powers directly, replacing
the \(n\)th exponential term by
\[
 (\ell/250)^j\,(-1)^n h_n(\ell r_0,\ldots,\ell r_j)
       /(125000^n(n+j)!) ,
\]
where \(h_n\) is complete homogeneous. The products of the positive
interval integrals are combined with signed integer weights before
the common scaling and final outward decimal conversion.

## 4. Reproduction and scope

In this directory use Python 3.10+ on a little-endian machine with
a GCC/Clang-compatible compiler and 128-bit integers. On Windows the
driver uses the project temporary Zig compiler if present, otherwise CC
or clang. No binaries are retained.

    python -B solve.py
    python -B compare.py

The first command recomputes and checks the whole receipt. The optional
--pilot runs only the integer path sums, --display computes without
checking a receipt, and --write creates a new receipt exclusively.
The second command compares the eight printed decimals in
density_all_pre/profile.json to the independent intervals. The maximum
group discrepancy is below \(2.5\cdot10^{-13}\) micro-units, and the
sum differs by less than \(1.7\cdot10^{-13}\) micro-units. This
comparison provides a check on the earlier floating calculation. The
intervals above rely on the new integer calculation alone.

There is no sampling, no omitted degree within this specified coefficient
and no time discretization. The interval includes time-integration and
rounding error. The initial comparison law is exactly \(\gamma\).
Neither a physical initial-law discrepancy nor the remaining dynamical
remainder is charged here. These quantities remain outside this check.
