# Rigorous pre-terminal coefficients, including the old input error

The old 10-node input tables for the first static endpoint cost less than
\(1.660\cdot10^{-9}\) micro-units in Gaussian RMS after the last drift,
when used with exact downstream operations. The new integer centers cost
less than \(9.726\cdot10^{-15}\). These bounds include all ordinary
zero-mode counts together. They apply to the single first-transfer
endpoint in the exposure interval.

| Input | Sum of the eight pre-terminal RMS errors | Marked vector RMS | Scalar RMS after last drift |
|---|---:|---:|---:|
| Original binary64 | \(4.012\cdot10^{-12}\) | \(2.848\cdot10^{-11}\) | \(1.660\cdot10^{-9}\) |
| New centers | \(1.710\cdot10^{-16}\) | \(4.985\cdot10^{-16}\) | \(9.726\cdot10^{-15}\) |

Values are upper bounds. The scalar includes the constant chaos.
All RMS norms here use the reference Gaussian. Downstream floating
operations, physical density effects, marked histories and preparation
require separate treatment. No sample or initial-law approximation is
used in this coefficient calculation.

## 1. Exact time coefficients

Use the model, centered coordinates, Fourier legs, weights and Dyson
normalization of [the independent Gaussian check](../density_full_gamma/PROOF.md).
Write \(d\) for the relative drift vector, \(D=d\cdot\nabla\),
and \(\lambda_H=\sum_{i\in H}q_i\). The target is the input \(U_E\)
of [the first early transfer](../density_all_pre/REPORT.md). For the
earliest insertion at \(x\), all earlier roots \(E\) contribute the
factor \(\exp[-h\sum_{i\in E}q_i(x-t_i)]\) with frame times and
\(h=1/250\). Retain the Wick word before applying \(D\) at \(x\).
The later two drifts and all intervening middle multiplications are
exact. Thus the vector and scalar still to be computed are
\[
 B=\sum_E X_E\nabla U_E,\qquad F=d\cdot B.
\]
The three ordered integrations are over physical times. Their common
multiplier is \(10^6w/h^2\).

Let \(T\) denote the last group and \(M\) the middle group if the
insertions straddle that group. Denote by \(r_1,r_2\) the rate jumps
of the two later drifts, and \(\delta=\sum_{k\in M}\pm q_k\) the rate
change due to the middle multiplication. An appended slot uses the
positive sign and a contraction the negative sign. Starting with
\(q_T=\lambda_T\), let \(u=q_T+r_1\). The following are the lists
of rates for each occupied interval, from later to earlier. Each
list gives an ordered simplex as in the independent Gaussian check.

* With all insertions in one interval the list is
  \((q_T,u,u+r_2,\lambda_E)\). Any interval without insertions uses
  the original extreme-frame decay, and the coincident groups in
  \(T\) or \(E\) are merged.
* With one later insertion the lists are
  \((q_T,u)\) and \((u+\delta,u+\delta+r_2,\lambda_E)\).
* With two later insertions the lists are
  \((q_T,u,u+r_2)\) and \((u+r_2+\delta,\lambda_E)\).

The last rate is the prescribed damping of the early roots for the
static transfer, irrespective of the word after the last drift.
The common twenty cores cover all sixty original frame words.
The implementation converts old jumps in units of \(1/1000\) to
integers in units of \(1/500\) and verifies evenness. It also verifies
that the set of rates is precisely the set reached independently by
the full Wick expansion.

The time integrals are enclosed by the rational divided differences
and degree 126/127 exponential Taylor brackets used in the independent
check. Each signed sum, including the physical scaling, is rounded
out on a \(2^{-110}\) grid. The resulting width is at most two units
by a check on every column. The integer midpoint rounded down with
one unit of radius therefore suffices. The 33,578 time columns are
distinct within their respective cores. The hashes in checked.json
cover each original vals.json and, in its order, the signed midpoint
integers written in twenty little-endian bytes each. An optional
ten-node comparison in times.py observed a largest discrepancy below
\(2.59\cdot10^{-12}\) before multiplying by the spatial weights.
That comparison does not enter the certificate.

## 2. Spatial expansion and fixed grid

The program expands labelled derivative and contraction positions
directly using the first two drift walks of
[density_full_gamma/walk.c](../density_full_gamma/walk.c).
For a derivative slot \(i\), choose the labelled old slots \(C\) to
contract with the new drift, and the surviving new multiset \(V\)
of momentum \(i+\sum C\). For \(j=|C|+|V|\le3\), the factor is
\[
 \frac{j!}{\prod_k m_k(V)!}\, b_j(-C,V)
 \prod_{k\in C}q_k^{-1}.
\]
The \(b_j\) are the exact Wick drift coefficients of the independent
check, including the constant and linear corrections. Middle roots
can be appended or can contract with an opposite slot with the
appropriate multiplicity and covariance. In particular the two-late
case performs this multiplication *after* the second walk. This
explains why the count of paths here differs from that of probes
in the Gaussian end projection.

The first pass over the 151,268,562 paths collects 94,773 products
of a rate key and a formal covariance key. For the second pass,
represent the total scalar per product as \(t b/1500^2\) where \(t\)
is the time coefficient and \(b\) is the product of covariances
and any constant or linear drift symbols. The signed integers for
the quadratic and cubic numerators, the other numerators 1500, and
all position multiplicities stay outside in an integer \(A\). The
program verifies \(|b|\le1\) using rational arithmetic. It rounds
the midpoint product to nearest on a \(2^{-86}\) grid. Its total
error on this grid is at most
\(1/2+2^{86-110}/1500^2<1\).
Each path therefore adds its signed integer product to the center
and \(|A|\) to the radius. Every valid path contains at most two
drifts and two middle roots, so
\(|A|\le (6\cdot3048)^2\,8^2<2^{35}\).
The products and signed sums are overflow-checked in 128 bits, and
the radius additions in 64 bits. The common walk's bounds on
degree, momentum, key equality and packed covariances apply here.
In particular if the early count is \(p\), then at the input of
the last drift \(1\le n\le8-p\). Internal contractions number
at most three since \(n\le8-p-2c\) and \(p,n\ge1\).

Group by the subgroup of signed axis permutations fixing every early
root individually. The calculated coefficient is the sum on the
orbit of a word, with no square root normalization. This is the
coefficient of its representative after grouping for invariant
expectations. More explicitly, the polynomial symmetrized within
this group has that sum divided equally among the orbit elements.
The vector and scalar retain the same projections after full group
averaging by equivariance of the gradient and drift. The old rows
have the same convention. Grouping need not preserve the entire
unprojected polynomial.

The previous binary64 files provide an ordering and the values to
which the error is charged. Their hashes are required to agree with
[density_full_mark/gradient.json](../density_full_mark/gradient.json).
Every distinct row must be hit, no duplicate row is permitted, every
generated word must match a row and every reached rate must have
a registered column. The old floating spatial intermediates and
compression weights are never used to compute the new centers.

## 3. Norm bound for both the old and new files

Every new cache record is 32 bytes, little endian, with the first
eight bytes copied from the corresponding old record. Its layout
is a degree byte, seven mode bytes padded with 255, a signed
sixteen-byte center \(a_H\), and an unsigned eight-byte radius
\(r_H\). The true orbit sum lies in
\(2^{-86}[a_H-r_H,a_H+r_H]\).
The old double is decoded from its sign, exponent and significand
by integer shifts. If it cannot be represented without a right
shift, the old comparison includes one extra unit. Thus the
absolute difference to the old value in grid units is bounded by
the center difference plus \(r_H\) and that possible extra unit.

The arrays sum_radius, max_radius, sum_vs_old, max_vs_old and max_abs
in checked.json use scale \(2^{-86}\). All per-order arrays start
with order zero. A Wick word has Gaussian squared norm
\(\nu_H=\prod_k m_k(H)!\,q_k^{-m_k(H)}\).
The symmetrized orbit sum carries squared weight
\(\nu_H/|\mathrm{orbit}(H)|\le\nu_H\), and different representatives
have disjoint orbits. For each absolute error upper bound \(e_H\)
in physical units the code rounds it up to a \(2^{-62}\) grid.
For variance, starting at one, multiply successively by the current
occurrence number divided by \(q_k\), rounding up at every step
on a \(2^{-44}\) grid. This variance recurrence fits unsigned 64
bits because each partial variance is at most
\(j!/2.974^j\) plus less than \(10^{-9}\) for \(0\le j\le7\).
Checked integer products and sums then give the per-order squared
norm upper bounds on scale \(2^{-168}\). These are squared_radius
and squared_vs_old. All eight groups together cover 6,409,602 records.

## 4. Propagation through the gradient and drift

Let \(e_{E,n}\) be a resulting RMS bound at degree \(n\). The
Gaussian Dirichlet identity gives
\(\|\nabla \Delta U_{E,n}\|_2\le\sqrt{83.974\,n}\, e_{E,n}\).
The resulting vector is in degree \(n-1\). For each early slot
\(i\), multiplication by \(X_i\) maps a degree-\(r\) bound \(c\)
to bounds
\[
 c\sqrt{(r+1)/q_i}\quad\text{at degree }r+1,\qquad
 c\sqrt{r/q_i}\quad\text{at degree }r-1.
\]
These are the norms of creation and annihilation on a normalized
symmetric tensor, with the slot length \(q_i^{-1/2}\). Triangle
addition within a degree and orthogonality across degrees yield
the vector bound. Since \(n+|E|\le8\), this vector has degree at
most seven. A projection onto the full signed-axis symmetry group
can only decrease the error.

For the scalar calculation let \(s_j=\|d_j\|_2^2\) denote full-field
drift energy in Wick degree \(j\). The rational quantities in
transfer.json are computed by summing
\[
 s_j=j!\sum_{\substack{i_1,\ldots,i_j\in K\\
                       \sum i_a\in K}}
             b_j(i_1,\ldots,i_j)^2\prod_a q_{i_a}^{-1},
\]
where \(K\) is the sphere of 123 retained Fourier labels. The cubic
sum uses a two-label convolution. All real coordinates, equivalently
both signs in the unitary Fourier basis, are included.

For the vector error of degree \(m\) and RMS \(v_m\), the contribution
to scalar degree \(k=m+j-2l\) from the \(l\)-fold Wick contraction
with drift degree \(j\) has RMS at most
\[
 v_m\sqrt{s_j}\ l!\binom ml\binom jl
      \sqrt{\frac{k!}{m!\,j!}}.
\]
Indeed, write both factors as symmetric Gaussian multiple integrals
with tensor norms equal to their RMS divided by the square root of
their chaos factorial. Selecting and pairing the \(l\) positions
gives the displayed multiplicity. Contracting these positions and
the field index has tensor norm bounded by the product of the
two tensor norms by Cauchy-Schwarz. Symmetrization is contractive.
This remains valid in real coordinates after the unitary Fourier
change of basis. Summing the bounds within each degree and squaring
across degrees covers the whole scalar through degree ten. All
square roots are rounded upward on a \(10^{-35}\) grid and reported
decimals are rounded upward.

For a physical density ratio \(r\) with a separate certified
\(\|r-1\|_2\le\sigma\), a consequence for this particular input
error is
\[
 |\mu\Delta F|\le \mathrm{scalar\_by\_degree}[0]
           +\sigma\,\mathrm{centered\_scalar}.
\]
This identity of budgets does not certify the omitted physical
terms or the subsequent arithmetic in gradient.c.

## 5. Reproduction

Use the original temporary cache tirg-pre-d3 produced by
density_all_pre/cache_end.py. The old .bin files and the vals.json
in each group are needed for the old-value comparison. The .raw
files are unnecessary. The receipt binds to the precise old inputs,
so a newly generated binary64 file with a different hash would
require its own comparison. From this directory, on the project
Python and native compiler environment, run

    python -B times.py
    python -B solve.py
    python -B transfer.py

The first command is an optional floating cross-check. The next
two verify the integer receipts. A group name such as ddc limits
the native walk for a small check. Adding --dest with a directory
to solve.py writes the 32-byte files or checks existing hashes.
The run used the temporary folder tirg-pre-exact. The --write flag
creates a receipt only when it does not exist. The exact data path
does not use floating quadrature, random inputs or a time step.
