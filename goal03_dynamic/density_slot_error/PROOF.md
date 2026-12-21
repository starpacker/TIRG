# Independent bound for the saved gradient slots

In the Gaussian RMS norm, the arithmetic error of the saved marked
gradient and its static source contributes less than
\(8.517\cdot10^{-11}\) micro-units after applying the final physical
relative drift. The calculation replays the full pairing by counting
which active slots survive. It compares to the binary64 file bound to
[density_full_mark/gradient.json](../density_full_mark/gradient.json).
The old rule of subtracting the unpaired early slots is thereby checked
without relying on its summation order. The input intervals of
[density_pre_exact](../density_pre_exact/PROOF.md) are already included.

| Case | Vector RMS upper bound | Scalar RMS upper bound |
|---|---:|---:|
| Dynamic slots alone | \(6.969\cdot10^{-13}\) | \(5.295\cdot10^{-11}\) |
| Static source alone | \(3.318\cdot10^{-14}\) | \(2.471\cdot10^{-12}\) |
| Final two additions alone | \(4.986\cdot10^{-13}\) | \(3.805\cdot10^{-11}\) |
| Exact sum of saved numbers | \(7.133\cdot10^{-13}\) | \(5.434\cdot10^{-11}\) |
| Sum allowing two binary64 additions | \(1.101\cdot10^{-12}\) | \(8.517\cdot10^{-11}\) |
| New integer centers | \(1.225\cdot10^{-16}\) | \(2.752\cdot10^{-15}\) |

The joint rows use the per-slot sum of error bounds before taking
norms. Use one applicable joint row. Adding the earlier pre-terminal
error estimate to this table would count the inputs twice.

## 1. Target and source units

Use the 123 Fourier labels, the centered reference Gaussian \(\gamma\),
the physical relative drift \(d\) and the static first-transfer inputs
\(U_E\) of the pre-terminal calculation. The target vector is the
full signed-axis average of
\[
 V=\sum_E X_E\nabla U_E+\nabla Z,\qquad
 Z=\sum_{|H|=6}^8 z_H\Phi_H,\qquad
 z_H=10^6 c_H/\lambda_H.
\]
Here \(\Phi_H\) is an unnormalized Wick word, the notation for \(Z\)
uses one representative per orbit with the total orbit coefficient,
\(c_H\) denotes the original high static coefficient, and
\(\lambda_H=\sum_{i\in H}q_i\). The scalar is \(d\cdot V\). The plus
sign is from adding the positive relative drift action in the
stationarity identity for the inverse OU generator. If
\(H_{\rm OU}=-A\), then \(\mu (A+d\cdot\nabla)=0\) gives
\(\mu H_{\rm OU}Z=\mu d\cdot\nabla Z\).

The static source is the sum of two disjoint datasets.

* [source6.py](../density_middle/source6.py) and its
  [integer proof](../density_middle/PROOF.md) enclose \(z_H\) as
  \([x,x+2]/10^{18}\) for the signed integer in each 24-byte source
  row. The three hashed files contain 79,284, 133,944 and 1,840,026
  words. Both the micro-unit conversion and division by the eigenvalue
  are already present.
* The remaining 76 words come from
  [selection](../density_overlap/source.py), split as 5, 1 and 70.
  The input intervals \([a,b]\) are in physical coefficient units,
  with measured widths at most \(10^{-30}\). Since \(s_i=500q_i\),
  their midpoint in slot units is
  \((a+b)250\cdot10^6/\sum_i s_i\). This checks the factor 250 in
  [gradient.py](../density_full_mark/gradient.py). The new calculation
  instead bounds the two endpoints separately, using a 70-bit
  fractional grid with radius two units.

Every supplied source must match a unique nonzero entry of degree
six through eight. Every such entry must be supplied once. All lower
entries have zero static source. The original source intervals are
upstream inputs to this check.

## 2. Reconstruct the derivative independently

Starting with a pre-terminal word of degree \(b\), multiply the
\(p=|E|\) early observations successively. At each stage the active
list holds the remaining pre-terminal slots and the passive list holds
unpaired early slots. An early mode \(i\) can be passive, or it can
contract with one of \(c\) opposite active slots with multiplier
\(c/q_i\). Distinct early legs cannot be opposite. Degree satisfies
\(b+p\le8\).

For a fixed pairing, the admissible derivative positions are exactly
the active survivors. Indeed differentiating first chooses one
pre-terminal position and then pairs early legs with other positions.
Equivalently pair first and choose any active survivor. These are the
same labelled choices even for repeated modes. A final empty word
contributes no derivative. The identity also handles a nonempty
word whose remaining positions are all passive.

For each resulting word choose its least sorted image under the 48
signed axis permutations. The implementation generates the permutations
from the Cartesian lattice independently. An image that does not
contain the least attainable mode cannot give the minimum. The
remaining images are sorted with a low bit indicating an active
slot. Let \(t\) be the number of maps to the canonical image. At
mode \(i\) with multiplicity \(m_i\) in that image, sum over those
maps the number \(a_i\) of active positions sent to \(i\). Assign to
each of the \(m_i\) slots the pairing coefficient times
\(a_i/(t m_i)\). This is a fraction in \([0,1]\). The total assigned
fraction is the number of active survivors, checked for every pairing.
This assignment computes the group projection directly. It equals
the full coefficient less the passive fraction used in gradient.c
in exact arithmetic. Multiplication by the early product commutes
with the input symmetrization over the subgroup fixing the early
roots, and the final full projection absorbs that symmetrization.

There were 7,105,754 terminal pairing branches including eight empty
branches. All 2,058,751 distinct saved labels were reached, totaling
16,160,453 slots. Each packed tag includes its degree and all sorted
mode labels. Hash collisions are resolved by equality of the full
tag. Momentum is checked with signed coordinates packed in base
64. Its component sums have magnitude at most 24.

## 3. Integer comparison to the binary64 rows

Use \(S=2^{70}\). Each pre-terminal center and radius is taken from
the independently certified 32-byte records at scale \(2^{86}\).
Division by \(2^{16}\) truncates the center toward zero and rounds
the radius up plus one unit. A positive contraction factor \(c/q_i\)
is handled the same way. A canonical active fraction is at most one,
so adding the incoming radius plus one unit to a common per-word
radius covers the final division for every slot. Centers and radii
are then accumulated with overflow checks.

The static midpoint for a principal source is
\((x+1)2^{52}/5^{18}\) in grid units. Integer division is performed
using its quotient and remainder. The source radius plus truncation
is bounded by \(1+\lceil S/10^{18}\rceil=1182\) units. The supplemental
sources obey the tighter two-unit test in check.py. The same 1182
units may cover all static words.

All three saved binary64 terms are converted to signed integers from
the bit fields by shifts, with error below one grid unit apiece.
For a slot \(j\), let \(\widehat g,\widehat a_j,\widehat z\) be
the decoded full coefficient, early part and static source. With
new dynamic center \(v_j\), radius \(R\) and static center \(z\), the
dynamic and static comparison errors in grid units are bounded by
\[
 e_D=|\widehat g-\widehat a_j-v_j|+R+2,\qquad
 e_S=|\widehat z-z|+1183.
\]
The latter is exactly zero for lower degrees. These are direct
a posteriori comparisons, covering the original cached inputs and
the operations which produced the saved terms, even after severe
cancellation. No relative bound on cancellation is required.

For the optional rounded sum, the standard two-operation relative
factor \(2u/(1-2u)<2^{-51}\), \(u=2^{-53}\), multiplies the sum
of absolute values. The integer allowance is
\[
 \left\lfloor (|\widehat z|+|\widehat g|+|\widehat a_j|+3)
                 /2^{51}\right\rfloor+2 .
\]
This covers either usual order of two binary64 round-to-nearest
additions or subtractions and any subnormal error. The magnitude
checks exclude overflow. The other joint bound treats the stored
numbers as exact dyadics.

Input absolute pre-terminal centers and radii are checked below
\(2^{108}\) and \(2^{58}\) respectively before scaling down.
Contraction factors are below one as \(c\le7\) and \(q_i\ge11.974\)
for early roots. Contraction numerators are at most 3500 and active
numerators at most 384. The old shifts and new centers are bounded
before differences. Products for the static conversion fit by the
quotient split. All signed and unsigned accumulations used for the
bounds are checked. The norm sums are checked signed 128-bit integers.

## 4. Transfer to the last scalar

For a tag \(H\) of length \(n\) define
\(\nu_H=\prod_i m_i(H)!\prod_{j\in H}q_j^{-1}\).
If \(e_j\) bounds the error at each slot in physical slot units,
its squared vector contribution at Wick degree \(n-1\) is at most
\[
 \frac{\nu_H}{|\mathcal O_H|}\sum_{j=1}^n q_{H_j} e_j^2 .
\]
For a repeated mode, the coefficient of that derivative direction
is the sum over its positions. Cauchy costs \(m_i\) and
\(\nu_{H\setminus i}=\nu_H q_i/m_i\), giving the stated weight.
The group average on each image is contractive. Distinct tags
have orthogonal supports because a derivative direction and
the remaining word reconstruct the original word. This argument
does not require bitwise identical coefficients on repeated slots.

The implementation drops the favorable orbit denominator. It rounds
each \(e_j\) up on a \(2^{-60}\) grid and the partial variance products
up on a \(2^{-38}\) grid. The latter obey
\(\nu_{\mathrm{partial}}\le j!/2.974^j\) before rounding, for
\(j\le8\), and the intermediate integer variance products fit
64 bits. Thus the recorded squared sums have denominator
\(500\cdot2^{158}\). Squared arrays and maxima are indexed by vector
degree \(0,\ldots,7\). The counts arrays are indexed by the original
tag length \(0,\ldots,8\), and cover tags, main sources, supplemental
sources, branches, reached tags, slots, and total new dynamic radii.

The final transfer uses the four rational squared drift norms
\(s_l\) computed and checked in
[density_pre_exact](../density_pre_exact/transfer.py). A vector RMS
error \(v_m\) in degree \(m\) gives a scalar RMS contribution
at \(k=m+l-2b\) of at most
\[
 v_m\sqrt{s_l}\, b!\binom mb\binom lb
 \sqrt{\frac{k!}{m!\,l!}} .
\]
This follows from the multiple-integral product formula, Cauchy on
the field index and the \(b\) contracted tensor positions, then
contractivity of symmetrization. Triangle within each degree and
orthogonality between degrees give the bounds through degree ten.
For a separate bound \(\sigma\ge\|d\mu/d\gamma-1\|_2\), the
rounded-sum error in the physical mean is consequently at most
\(5.451\cdot10^{-13}+\sigma\,8.517\cdot10^{-11}\) micro-units.

These are bounds on the saved slot data and their exact mathematical
propagation. Subsequent numerical reductions, the marked temporal
remainder, the preparation interval, the true density estimate and
the physical answer require their own accounts. No sampling or
time stepping is used here.

## 5. Reproduction

Run from this folder with the project Python and a little-endian
C compiler supporting signed 128-bit integers. The default paths
use the retained temporary workspace and pre-terminal files. For a
different workspace, pass the folder containing source6, source7,
source8 and gradient, and the folder of certified 32-byte input files.

    python -B -X utf8 check.py
    python -B -X utf8 check.py --work PATH_TO_STATIC_AND_GRADIENT --pre PATH_TO_EXACT_INPUTS

The default run checks the saved JSON and never overwrites it.
The optional --write creates a new receipt exclusively. The script
checks the source, gradient, and pre-terminal hashes. Regenerating
the exact input files uses the --dest option in density_pre_exact.
