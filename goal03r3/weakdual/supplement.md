# Supplemental independent-direction test

This extension is fixed before inspecting any formal extreme or formal
tail price. It retains every original event in `freeze.md` unchanged.
Only the 8008 first-stage scalar tests and 2 main tests there, and the
7616 potential supplemental tests defined here, are authorized for the
combined new trial. Total new risk
$8008e^{-17}+2e^{-9}+7616e^{-18}<.000696$.

For every original tail row i=(block,row), every initial real center is
shared. Keep the first circular direction. Potential supplementary
directions are independent circular complex white shifts of the two
blocks as in `weakline.dirs`. For each i they use PCG64DXSM with
SeedSequence([22303417803770935200146831,block,row]), calls in groups
of 4 producing the field shifts first and then the innovation shifts.
All seeds are interpreted under the same ideal law as the first test.

For each (t,b), each parity and each of the two grids (shift or likelihood
transport), let $r=\exp(-b^2)$ and
$m=1+\lceil4/r\rceil$. Use the second largest of the first m
supplemental direction evaluations intersected with the first direction,
meaning the **minimum** of that value and the first-direction value.
The per-center success probability conditional on the real center is
at least
\[
 r[1-(1-r)^m-mr(1-r)^{m-1}]
 \ge r[1-5e^{-4}]>.908\,r.
\]
The complement after removing the first success requirement is
$(1-r)^{m-1}[1+(m-1)r]$ and $(m-1)r\ge4$.
Thus the same directional transfer uses a penalty
$\exp(b^2)/.908$ in place of $\exp(b^2)$. Ranks remain
1,2,4,8,16,32,64,128 and each of $4\cdot238\cdot 8$ events has
risk $\exp(-18)$.

A second-stage realization may replace any omitted result, including
every unprocessed center, by its original direction price. This is an
upper bound on the specified variable pointwise, so even adaptive
selection of computational effort does not affect the event. This
includes using old block order statistics to bound the omitted rows
or verifying a replacement only in selected grid cells. New directions
must have exactly the predetermined index and numerical guards above,
and no selectivity can reduce a price below the specified theoretical
sample. The original first-stage test remains available in all cases.
No confirmation data or physical calls. The numerical guards of
`freeze.md` remain in force.

