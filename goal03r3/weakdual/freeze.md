# Fixed independent residual test for the additive weakdual trial

Applies to the discrete frozen kernel only. The target is
$\frac1{64}\sum_{j=0}^{63}\|[K^\dagger w_j-w_{j+1}]_p\|_\pi^2$
separately for odd and even field parity $p$. Compared with the diagnostic
`validation.py` the new trial drops only the $d_j u_j$ product and keeps
the additive quadratic $d_j$. All tests here are for the T4 active likelihood
projection; price the transfer to the true kernel separately. Cubic launch
correction $\eta=.83$, quadratic correction $\xi=.9$. Use the passive
Gaussian IBP instrument, including the exactly centered conditional
polynomial evaluated in `weakline.cpp`. Details follow in `test.md`.

Only static auxiliary Gaussian blocks under the ideal independent law.
No physical proposal realization, trajectories or confirmation data.
Use the previous partition lower bound rounded down to 1.273 at
auxiliary center precision $Q=K+2$. Time average includes all 64 inputs
with equal weight. Prices already include division by the partition
lower bound. Caps for odd/even are .0075/.0025.

* `python -B longrun.py formal 3` computes the two simultaneous tail
  envelopes using $2^{23}$ real and circular-Gaussian pairs in 256 blocks
  of 32768, 128 rows per call. Each block j uses PCG64DXSM with
  SeedSequence([18645071155962381516489765,j]), j=0,...,255.
  See `fixed.py` for the 238 fixed (t,b) pairs. At every pair, use the
  three polynomial gate endpoints with the 64-time coefficient RMS and
  partial sums through degree 34. Test two radii, enlarged deterministic
  white displacement $T(t)$ and the original radius $t$ for subsequent
  conditional likelihood transport. The last 49 columns test the
  scalar norm $m=\sqrt{h/2}\|(1-a)X/h-G_X\|$ at radii 0,...,6 by 1/8.
  Each of 1001 columns uses descending ranks 1,2,4,8,16,32,64,128, each
  at failure probability $\exp(-17)$. Keep the top 128 values per
  block per column and SHA256 of all row prices. A valid upper estimate
  can use the minimum over simultaneous bounds.
* `python -B center.py formal 3` separately computes the main clipped
  statistic from $2^{22}$ centers in 64 blocks of 65536, 256 per call.
  Each block j uses PCG64DXSM SeedSequence([19622370673807317746783868,j]).
  Two independent conditional Gaussian blocks use the rank-one inflated
  covariance in `center.py`. Test each parity by the affine factor
  $1-.98\,\min(U,c)/c$ for the product U, with failure $\exp(-9)$ per
  parity, using `center.bounds`. No lower clipping.
* Total new risk $8008e^{-17}+2e^{-9}<.000579$, within .0008.
  Both computations checkpoint into the system temporary directory
  `tirg_weakdual_01`. Re-running the same commands validates and reuses
  completed blocks. Merged statistics are `upper.npz` and `main.npz`.
  Neither stopping time nor statistic parameters will be altered
  according to an observed extreme.

Numerical assumptions. Real and complex lines are evaluated in C++17
double precision, four lanes, no fast math, disabled FMA contraction.
The absolute coefficient RMS error is assumed bounded by
$10^{-8}$ relative plus $2\cdot10^{-11}(.35)^k+10^{-20}$ at order k.
Other errors are assumed covered by the $10^{-8}$ perturbations of
center constants and $10^{-7}$ relative, $10^{-14}$ absolute one-sided
guards of `fixed.py`. For the main product, allow $10^{-7}$ relative
plus $10^{-12}$ absolute, put ambiguous gates with $|\log r|<10^{-8}$
at the full cap, and otherwise require correct gate signs. Subtract
$10^{-12}$ before rounding each log factor down on lattice $2^{-46}$.
Individual absolute log values must stay below 10, so signed int64 block
sums cannot overflow. `linecheck.py` independently checks the algebra
with 48-point complex Fourier interpolation, and reported errors are in
`check.txt`. The numerical assumptions and ideal-node law are not proven
by those checks. The diagnostic pilot of 2048 rows used seed 1856255
and no shared formal random stream.

