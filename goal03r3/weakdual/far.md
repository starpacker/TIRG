# Extreme tail of the original T4 instrument

The following price is for the original `../duality/odd.py`, before any
weakdual trial changes. Run `python -B far.py` in this directory to
recreate `far.txt`. It uses the interval constants and clock probability
inputs of `../adjoint/cap.md` and `../adjoint/cap.py`, inheriting their
existing statistical and arithmetic assumptions. No new random event
is used here.

Let $X\sim\pi,\ Y\mid X\sim Q_0(X,\cdot)$ for the *mathematical integral*,
$\delta=Y-X$, $\alpha$ the original passive gate. This measure is denoted
by $\nu$, with accepted submeasure $\mu=\alpha\nu$. The latter is
symmetric with marginals dominated by $\pi$. Put $J=2\partial_y\log\alpha$,
set to zero on the inactive branch. The estimate also allows either
derivative branch pointwise. For $n=0,\ldots,63$ and sign $\sigma=\pm1$
write $u=u_n$, $m=u(Y)$, $w^\sigma_n=1+\sigma u+(u^2-z_n)/2$.
Here $z_n=E_\gamma u_n^2$. Use $B,B_0,B_X,B_1,B_2$ in the following
convention, with $G$ the passive gradient and $F$ the actual active
increment per unit time,
\[
\begin{split}
 A&=\int_0^1\nabla u(X+s\delta)\,ds,\quad
 B=A\cdot(J-G_X)+2\,\mathrm{lap}_n(X_0/6+Y_0/3),\\
 B_0&=(G_X+G_Y-J)\cdot F_Y/2,\quad B_X=J\cdot F_X/2,\\
 B_1&=-[h F_Y\cdot DG_Y F_Y+DF_Y F_Y\cdot(X-Y+hG_Y)]/2,\\
 B_2&=hF_Y\cdot DF_Y F_Y/2,\qquad D=\nabla u(Y)\cdot F_Y.
\end{split}
\]
$\Delta u=\mathrm{lap}_n X_0$.
Use $P_{j,X}=[t^j]\exp(t S_X-t^2 h\|F_X\|^2/4)$,
$S_X=(Y-X+hG_X)\cdot F_X/2$, with reversed definitions for $Y$ and
$P_{j<0}=0$. The priced scalar is
\[
 Z=w_n^\sigma(X)-w_{n+1}^\sigma(X)+h\alpha\left\{
 [\sigma+(u(X)+m)/2]B+A\cdot\nabla u(Y)
 +\sum_{j=0}^3\frac{\sigma^{j+1}}{j+1}
 [(P_{j,Y}B_0+P_{j-1,Y}B_1+P_{j-2,Y}B_2) w_n^\sigma(Y)
 -P_{j,Y}(\sigma+m)D-P_{j,X}B_Xw_n^\sigma(X)]\right\}.
\]
For every event $E$ in this space,
\[
 E_\nu[1_E Z^2]
 \le 2.60\,10^{-22}+\min_{p=8,10,12} C_p^2 P_\nu(E)^{1-2/p},
 \quad (C_8,C_{10},C_{12})=(3.774,8.074,18.520).
\]
The same price applies to sign projections, time averages of squares
and their combinations by convexity. It does not account for additional
weights in an importance sampling instrument.

## Verification

In the $L^p$ estimate use $\alpha^p\le\alpha$ to price all terms with a
gate under $\mu$. Split only their sum, at the event either endpoint
has $64 h\|F\|^2/4>14$. This event has $\mu$-mass at most twice the
inherited `prob(14)`. For the complementary part use the bounds below
with restricted $F$ moments. The time increment of the trial is always
priced under $\nu$ with no restriction. Equivalently for the displayed
inequality one can first apply the split directly to $E_\nu[1_E Z^2]$,
retaining both parts of $Z$ on each piece. For this latter argument
a large value of $F_Y$ at a rejected point does not have $\nu$-mass
bounded by a Gibbs tail. To avoid that issue, use the convex conditional
mixture of the two values $Z_0=\Delta w$ and $Z_1=\Delta w+h\{\cdots\}$,
with respective submeasures $(1-\alpha)\nu$ and $\mu$. The squared
conditional average is bounded by the average of squares. Only on
the accepted branch of this augmented space is the exceptional event
marked. Its probability is then at most $2\,\mathrm{prob}(14)$ exactly.
The same unconditional norm of $\Delta w$ works on either restricted
space. For the exceptional part the unrestricted fourth norm is below
53.008, giving the additive price by Cauchy.

The script minimizes ordinary Hölder bounds over rational moment
splits independently for every product. Each argument is rounded up
to one of the indicated even moments. All bounds below use normalized
spatial volume, the full retained Euclidean norm and passive step
$h=.001$.

* `x4(p)` bounds $\|\|X\|_{L^4}\|_p$ by maximizing
  $r^p e^{-r^4/24}$ and using the bare partition price $e^{2.172}$.
  Consequently $\|DG_X\|_{\rm op}\le82+\sqrt{123}\|X\|_{L^4}^2/2$
  and $\mathrm{tr}\,DG_X=6495+123\|X\|_2^2/2$. For the first bound
  test on a unit retained mode combination $v$, with
  $\|v\|_{L^4}^2\le\sqrt{123}$. Gibbs integration by parts on
  $G\|G\|^{p-2}$ and Hölder give
  $\|G\|_p^2\le \|\mathrm{tr}\,DG\|_{p/2}+(p-2)\|\|DG\|_{\rm op}\|_{p/2}$.
* `diff` bounds $\|\delta\|_p$ by the Gaussian radial norm plus $h\|G\|_p$.
  `delta8` is the spatial $L^8$ analogue, with the pointwise Gaussian
  variance $.246$ and interpolation $\|v\|_{L^8}\le123^{3/8}\|v\|_2$.
  The derivative $J$ is bounded by
  $\|(X+2Y)\delta^2/6\|_2+h\|DG_Y G_Y\|_2$ and the first term uses
  spatial exponents 4 and 8.
* The active force has unrestricted norm `K(p)` by
  $\|F\|\le .02\sqrt5\cdot81\|X\|_{L^4}^2$ as in `cap.md`.
  On the ordinary part use `force(p)`, summing a layer integral
  for $(.016\|F\|^2)^{p/2}$ through 14 with left-endpoint tail bounds.
  For $DF$ use $\|DF\|_{\rm op}\le.36\max|\nabla X|$ on the
  alias-free 14-cube grid. Multiplication and projection there are
  exact. At a fixed point the three spatial derivatives are independent
  under $\gamma$ with component variance below 41. A sum over the grid,
  the $\chi_3$ radial moment and $d\pi/d\gamma\le28$ give `gradmax`.
* Conditional on its endpoint, $P_j$ is a one-dimensional Wick polynomial
  of order $j$ with variance $(h\|F\|^2/2)^j/j!$. The Gaussian
  hypercontractive factor $(p-1)^{j/2}$ gives `polyk`. In $B_1$ test
  the Gaussian displacement along the unit direction $DF_Y F_Y$ at $Y$.
  Reversibility of $\mu$ permits using the same conditional Gaussian
  upper price regardless of endpoint.
* `proof()` enumerates the symmetric ordered coefficients $C$ in
  `cap.md`, using the infinite-time upper $C_\infty$ for all $n$ and
  the first increment as upper for $\Delta C$. All coefficients are
  nonnegative. For the physical gradient of $u$ the linear offset of
  the Wick decomposition is below .341. Its centered quadratic part
  has derivative matrix $M$ linear in the white Gaussian. The traces of
  $E MM^*$ and $E M^*M$ are at most 1.16 and both operator norms below
  .0144 by summing $36 C_\infty^2/(q_i q_j)$ over the two nonfixed legs.
  The trace recursion of `cap.md` applied to the symmetric dilation
  with off-diagonal blocks $M,M^*$ uses trace $2(1.16)$.
  For $\|M\|_{\rm HS}^2$ as a quadratic in the input, the trace is
  1.16 and norm .0144 by symmetry of the two white legs. The second
  chaos vector recursion gives `grad0`. Moreover
  $A=(\nabla u(X)+\nabla u(Y))/2-U[\delta,\delta]/6$
  where $U$ has coefficients $3C$. The bilinear norm is at most 3.01
  by Cauchy at fixed output. This gives `avg`.
* The increment $\Delta u$ has white linear coefficient at most .00351,
  its cubic Hessian has variance trace below .00045 and variance norm
  below .000009. The same scalar third-chaos integration by parts as in
  `cap.md`, then triangle with the linear contribution, gives `du`.
  The variance difference costs at most .024 after division by two.
  For $u,w$ themselves use `cap.u` and `cap.boundw`. In the Laplacian
  term $|\mathrm{lap}_n|\le5.26$ and the scalar zero-mode moments under
  $\pi$ are bounded by standard Gaussian moments. Indeed, integrating
  the convex quartic and the transverse Gaussian gives an even
  log-concave factor multiplying the standard normal density by
  Prékopa's inequality, hence a decreasing tilt in absolute value.

`price` now applies the triangle inequality to the displayed $Z$.
Labels `xi` and `DF` represent the scalar conditional noise and derivative
operator respectively. `B0` denotes only $G+J/2$, with the norm of
$F$ priced separately. All arithmetic of the numerical bounds is by
interval endpoints and rational Hölder exponents.

