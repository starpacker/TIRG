# Additive adjoint trial and residual certificate

The quartic passive drift excites a low-order component of the odd
preparation response. Its first- and third-chaos feedback can be included
directly in the trial. This concerns the error of propagating the
preparation density, not the stationary arrow, an exponent or a phase gate.

**Scope.** `design.md` describes the motivating closure and the separate
diagnostics, which included a small $d u$ cross term. `freeze.md` and
the following equations fix the actual tested trial. In particular
`validation.npz` is not used in the confidence calculation. No new
physical trajectory, physical proposal sample or confirmation data
enters. All time indices use the original discrete step $h=.001$.

## A. Fixed density polynomials and control

Let $X,Y$ denote arbitrary static arguments. Use $u_n,z_n,d_n$ from
`design.md`, with $u_n$ cubic, $z_n=E_\gamma u_n^2$ for precision
$Q_*=K+2.67010586735269$, and
$d_n=\sum_i D_{ni}(|X_i|^2-1/Q_{*i})$. For sign $\sigma$ use
\[
 w_n^\sigma=f_n^\sigma(u_n)+d_n,\qquad
 f_n^\sigma(s)=1+\sigma s+\tfrac12(s^2-z_n)
    +\tfrac{\sigma}{6}(s^3-3z_n s)
    +\tfrac1{24}(s^4-6z_ns^2+3z_n^2).
\]
The polynomial need not be a probability law. $w_0=1$.
`lensweak.density(x)` returns $(w^e-1,w^o)$ at $n=63,\ldots,0$.
The third-order coefficient under the formal test is symmetrized
before the inverse, including the all-zero triple.

Write $E_0$ for integration against the passive Gaussian $Q_0(X,\cdot)$,
not the held kernel. The formulas below use the arguments and notation
of `far.md`. The signed T4 integration instrument for
$K^\dagger_\sigma w_n^\sigma-w_{n+1}^\sigma$ is
\[
 Z_n^\sigma=w_n^\sigma(X)-w_{n+1}^\sigma(X)
 +h\alpha(\mathcal P+\mathcal B)
 -.94 h\, f_n^{\sigma\prime}(u_n(X)) C.
\]
Here $\mathcal B$ is the sum over $j=0,\ldots,3$ in `far.md`, with its
two trial factors replaced by the new $w_n^\sigma$ and
$(\sigma+m)D$ replaced by $F_Y\cdot\nabla w_n^\sigma(Y)$. Put
$U=u_n(X)$, $V=u_n(Y)$, $L=(f_n^\sigma(V)-f_n^\sigma(U))/(V-U)$
understood polynomially. With $A=\int_0^1\nabla u_n(X+s(Y-X))\,ds$,
\[
 \mathcal P=L B+2\partial_V L\, A\cdot\nabla u_n(Y)
       +(D_n\odot(X+Y))\cdot(J-G_X)+2\sum_iD_{ni}.
\]
This follows by factoring the passive increment into
$L(V-U)+(d_n(Y)-d_n(X))$ and integrating the single Gaussian
displacement by parts. The factor two in the second term is the ratio
between noise variance and $h$. For the active terms, use the Hermite
recursion $jP_j=S P_{j-1}-2aP_{j-2}$ for
$a=h\|F\|^2/4$, and differentiate $P_{j-1}$ in the displacement.
The term involving the derivative of the bare displacement cancels
$2aP_{j-2}$. The remaining terms have coefficients $B_0,B_1,B_2,B_X$
of `far.md`. In particular truncation at $P_4$ **before** integration by
parts gives $P_0,\ldots,P_3$ in the integrated sum.

For the variance reduction let $M=X-hG_X$ and $e=Y-M$ in the identities.
$M$ is evaluated only in analytic polynomial contractions. The program
never adds a Gaussian node to this physical mean. With $\mathrm{lap}_n$
defined by $\Delta u_n=\mathrm{lap}_n X_0$,
\[
\begin{split}
 C={}&Q_*X\cdot (F_Y-E_0F_Y-A+E_0 A)
       +\tfrac12 Q_*e\cdot F_Y
       +\tfrac23 \mathrm{lap}_n e_0,\\
 E_0 F_Y&=F_M+2h(.02\sum_i K_i)\mathbf e_0,\qquad
 E_0 A=A(X,M)+2h\,\mathrm{lap}_n\mathbf e_0/6 .
\end{split}
\]
In the second term the weighted divergence vanishes. In Fourier
coordinates $\partial F_i/\partial Y_i=0$ because the other input
would be wave zero and the gradient kills it. Thus $E_0 C=0$ for each
fixed X. This is why the control multiplies $f'(U)$ outside the gate.
The single-node variance reduction does not change the target residual.
The centered $P_4$ instrument and its true-kernel transfer are separate.

## B. The T4 transfer

For normalized Gibbs law $\pi$ and passive Gaussian proposals, use the
augmented output including rejection as in `../adjoint/cap.md`.
The passive output has law $\pi$. Conditional Jensen bounds the squared
change in the adjoint action by
\[
 E_\pi[(w_n^\sigma)^2\,\Delta(.016\|F_X\|^2)],\quad
 \Delta(s)=\exp(s/32)-\sum_{i=0}^4(s/32)^i/i!.
\]
This is the exact squared Hermite tail conditional on the launch
point, independent of sign. It bounds the sum of the two parity prices.
Applying it separately is conservative.

`trialprice.py` verifies all 65 rows using interval arithmetic on the
53 unordered triple types under absolute permutations of each wave.
For each wave type j the contractions over i use ordered counts divided
by the orbit size of j. Thus the recurrence for $m_j,M_j$ in `design.md`
is evaluated without assuming monotonicity in n. Bounds include
\[
 |A_n|\le.348,\quad z_n<.05,\quad
 \|d_n\|_{\gamma,2}\le.00115,\quad
 \sum_i|D_{ni}|\le.416,\quad\max_i|D_{ni}|\le.00504.
\]
The cubic Gaussian recurrence from `../adjoint/cap.md` is used with
$(l,v,r,\sum b_i,\max b_i)\le(.213,.0273,.000368,.0632,.0072)$.
The zero-mode diagonal contraction $b_0$ now includes a nonzero
all-zero triple. For even p, coefficients of $f_n^+(s)$ are nonnegative
and bounded by those of $\sum_{k=0}^4 s^k/k!$. Use the even moments only
in the Gaussian integral of its p-th power, the ratio 28, and the
separate quadratic norm $28^{1/p}(p-1)\cdot.00115$. This gives `wpi`.
For the bare Gaussian of precision $K+1$, re-expansion gives linear
bound .374 and cubic RMS .079. The radial term has absolute shift
below .0011 and centered RMS below .002. Hypercontractivity bounds the
bare tenth norm in the extreme tail. Integrating increasing increments
of $\Delta$ with the inherited clock tails up to 14 and applying
Hölder above 14, as in `../adjoint/cap.md`, gives
\[
 \sup_n\|(K^\dagger-K^\dagger_{T4})w_n\|_{\pi,2}
 \le 1.262\cdot10^{-6}.
\]
The computed squared price is $1.591\cdot10^{-12}$ rounded upward.
The bare extreme term is below $5.10\cdot10^{-33}$. See `trialprice.txt`.

## C. The very far tail

`farnew.py` applies the moment estimates proved in `far.md` to this
exact T4 instrument, including the control. For any event E under
$\nu=\pi(dX)Q_0(X,dY)$ and any n and sign,
\[
 E_\nu[\mathbf1_E |Z_n^\sigma|^2]\le 2.24\,10^{-21}
 +\min_{p=8,10,12} C_p^2\nu(E)^{1-2/p},\qquad
 (C_8,C_{10},C_{12})=(55.04,157.94,518.49).
\]
The statement also holds for the time mean of the squared projected
odd or even instrument, by convexity. The same independent clock
and numerical assumptions as `far.md` apply.

To check the changes, split as in `far.md` on the two-branch measure
with weights $1-\alpha,\alpha$. Mark large $F_X$ on both branches
and large $F_Y$ only on the accepted branch. The total marked mass
is at most $2\,\mathrm{prob}(14)$. On the ordinary part `old.force`
uses the through-14 bound for $F_X$ in the control, always evaluated
under $\nu$. No restricted $F_Y$ bound is used for that control.
On the marked part use unrestricted fourth moments. Their resulting
bound 155.461 gives the additive term by Cauchy. Triangle bounds on the
unmarked part are printed by `farnew.py` for the increment, passive,
active and control terms separately.

The physical gradient matrix parameters in `far.md` are now
$v\le1.224$, $r\le.0151$ and the linear offset is bounded by .348.
The bilinear quadratic map of the derivative has norm at most 3.06
by the output-wise sum-of-squares bound in `trialprice.py`.
For $f'$ and $L$ use the triangle majorant
$1+|s|+|s|^2/2+|s|^3/6$, with $s=u_n$ at either endpoint.
Convexity along $(1-t)U+tV$ bounds the divided difference.
For $2\partial_V L$ the analogous second derivative majorant is
$1+|s|+|s|^2/2$, integrated against $2t\,dt$.
For $d_n$ the derivative bound is $.01008\|X\|$ and the absolute
Laplacian bound .832. Its integrated derivative has the same norm bound
because the two accepted marginals are dominated by $\pi$.

In the control, use
$\|\|Q_*X\|\|_p\le 28^{1/p}\sqrt{6701+84(p-2)}$.
With $\delta=Y-X$ the increment bounds are
\[
 \begin{split}
 \|F_Y-F_X\|&\le\|DF_X\|\,\|\delta\|+12.59\|\delta\|^2,\\
 \|A-\nabla u_n(X)\|&\le3.06(\|X\|\|\delta\|+\|\delta\|^2/3).
 \end{split}
\]
The first bilinear constant is the square root of
$\max_k\sum_{i+j=k}[.01(K_i+K_j-K_k)]^2<12.59^2$.
Centering each increment costs a factor of two by conditional Jensen.
`unit` bounds $\|Q_*e\|$, `fy` bounds $F_Y$ by the launch force and
increment, and `xi` bounds a scalar innovation. This construction handles
the potentially different laws of $Y$ inside and outside $\alpha$.
See `farnew.txt` for the interval outputs.


## D. Capped version for the propagation inequality

For a target capped at $D/64$ instead of the true kernel, let
$x=.016\|F\|^2/32$, $c=\min(x,D/32)$. Split the change from T4 according
to the parity of the Gaussian proposal innovation. Its conditional
squared masses are the sums over respectively even and odd positive k,
\[
 \delta_{e/o}=\sum_{k>0,\ {\rm parity}=e/o}
 [c^{k/2}-\mathbf1_{k\le4}x^{k/2}]^2/k!.
\]
Both increase weakly in x, including through the cap. Because the two
innovation sectors are orthogonal at fixed X, Jensen applied to the
full output, including rejection, bounds the squared even error by
$E_\pi[(w^e)^2\delta_e+(w^o)^2\delta_o]$ and the squared odd error by
the swapped expression. `captrial.py` sums their separate layer bounds
using the same $u$ and $d$ moments and the same extreme price as above.
Above 14 each squared difference is bounded by $x^k/k!$. For that
part use $(w^e)^2+(w^o)^2=((w^+)^2+(w^-)^2)/2$ and field symmetry.
For the uncapped target the through-14 part is identical to D=14.
The transfer prices (upper rounded) are

| target | even | odd |
|---|---:|---:|
| D=.7 | 1.424e−5 | 1.865e−5 |
| D=.8 | 8.440e−6 | 1.113e−5 |
| D=.9 | 5.126e−6 | 6.847e−6 |
| D=1 | 3.191e−6 | 4.345e−6 |
| true | 4.949e−7 | 9.549e−7 |

Choose one transfer per application. The price of a path observable
changing from capped to full dynamics is a separate issue.

## E. Static main pair and clipping

In this section the integration proposal precision is $Q=K+2$,
$a=\sqrt{1-2hQ}$, $\gamma_2=N(0,Q^{-1})$. Write
$w=\exp(\|X\|^2/2-\int X^4/24)$, $W=w/1.273$,
$r_*=1.273/E_{\gamma_2}w\le1$ by the inherited lower bound.
Let $d=(1-a)X/h-G_X$, $m=\sqrt{h/2}\|d\|$,
$b=(m^2+m\sqrt{m^2+4})/2$. The static auxiliary law at fixed X uses
\[
 Y=aX+\sqrt{2h}\,[\zeta+(\sqrt{1+b}-1)z\,v],\quad
 v=d/\|d\|,\quad z=v\cdot\zeta,\quad \zeta\sim N(0,I).
\]
The passive proposal density relative to this law is
$R=\sqrt{1+b}\exp[(m^2/b-b(z-1)^2)/2]$ by completing the square and
$b^2=(1+b)m^2$. Thus $R^2\le B^2=(1+b)e^{m^2/b}$, increasing in m.
Use continuous limits for $m=0$.

For each parity let $\mathbf Z$ be the 64-vector of projected T4
instruments, with squared norm the time average. At one center two
conditionally independent auxiliary evaluations give
$U=W R_1R_2\langle\mathbf Z_1,\mathbf Z_2\rangle$.
Then $r_* E U$ equals the target T4 squared norm.
For each pair
\[
 (U-c)_+\le R_1R_2\frac{S(X,Y_1)+S(X,Y_2)}2,\qquad
 S=(W\|\mathbf Z\|^2-c/B^2)_+ .
\]
Indeed divide by $R_1R_2$ first, then apply Cauchy and convexity.
This is essential to change measure without an extra factor B. The
integral to be added to the clipped statistic is at most
$E_{\gamma_2 Q_0} S$ before multiplication by $r_*$.

For $U_c=\min(U,c)$ and $\lambda=.98/c$, the expectation of the
nonnegative product $\prod(1-\lambda U_c)$ is
$(1-\lambda E U_c)^N\le\exp(-\lambda N E U_c)$. Therefore except for
probability $e^{-9}$,
\[
 E U_c\le [9-\textstyle\sum_i\log(1-\lambda U_{c,i})]/(N\lambda).
\]
The program lowers each log term as specified in `freeze.md`.

## F. Two tail transfers

Take static $X\sim\gamma_2$, $Y=aX+\sqrt{2h}\,\zeta$ and a circular
complex Gaussian white direction in the same two blocks. At every
real argument the physical gate expression is a convex combination
of the always-rejected value and one of two accepted derivative
branches. Each branch is a polynomial of total degree at most 34.
`weakline.cpp` evaluates the coefficients along the complex line using
$i,-i$ bilinear Fourier pairings. `lanes.cpp` is the equivalent
four-lane implementation. A 14-dimensional SVD of the 53 symmetric
triple coefficient rows is used only under the stated numerical
guards. `linecheck.py` uses a separate grid projection, centered
conditional expectation and two-point integration in the scalar
divided differences. Its time-resolved Fourier-circle test compares
the modulus after the time-square mean, for all three branches and
all 35 coefficients.

Use the joint monic-polynomial transfer in `../adjoint/complex.md`.
At radius T, with direction penalty parameter b (separate from the
rank-one covariance parameter), take
\[
 H=\max_{\rm branch}\sum_{k=0}^{34}(T/b)^k
        \sqrt{\tfrac1{64}\sum_n |C_{n,k}|^2}.
\]
The branch maximum, weighted sums and Euclidean norms obey the
required log-convexity. The operation $(W H^2-c/B^2)_+$ is applied
after comparing H by monotonicity. At fixed real center, the success
probability is at least $e^{-b^2}$.

For the real ball bounds put $U_0^2=\sum Q_i^{-1}$,
$P^2=\sum Q_i^{-2}$, $A=(\int X^4)^{1/2}$,
$L=\|((1-a)/h-K-1)Q^{-1/2}\|_{\rm op}$. Fourier Cauchy gives
$\|v\|_\infty\le U_0 t$, $\|v\|_4^2\le P t^2$ for $\|\sqrt Q v\|\le t$.
Expansion of d around X gives the increasing envelope
\[
 D(t)=\sqrt{h/2}\left[
 \|d\|+(L+U_0 A/2)t+U_0\sqrt{P A}\,t^2/2+U_0P t^3/6\right].
\]
In the quadratic change use
$\|Xv^2\|\le\|v\|_\infty\|Xv\|_2$. The concavity of the negative
quartic gives the weight upper
$\exp\min(1.5,\log w+t\|Q^{-1/2}(QX-G)\|+t^2/4)/1.273$.
Insert $D(t)$ into $B^2$.

1. For transfer by displacement the actual regression mean differs
   from the auxiliary mean by $\sqrt{2h}$ times a vector of length m.
   If the first white block moves a distance in $[kt/8,(k+1)t/8]$,
   the squared total radius needed is at most
   $t^2+2t\sqrt{1-(k/8)^2}D((k+1)t/8)+D((k+1)t/8)^2$.
   Take the largest of the eight square roots for T.
2. For transfer by likelihood, use $T=t$. First obtain a probability
   bound p under the auxiliary law with identity covariance in the
   second block. Conditional on X, the log likelihood of $Q_0$ versus
   this law is Gaussian, with variance $m^2$ and means $m^2/2$ and
   $-m^2/2$ respectively. Thus for any event of auxiliary probability
   at most p, its probability under $\gamma_2 Q_0$ is at most
   \[
   e^\theta p+E_{\gamma_2}\left[
      \Phi(m/2-\theta/m)-e^\theta\Phi(-m/2-\theta/m)\right].
   \]
   This follows by integrating the positive part of the likelihood
   minus $e^\theta$. The bracket increases in m because its derivative
   is $\phi(m/2-\theta/m)$, with limit zero at m=0 for $\theta>0$.
   The last 49 columns of the original experiment bound the survival
   function of m by the deterministic displacement envelope and
   Gaussian isoperimetry. `mstat.py` independently bounds its bulk
   by one-sided binomial Chernoff inversion. The upper stochastic
   distribution puts each probability drop at its corresponding
   right endpoint, with remaining mass at infinity. Any displayed
   simultaneous bound and any fixed or optimized positive $\theta$
   can be used. `transport.py` minimizes a finite family with outward
   normal arguments on a .0025 grid.

For a descending order k among N rows, let u satisfy
$\Pr[\mathrm{Bin}(N,u)\le k-1]\le e^{-17}$. With this failure budget
the true strict tail at the measured threshold is at most u. After
the complex comparison and the standard Gaussian ball expansion,
the probability bound is
$\Phi(\Phi^{-1}(e^{b^2}u)-t)$, before any likelihood transfer of
case 2. The deterministic m columns use b=0. The optional supplementary
event replaces the risk exponent by 18 and the direction penalty by
$e^{b^2}/.908$ as proved in `supplement.md`. Auxiliary ideal-node
assumptions and numerical guards are specified in the three freezes.
The union bound, even counting the entire supplemental and calibration
families, is below .000767. All additions and integration in the
final price use rational numbers after outward rounding. The normal
tail uses the 450-term series with 140 decimal digits as in
`../bridge_tail/price.py`. The precise decimal, quadrature and
node assumptions should be kept separate.

Sort all resulting thresholds and integrate the monotone upper
survival envelope up to any chosen threshold V. The remaining normalized
price is bounded by
\[
 r_* E_{\gamma_2 Q_0}[S\,1_{S>V}]
 \le E_\nu[\|\mathbf Z\|^2\,1_{S>V}],
\]
and $\nu(S>V)\le 3.53\,P_{\gamma_2Q_0}(S>V)$.
This is the quantity for Section C. For the finite part multiplying
by $r_*\le1$ is harmless after taking the positive part of its upper
bound. Minimize over all cutoffs on the same simultaneous event.
Finally take square roots, then add the appropriate one-step transfer
from Section D. The result enters the two-residual inequality only
after a valid backward observable certificate and the main integral
for this exact trial have both been supplied.


### Continuous re-use of each raw-law event

For $0<s\le1$, change $(t,b)$ to $(st,sb)$ in the raw-law comparison.
The polynomial argument $t/b$ stays fixed and both real weight
envelopes decrease. Thus the measured upper at $(t,b)$ dominates this
new comparison **pointwise**. The already tested strict-tail probability
for the original directional variable therefore also bounds the shifted
comparison with the better orientation penalty $e^{s^2 b^2}$. No extra
event or empirical optimization is used. In the supplementary test
the original number of directions exceeds the number needed for $sb$,
and the same second-largest success bound applies. `transport.py`
proposes s on a dyadic mesh and rigorously checks the chosen probability
by the same normal series.

## G. Reproduction and interruption recovery

Read `freeze.md`, `supplement.md`, `m_freeze.md` first. All commands
below start in `goal03r3/weakdual`. Do not run duplicate workers for
the same block. The long runs are independent and can be executed
sequentially. `checkpoint.py` reports completed blocks and verifies
source hashes allowing line-ending normalization; the independent
assumptions are unchanged by that check.

```text
python -B checkpoint.py
python -B linecheck.py
python -B trialprice.py
python -B captrial.py
python -B farnew.py
python -B longrun.py formal 3
python -B center.py formal 3
python -B mstat.py --compute
python -B certificate.py
```

If all blocks were produced but merging was interrupted, run
`longrun.py merge` and/or `center.py merge` with Python. The optional
supplement requires the original block files. `python -B supplement.py
priorities 2.5` prints a cost-priority heuristic, not a bound.
`python -B supplement.py formal 1 2.5 4` replays one selected block and
matches its SHA before reducing eligible rows with the specified extra
directions. The last arguments control computational effort only,
subject to the pointwise upper rule in `supplement.md`.
`python -B supplement.py merge` rebuilds its combined summary.
`certificate.py` uses the optional combined summary if present.
It reports integer upper bounds in units $10^{-9}$, in order even, odd.
An incomplete computation does not give the prespecified confidence
bound. Never charge the same first-order statistics a second time
as an independent event.

The static center calibration uses 32 binomial upper-tail inversions
by relative entropy. Given an observed proportion $\hat p$ and a
candidate upper v, reject $p\ge v$ only for $v>\hat p$ and
$N\,D(\hat p\Vert v)>13$; monotonicity gives the Chernoff guarantee.
This is a separate independent sample. None of these computable
events authorizes opening any physical confirmation set.


### Integrating all inner radii for a single directional threshold

The continuity argument also applies to the whole distribution of
distances, as in `../adjoint/tube.py`. Here an explicit version uses
the scalar m survival bounds simultaneously and optimizes the m price
separately at each layer. Fix the observed directional threshold v and
let B be the set of real white coordinates where the corresponding true
S exceeds v. Write $\gamma(B)=\Phi(q)$, $d=\mathrm{dist}(X,B)$
where X now includes both white blocks. For the raw case take $m=0$
in the next argument. For the enlarged case $m=m(X)$ is the
regression shift at the base center.

Convexity of $T(r)$, evident by taking a maximum of Euclidean norms
of pairs with nonnegative increasing polynomial coordinates, gives
$T(d)\le(d/t)T(t)+(1-d/t)m$. The first bin in the displacement maximum
gives $T(t)\ge t+m$. Thus for $d\le t$,
\[
 \frac{T(d)}{T(t)}\le \frac{d+m}{t+m}.
\]
The same one-direction argument with orientation parameter
$b(d+m)/(t+m)$ bounds the conditional probability of exceeding v
from below by $\exp[-b^2((d+m)/(t+m))^2]$. Approximate a closest
bad point by points in B if needed; the strict comparison follows
using any slightly larger distance and a limit. For the actual gate
there is a possible discontinuity of the derivative branch, but
closure adds only a sheet of zero Gaussian mass in the base law;
at a boundary radius one may equivalently use inner radii tending to
t. The endpoint layer follows by continuity of the Gaussian
isoperimetric lower bound. With repeated directions multiply this
lower bound by .908.

Define
\[
 F_q(s)=\max\left(0,\ \max_{M:\,st-(1-s)M\ge0}
   \{\Phi(q+st-(1-s)M)-p_m(M)\}\right),
\]
using any finite family of simultaneous upper bounds $p_m(M)$ on
$\Pr(m>M)$. In the raw case take $M=p_m(M)=0$. If $d\le st-(1-s)M$
and $m\le M$, the distance-to-scale ratio is at most s.
By Gaussian isoperimetry and the union bound this event has mass at
least the indicated difference, whenever the radius is nonnegative.
The directional strict tail is therefore at least
\[
 \exp(-b^2)\Phi(q+t)+
 \int_0^1 2s b^2\exp(-b^2 s^2) F_q(s)\,ds .
\]
It is valid to maximize **inside** the integral; no independence of
m and d is assumed. If this lower bound exceeds the certified upper
on the directional tail, B has probability below $\Phi(q)$.
All calculations use the original order events.

`layers.py` uses a left sum of 128 nonnegative terms, rounding each
exponential difference down at scale $10^7$. $F_q$ is nondecreasing.
The table of $\Phi(i/1000)$ on $[-8,8]$ uses decreasing-density
rectangles on $[0,8]$ for the normal upper tail with the Mills upper
remainder $\phi(8)/8$ and a zero lower remainder. Lower probabilities
round down at scale $10^{11}$; scalar survival bounds round up.
The Taylor displacements are rounded down to the .001 grid; negative
admissible distances are discarded. Products and all sums are
nonnegative and below $10^{18}$ in signed int64. The normal-density
and exponential evaluations use 55 or more decimal digits with
$10^{-35}$ and $10^{-40}$ absolute subtractions respectively, larger
than the rounding errors in the bounded arguments and at most 8001
terms. Binary search is only for choosing a candidate q. The final
inequality is checked at that grid point and the previous transfer
remains available. This refinement adds no statistical risk.

