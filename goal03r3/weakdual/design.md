# Auxiliary law and scope of weak-adjoint trial

Estimate `K†w_j−w_{j+1}` odd and even weighted π residual means and second moments for trial polynomials (diagnostic only). No claim of confidence, no calibration by uncertainty gates. A static reversible AR Gaussian block has x marginal γ precision q=K+2.67010586735269, cross-covariance a/q where a=√(1−.002q), and antithetic replicate pairs independent given x. The two signs and antithetic copies share nodes. No draws from the physical proposal law or from a physical trajectory. Weight x by the Gibbs/Gaussian ratio, use conditional cross-replicate products to remove inner quadrature variance, normalize by the sample mean weight. Exploratory seeds start at 1856245, later seeds increment for distinct trials. Comparisons use common random numbers. Keep the separate original trial and its confidence work untouched. No auxiliary result below constitutes a lower bound, a certificate, or an adjustment to the acceptance criteria.

## Construction

The residual after a linearized cubic launch contains a large low-chaos
projection of the *non-harmonic* drift. It need not be estimated as an
unresolved quintic. I use the real Fourier Hilbert space represented with
both signs of every wavevector. All pairs $(i,j)$ in sums below are ordered
and have $i,j,i+j$ retained. Write $k=-i-j$. Wick products refer to the
Gaussian $\gamma$ from above. The choice of $q$ gives
$\frac12\sum_i q_i^{-1}=q_0-1$ to $3\,10^{-13}$, so with this rounding
understood the drift splits as
\[
 G=Qx+N,\quad N=\Pi{:x^3:}/6,\qquad
 F_\ell=\sum_{i+j=\ell} f_{ij}x_i x_j,\qquad
 f_{ij}=.01(K_i+K_j-K_{i+j}).
\]
For a cubic potential use
\[
 u=A x_0+\sum W_{ij}:x_i x_j x_k:,\qquad
 z=\mathbb E_\gamma u^2=A^2/q_0+6\sum W_{ij}^2/(q_i q_j q_k).
\]
$W$ is fully symmetric in the three legs. Set $U=3W$, $V=f-U$,
$c=\sum_i f_{i,-i}/q_i$, so $\nabla u$ and $F-\nabla u$ have quadratic Wick
coefficients $U,V$ and zero-mode constants $A,c-A$.

For the continuous generator conjugated into the passive Gibbs law, the
odd residual of a log-density $u$ contains $N\cdot(F-\nabla u)$ and the
even residual contains $-\nabla u\cdot(F-\nabla u)$. Indeed,
$e^{-u}\mathcal L^\dagger e^u=\Delta u-G\cdot\nabla u+G\cdot F+
\nabla u\cdot(\nabla u-F)$ because $\mathrm{div}\,F=0$.
This identifies trial directions only. The tested operator below is the
original **discrete** passive gate with the original active proposal.

The contraction $m_j=\sum_i V_{ij}/q_i$ gives the following Wick projection
\[
 \Pi_{\le3} N\cdot(F-\nabla u)
 =x_0\sum_j m_j/q_j
  +\sum_{ij}\left[\frac{c-A}{6}
       +\frac{m_i+m_j+m_k}{3}\right]:x_i x_j x_k: .
\]
One cross contraction has multiplicity $3\cdot2$, cancelling $1/6$.
Two have multiplicity $3\cdot2$ and leave only the zero mode.
The remaining quintic is retained in the actual residual. Likewise
\[
 \Pi_2 \nabla u\cdot(F-\nabla u)=\sum_j M_j:|x_j|^2:,\quad
 M_j=(c-A)U_{j,-j}+A V_{j,-j}+4\sum_i U_{ij}V_{ij}/q_i .
\]
The factor four chooses one leg from each quadratic.

Initialize $A,W,D$ at zero. With $h=.001,\lambda=.94$ and fixed diagnostic
damping coefficients $\eta=.83,\ \xi=.9$, evolve
\[
\begin{split}
 A'&=(1-\lambda+\lambda a_0)A+
 \lambda h\left(q_0 c+\eta\sum_i m_i/q_i\right),\\
 W'_{ij}&=(1-\lambda+\lambda a_i a_j a_k)W_{ij}
 +\lambda h\left[\mathrm{Sym}_3(f_{ij}q_k a_i a_j)
 +\eta\left(\frac{c-A}{6}+\frac{m_i+m_j+m_k}{3}\right)\right],\\
 D'_i&=(1-2h\lambda q_i) D_i-\xi h\lambda M_i.
\end{split}
\]
Here $\mathrm{Sym}_3$ averages the three cyclic rotations.
The numerical multipliers are trial choices, not acceptance criteria.
For $\eta=0$ the cubic and its Gaussian variance reproduce the existing
`duality/odd.py`. The new trial adds
$d=\sum_i D_i:|x_i|^2:$ and uses the first four normalized Hermites
$H_n=[t^n]\exp(tu-zt^2/2)$ in
\[
 w^\sigma=1+\sigma u+H_2+\sigma H_3+H_4+d(1+\sigma u),\quad
 \sigma\in\{-1,1\}.
\]
This signed polynomial need not be a probability density. Its zeroth
step is identically one. No normalization is silently removed. In
particular the even residual below includes its mean.

## One-step identity

Let $P$ be the original passive Gaussian proposal from $x$,
$\alpha$ the passive gate, $g$ the auxiliary Gaussian conditional law of
$y$ given $x$, $L=\alpha\,dP/dg$, $J=2\nabla_y\log\alpha$ off the gate
threshold. Put $S_x=(y-x+hG_x)\cdot F_x/2,\ B_x=h\|F_x\|^2/4$ and
define $S_y,B_y$ by interchanging $x,y$. Write
$\ell_v(t)=\exp(t S_v-t^2 B_v)$. Passive detailed balance gives the
exact signed identity including rejection
\[
 (K_\sigma^\dagger-I)w(x)
 =E_g L[\ell_y(\sigma)w(y)-\ell_x(\sigma)w(x)].
\]
For the passive part use $x_s=x+s(y-x)$, write the difference by the
fundamental theorem of calculus, and integrate the centered Gaussian
displacement by parts. Its integrand against $L\,dg$ is
\[
 h\int_0^1 [(J-G_x)\cdot\nabla w(x_s)+2s\,\Delta w(x_s)]\,ds .
\]
The degree in $s$ is at most 11, so six-point Gauss–Legendre is exact.
The gradients and Laplacian are evaluated by product rules, with the
cubic gradient at the endpoints and midpoint fixing its interpolation.
For the remaining two likelihood differences, integrate
$\partial_t\ell_v(t)$ from zero to $\sigma$ then integrate the
displacement in $S_v$ by parts as in `adjoint/ibp.py`. With
$H=G_y$, $F=F_y$, $F'=DF_y F_y$, the integrand is
\[
 h\int_0^\sigma\!\left\{\ell_y(t)
 \left[(b_0+t b_1+t^2 b_2)w(y)-F\cdot\nabla w(y)\right]
 -\ell_x(t)b_3w(x)\right\}dt
\]
where
\[
 b_0=(G_x+H-J)\cdot F/2,\quad
 b_1=-[h F\cdot DG_y F+F'\cdot(x-y+hH)]/2,\quad
 b_2=hF\cdot F'/2,\quad b_3=F_x\cdot J/2 .
\]
The MH gate is continuous, so the weak first derivative carries no surface
delta. Subtract $w_{j+1}-w_j$ at the center. `validation.py` compares
24-point Gauss–Legendre in $t$ to the 32-term Hermite computation at
every node. This numerical check does not bound the unsampled tails.

## Variance reduction that leaves the residual unchanged

For $e=y-ax$, define the scalar control
\[
 \begin{split}
 C={}&h Q(x+e/2)\cdot F_y-u^{\rm bare}_1(x)/\lambda\\
 &+\int_0^1[-(1-a)x\cdot\nabla u(x_s)+2hs\,\Delta u(x_s)]\,ds
      -[E_g u(y)-u(x)] .
 \end{split}
\]
Here $u^{\rm bare}_1$ has $\eta=0$. The first line is centered since
$\partial_i F_i=0$ in the Fourier contraction with any diagonal
wave multiplier (the zero-mode gradient vanishes), while
$hQx\cdot E_g F_y=u^{\rm bare}_1/\lambda$ by Wick expansion.
The second line is the passive formula with Gaussian AR drift and no
gate, centered using the explicit degree-three Mehler action.
Subtract $\lambda(1+H_2)C$ from the odd part and
$\lambda(u+H_3)C$ from the even part. These multipliers are functions
of $x$ only. This control changes neither conditional mean nor the
population residual norm. It substantially lowers inner variance.

