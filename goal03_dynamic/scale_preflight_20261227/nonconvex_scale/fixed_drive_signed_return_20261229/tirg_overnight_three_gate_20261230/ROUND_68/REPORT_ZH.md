# R68 — 原模型的反演路径差异在热力学极限仍为体积阶，任意均匀平移不能消除

2026-12-31 10:35 Shanghai. Actual original 3D zero-field fixed-drive model; no additional integration or new observations. Gate D OPEN. This extends R67's finite-volume stationary parity result to a scale-uniform path-level bound. This is **spatial field sign reflection, not time reversal**.

## 1. Exact path entropy of sign reflection around an arbitrary center

Original physical SDE in retained real Fourier coordinates, diffusion \(1/V\), \(V=R^3\). Set \(Y=X-ce_0\), for any real constant c (including an R-dependent sequence). The drift decomposes as R67:
$$b_o=-9KY-(\tau+c^2/6)Y-PY^3/18,\quad
b_e=aP|\nabla Y|^2-cPY^2/6+(-\tau c-c^3/18)e_0.$$
Let \(P_{c,R,[0,T]}\) denote the true stationary path law of Y, \(Q_{c,R,[0,T]}\) its image under **field sign reflection at every time** (not movie reversal). Its drift is \(b_o-b_e\). Both are finite-dimensional elliptic nonexplosive polynomial diffusions; Girsanov on localized domains gives
$$
 D(P_{c,R,[0,T]}\Vert Q_{c,R,[0,T]})
 =D(\mu_{c,R}\Vert\mu_{c,R}^-)+V T E_\mu\|b_e(X-ce_0)\|_2^2 .
$$
The exact conditional rate term follows from the common diffusion and drift difference \(2b_e\); localizing, then taking the increasing path sigma-fields gives the same lower bound even if an initial entropy is not used. Both processes are actual original or its deterministic reflected image, not simulated controls. Finite-R confining quartic moments and finite log-density tails from the previous analysis pay the polynomial integrals. This quantity measures dynamical *field* parity breaking. It is not the time-arrow EPR.

## 2. Sharp-cutoff compatible band construction with a uniform lower bound

For original unweighted stationary \(\mu\), R42 proved the true score Fisher matrix bound \(F_\mu\preceq 10.30 V I\) for sufficiently large R in the full original mass interval; no independence/Gaussian closure. Use a real even Fourier packet \(A_j\) supported on the balls around \(\pm r_j e_1\) of radius \(\delta=.03\), equals 1 on the inner radius .02, \(0\le A_j\le1\), where \(r_1=.4,r_2=.2\). Let
$$\varphi_{j,x,R}(y)=V^{-1}\sum_{p\ {\rm retained}} A_j(p/R)e^{i(p/R)\cdot(y-x)}.$$
For all large R, \(V\|\varphi\|_2^2\le .00024\) (continuum support volume \(2 (4\pi/3)(.03)^3\)); each one-sided inner ball count divided by V exceeds \(3\times10^{-5}\). These are deterministic Fourier lattice limits. For the shifts \(\pm3\varphi\), differentiation of the translated invariant density plus Cauchy gives
$$
 {\rm TV}(\mu(\cdot\mp3\varphi),\mu)\le(3/2)\sqrt{E_\mu(\varphi\cdot s)^2}
 \le 1.5\sqrt{10.30(.00024)}<.075.
$$
The same true bound holds in centered Y coordinates since translation leaves Fisher unchanged. A shift is a mathematical test of the density only, not a physical force or new data.

Let \(S_j\) be a smooth real even Fourier multiplier, \(0\le S_j\le1\), equals 1 on both balls around \(\pm2r_j e_1\) of radius .06 and vanishes outside radius .07 around these centers. Supports wholly within original cutoff and away from zero. Thus it passes same-sided packet sums and rejects opposite-sided sums. At any given x put \(f_j(Y,x)=S_j b_e(Y)(x)\). Independent of Y, the exact second difference is
$$
 f_j(Y+3\varphi,x)+f_j(Y-3\varphi,x)-2f_j(Y,x)
 =18S_j\left[a|\nabla\varphi|^2-(c/6)\varphi^2\right](x).
$$
The spatial multiplier evaluated at the packet center is
$$-V^{-2}\sum_{p,q} A_j(p/R) A_j(q/R) S_j((p+q)/R)
              [a(p/R)\cdot(q/R)+c/6].$$
Every contributing pair is in same-sided support. All dot products lie in the intervals \([r_j^2-2r_j\delta-\delta^2,r_j^2+2r_j\delta+\delta^2]\). The lower edge at \(r_1\) is .1351; the upper edge at \(r_2\) is .0529. They are separated by .0822. For **every real c**, in at least one j all factors \(a(p/R)\cdot(q/R)+c/6\) have the same sign and magnitude at least \(a(.0411)\). The choices are fixed geometric tests, not selection from physical measurement outcomes. The constant c may vary with R.

Use only pairs inside the same-sided inner balls, and \(a>.31176\):
$$|\hbox{second difference}| \ge 18 \times .31176 \times .0411\times 2(3\times10^{-5})^2
 >4.15\times10^{-10}.$$
Set \(u=10^{-10}\). The three values at Y, Y+3φ, Y−3φ cannot all obey \(|f_j|\le u\), because their second difference would have magnitude at most \(4u\). Under true stationary μ, translation TV bounds give
$$1\le3\mu(|f_j(Y,x)|>u)+2(.075),$$
hence the probability exceeds .2833. Consequently
$$
 E_\mu |f_j(Y,x)|^2>2.8\times10^{-21},\quad
 E_\mu\|b_e(Y)\|_2^2\ge E_\mu\|S_j b_e(Y)\|_2^2>2.8\times10^{-21}.
$$
The last step integrates all x, using the same j selected by the scalar c and the actual normalized spatial norm. This is a uniform actual lower bound, however numerically conservative. It depends only on the true original Fisher upper and fixed drive, not on a conditional high law.

## 3. Actual consequence and decision relevance

Uniformly over **all uniform centers, even R-dependent choices**,
$$
 \liminf_{R\to\infty} \frac{D(P_{c,R,[0,T]}\Vert Q_{c,R,[0,T]})}{V T}
 \ge 2.8\times10^{-21}\qquad(T>0).
$$
For each fixed bounded center c, the matching upper on the dynamic rate term follows from true full aggregate \(Q\) and gradient fourth-power caps (R12): extensive, not subextensive. An upper on the initial static reflection entropy is not required for the rate or lower bound.

Thus shifting the order parameter or balancing a spatially uniform source does not make the original full microscopic path parity-even in entropy rate per volume. Together with R67's exact finite-box static theorem and uniform one-point odd mean, this rules out another **microscopic symmetry-restoration shortcut**. Crucially, these UV-sensitive statistics say nothing by themselves about the relevant coarse-grained odd field: an emergent Ising critical point may still occur in a theory with positive microscopic parity entropy. It is the renormalized long-wave field that needs independent tuning/evaluation. No Gate D pass, no inference of \(\theta\), no changed experiment.
