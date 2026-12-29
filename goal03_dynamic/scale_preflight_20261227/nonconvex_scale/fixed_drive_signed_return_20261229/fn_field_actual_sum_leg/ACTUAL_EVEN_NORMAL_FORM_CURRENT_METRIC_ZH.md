# Actual parity-even normal form: conditional metric, true projected current, and no new reversibility

Original M1 fixed drive, exact parity split ψ (E), χ (O), a=σg, Y=(I+aA)ψ, A=P_E M_χ P_E. Root tirg_actual_global_even_parity_normal_form/REPORT_ZH.md checked. No simulator/camera coordinate changed; no global invertibility claimed, no new data.

## 1. Exact frozen-χ gradient/current split, and metric obstruction

For fixed χ, let U_χ(ψ)=original passive U with χ held fixed. B=P_E M_{Kχ} P_E selfadjoint, C=[A,K] skew-adjoint. Actual even drift
 b_E=−∇_ψ U_χ^a + a Cψ, U_χ^a=U_χ−(a/2)〈ψ,Bψ〉.
The skew term has Lebesgue divergence 0 and preserves ||ψ||², but its divergence against candidate conditional Gibbs exp(−U_χ^a) is −a〈∇U_χ^a,Cψ〉. It is generally nonzero. Even on quadratic kinetic part, two unequal eigenvalue coordinates k,p with A_kp≠0 give 〈Kψ,Cψ〉=−A_kp(K_p−K_k)² ψ_kψ_p. Take χ supported at the corresponding odd transfer charge with sufficiently small nonzero amplitude: other quadratic χ² terms and a B correction higher order in χ cannot cancel linear coefficient; ψ quartic force contributes degree4 rather than degree2. This is an exact physical Fourier coefficient obstruction to claiming conditional frozen Gibbs for arbitrary χ, not a claim about actual conditional distribution. Full true conditional χ stationarity also has low/odd probability flux, separate from clamping.

If S=I+aA invertible on any local fixed χ domain, even-only frozen coordinate transform Y=Sψ has diffusion matrix S². Conservative drift maps exactly to −S²∇_Y U_χ^a(S^-1Y), and skew drift maps to a S C S^-1Y. Reversible metric inverse of latter gives a S^-1 C S^-1, skew matrix, nonzero whenever C≠0. Thus no coordinate cancellation of true curl. At first order in a (algebraic derivative only), kinetic-conjugated drift has symmetric −K+a B, because S(−K)S^-1=−K−a[A,K]+O(a²) cancels bare skew; but metric inverse S^-2 times drift gives −K+a(B+2AK), whose antisymmetric part is a[A,K]. This explicitly shows where bare skew moves. Full χ dynamic additionally cancels B through dχ, but introduces its own Γ cross and true mass/thermal terms. The frozen-χ argument is not a replacement of actual dynamics.

## 2. Exact linear coordinate-noise and thermal drift combination at passive reference

To identify coordinate effects without inverse, define full-state vector n=(Aψ,0) and first-order derivation N=n·∇. For smooth tests f, f(Y,χ)=f(ψ,χ)+a Nf+O(a²). At purely passive reference L0=Δ−∇U·∇, the algebraic first-order conjugation term is K_N=[L0,N], equal to
 K_N f= (L0 n−Db0 n)·∇f + 2Σ_ij (∂_i n_j) ∂_ij f,
 with b0=−∇U. This follows by expanding L0(n·∇f)−n·∇(L0f); the term from n acting on b0 is Db0 n. For even-only f, second derivative part is exactly 2A:Hess_ψ f. This is the linear noise; kinetic, mass and quartic variation all in same commutator. The formal operator uses full state including χ, so dχ passive dynamics retained.

Let μ=e^-U/Z, d_n=div_μ n=div n−n·∇U. N†=−N−d_n, L0†=L0. Then
  K_N−K_N†=[L0,N+N†]=−[L0,d_n].
Pushing μ by the same infinitesimal coordinate map changes density relative μ by −a d_n, as tested against compact smooth functions. In the antisymmetric bilinear form, this density variation contributes [L0,d_n] and exactly cancels K_N−K_N†. Thus coordinate-derived thermal/mass drift and linear diffusion from the passive generator create NO independent first-order stationary arrow, when the physical induced density is used. They are a single coordinate derivative of a reversible operator. This is an algebraic identity only about passive reference coordinate correction, not a weak-drive approximation to actual finite-drive law. Active perturbation not removed, density score from actual drive separate. In particular n is R-odd in its coefficient at fixed χ, so passive averages of its even-observable commutator are zero by parity; actual finite-drive posterior cannot set it to zero.

## 3. Exact finite-drive projected current, no inverse needed

Let true full stationary ρ, v=b−∇logρ (div_ρ v=0), L=Sρ+v·∇. For actual observable Y, define m_Y its marginal and
 G(Y)=E[DY DYᵀ|Y], J(Y)=E[DY v|Y],
 DY=(I+aA,a P_E M_ψ P_O).
For compact smooth test F,G0 of Y,
 E[F(Y)L G0(Y)] = −E[∇F(Y)ᵀ Γ(Y)∇G0(Y)] + E[F(Y) J(Y)·∇G0(Y)].
This is exact stationary integration by parts in ORIGINAL field (no invertibility or smooth pushforward density needed). Therefore div_{m_Y}J=0 and antisymmetric bilinear form is exactly 2E[F(Y) J(Y)·∇G0(Y)]. The entire transformed diffusion—including linear odd χ term—and conservative drift are symmetric in this one-time projected form; remaining arrow is true conditional current. Explicit
 J(Y)=E[v_E+a P_E(χ v_E+ψ v_O)|Y].
Neither conditional odd-hidden current nor actual density cancellation is bounded by bare vertex cancellation. Interpreting G and J as a weak instantaneous marginal operator does not assert Y is Markov, nor replace original camera ψ. For two different test functions f(ψ), f(Y), the exact endpoint perturbation in a stationary skew form is
  〈f(ψ),v·∇g(ψ)〉−〈f(Y),v·∇g(Y)〉
  =〈f(ψ)−f(Y),v·∇g(ψ)〉+〈f(Y),v·∇(g(ψ)−g(Y))〉;
by solenoidality second can move derivative onto f(Y). Similar finite-lag propagation still involves true physical conditional currents of reached functions. Thus a static transformed marginal curl identity does not pay original movie C+D. No assumption of globally valid change of variables or fictive reversible conditional law.

Conclusion: true coordinate metric identifies exact conservative/noise commutator, but finite-drive directional residual is projected true current and original endpoints, not a new bare vertex. No data, no Gate D proof.
