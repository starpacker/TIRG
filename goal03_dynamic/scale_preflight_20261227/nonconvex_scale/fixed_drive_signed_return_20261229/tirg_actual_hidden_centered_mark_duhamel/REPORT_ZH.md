# Original fixed-drive hidden sum mark: exact centered five-frame two-message signed Duhamel

Original true positive drive arm stationary law ρ, L diffusion D=1, adjoint L† and current T=v·∇=(L−L†)/2. Original B geometry e,b,c, hidden k=b+c (retained R≥4). Y = original common two-leg noisy movie, five frames, h=.004. All actual path and original detector, no sampling/weak-drive expansion. Drive s and playback ε independent prior labels as in collaborator kernel.

## 1. Hidden drive-mark covariance reduces to a direction-mark covariance in a single actual arm

The spatial symmetry that flips the field and translates b,c by phase −1 preserves common Y pointwise and swaps drive s; for k=b+c its translation phase +1, hence X_k flips. It does not reverse playback. Thus for any fixed playback time τ define raw hidden mark z=X_k(τ) (or real/imag) and
 M_1(Y)=E[s z|Y], M_ε(Y)=E[ε s z|Y].
Exactly M_1=E[z|Y,s=+], M_ε=E[ε z|Y,s=+]; common movie s invisible. Let w=E[ε|Y,s=+]. Then
 **M_ε=w M_1+Cov_+(ε,z|Y).**
First term is the common arrow times hidden conditional mean (true moments required); remaining term is the *single physical arm posterior direction sensitivity of hidden sum coordinate*. No appeal to Gaussian field or independence. This covariance can be nonzero even when w is zero: hidden direction information may be invisible. The raw hidden mark itself is not a small observable label posterior.

At a fixed Y=y let m_+,m_- be actual forward/backward movie densities in positive physical drive, m_F^z,m_R^z their actual conditional means. Then
 Cov_+(ε,z|Y=y)=(1−w²)(m_F^z−m_R^z)/2.
Thus the unknown is a true signed difference of posterior smoothing means, not a stationary mean or clamped force.

## 2. Full centered numerator has exact four-edge current insertion, including low feedback

Use actual stationary Hilbert inner product under ρ; G_j(x) is original fixed detector likelihood for frame j at y_j, 0≤j≤4. At selected exposure frame k0 mark z(x) (ordinary complex linear extension). Set ~bar z=M_1(y) and B_j multiplication by G_j except B_{k0}=G_{k0}(z−~bar z). These operators are fixed for this y, no derivative of conditional mean taken. Define unnormalized marked forward/reverse numerators
 N_±(y)=〈1,B_0 P_h^{±} B_1 … P_h^{±} B_4 1〉_ρ, P_h^+=e^{hL}, P_h^−=e^{hL†}.
Then exact normalized conditional covariance:
 **Cov_+(ε,z|Y=y)=[N_+(y)−N_-(y)]/[m_+(y)+m_-(y)].**
Centering subtracts the denominator difference (unlike bounding raw numerator alone).

Telescope the four transition factors, previous factors P_h†, subsequent P_h. Exact actual Duhamel
 P_h−P_h†=2∫₀ʰ P_{h−t}† T P_t dt.
Hence for actual left/right messages Φ_{r,t}(y),Ψ_{r,t}(y) formed from those same products and mark at its actual frame,
 **N_+−N_-=2 Σ_{r=0}³∫₀ʰ 〈Φ_{r,t},T Ψ_{r,t}〉_ρ dt
             =Σ_r∫ E_ρ[v·(Φ∇Ψ−Ψ∇Φ)]dt.**
Explicitly left test = adjoint of 1←B_0 P_h† B_1…P_h† B_r P_{h−t}†, right test =P_t B_{r+1} P_h…B_4 1; multiplication real or bilinear complex as needed. All actual original stationary forward/reverse semigroups, no Markov closure of observed variables. Fixed R domain by localized smooth bounded likelihood and polynomial z with true stationary moments. The formula is signed, no absolute summation need be made without proof.

This is a direct interface from hidden marked detector covariance to actual two-message current gradient, retaining exact low-mode feedback on both arms, not high-shell estimate alone.

## 3. Sum-leg curl current insertion and moving mark: exact source of nontrivial feedback

Conditional current component W_+=−A^+(x)∇_y logρ (four observed b,c quadratures y; A^+ antisymmetric, depends only on hidden X_k, no y derivative). Weighted IBP yields for each message pair
 〈Φ,W_+·∇Ψ〉=E[ (∇_y Ψ)^T A^+ ∇_y Φ]
with sign determined by row convention (equivalently exact antisymmetric exterior pairing). Derive directly by expanding −A_ij ∂_j logρ ∂_i Ψ and integrating in j; symmetric Hess Ψ drops. This is the true conditional-solenoidal sum-leg contribution, not whole v; rest includes actual conditional gradient and other current.

Multiplication by z commutes with all detector G_j, and because W_+ only acts on y=b,c and z is hidden k, **[W_+·∇,M_z]=0** pointwise. However moving the marked exposure through any actual full semigroup is not free:
 [P_t,M_z]=∫₀ᵗ P_{t-u}[L,M_z]P_u du,
 [L,M_z] f=(Lz) f+2∂_z f
(and adjoint version with L†z). Thus all differences caused by moving the hidden mark across the paired current propagation retain actual low force on z, true conditional prediction gradients, and its coupled quartic/other triad feedback. There is no bare mark-derivative contact with the sum curl itself, but full semigroup commutator is nonzero. For nonlinear U_k normal form, [W_+,M_U] can be nonzero due visible quadratic correction; retain that exact commutator.

This statement identifies an exact signed low feedback order required beyond bare rank-one self-return of power subspace. It does NOT show hidden direction posterior means agree or bound Cov by pJ. Need actual relative control of coupled marked message pair, and remaining current projection. No new physical trajectories or confirmation, no Gate D pass.
