# Actual interacting passive generator: translation-charge and inversion-parity spectral lower bound by kinetic shortest paths

Original finite-dimensional passive M1 μ∝exp(−U), U=½∑(K_k+r)|X_k|²+uQ4/24, r>0, u≥0. This is a true passive covariance/propagation certificate for e.g. original R3 r=u=1; not an actual active gap or critical negative-mass family result. The full operator A=−L0 is selfadjoint in L²(μ), and Hess U≥diag a_k, a_k=K_k+r. μ is invariant under spatial translations and global field inversion.

Let H_{q,p} be the complex character sector f(τ_b X)=e^{iq·b} f(X), f(−X)=p f(X), p=±1. Let λ(q,p) be bottom spectrum of A on that sector; include constants so λ(0,+)=0. Nontrivial sectors have positive spectral gap at fixed R. Use complex gradient coordinates from the unitary transform of the original real sine/cos pairs. Differentiation in coordinate k shifts charge to q−k and flips inversion parity. K+r diagonal remains a_k in this unitary basis (equivalent real/imag pair statement).

For a bottom eigenfunction Af=λ(q,p) f in any nontrivial sector, true Witten identity
  A_1 ∇f=λ(q,p)∇f, A_1=−L0+Hess U
and the actual quadratic form give
  λ(q,p) ||∇f||²
  ≥Σ_k [a_k+λ(q−k,−p)] ||∂_k f||².
Thus exact
  **λ(q,p) ≥ min_{k∈original retained modes}[a_k+λ(q−k,−p)]**
for every nontrivial sector. Finite-R compact resolvent/confined quartic or Gaussian base ensures the eigenfunction for nontrivial sectors; alternatively use form/spectral approximation. No passive Gaussian substitution.

## Exact finite combinatorial consequence

Start lower bounds zero in every sector, keep trivial (0,+) at zero, iteratively replace a nontrivial lower by min_k(a_k+previous lower of shifted/opposite sector). Monotone bounds correspond to the shortest path to (0,+) with each step k flipping parity, or a path continued for the current iteration count. Since a_k≥r>0 and each integer q can be formed from retained unit vectors (and k=0 if parity needs adjustment), paths not reaching the base before n steps cost ≥nr, eventually larger than one finite admissible path. Therefore
  **λ(q,p)≥w(q,p):=min{Σ_{j=1}^m (K_{k_j}+r): Σ k_j=q, (−1)^m=p}.**
For q=0,p=+ the trivial constant path cost0; this does not give the even-centered sector gap, which can separately use the known even Poincare. For q≠0 it is a strictly charge-informed anisotropic lower. All allowed Fourier indices use original hard cutoff, including k=0 when available. Euclidean gradient coordinate labels can be negated by transform convention; since retained set symmetric, w unchanged.

## Original R3 charge q=2b=(2,2,0), even quadratic sector

At r=1, K_k=9|k|², the path two b=(1,1,0) vectors costs 2(18+1)=38. Any path with at least four nonzero modes has ≥40. With two nonzero integer modes, minimum squared norm sum for net (2,2,0) is 4 (k1=k2=b), giving ≥38. A single nonzero mode 2b costs73 and parity may add zero. Three nonzero modes cost≥39 by integer squared norm sum≥|q|_1=4, but even parity may additionally need zero. Paths with extra zero only add r. Thus w((2,2,0),+) =38 exactly. In particular original passive charge-two closure endpoint sector f=X_a X_c and g=X_b² has actual semigroup contraction
  **||P_t^0 f||₂≤e^(-38 t)||f||₂** throughout that sector.
Other finite charge sectors can compute w via a small dynamic program without static moment inputs. This improves any generic r=1 bound, and ensures a Galerkin/Ritz compression within this sector also has lower ≥38 even if a coarse interval Gram calculation gave a lower value ~24.64. Coupling operator insertions may leave the sector/parity only if their source transforms accordingly; actual source charge bookkeeping needed. No claim low spectral finite matrix or signed coefficient sign thereby determined.

This is a new true interacting passive lower usable in fixed-gap spectral residual pricing, not a proof of original finite-drive .004 or uniform critical z when r_R≤0. No new physical acquisitions, confirmation or Phase04; Gate D remains open.

## Ordered-path spectral count (optional stronger certificate)

Let N(q,p;Λ) count eigenfunctions of A with eigenvalue ≤Λ in that sector, including the constant only in trivial even sector. On their nonconstant span, gradient is injective and true Witten quadratic form ≤Λ times gradient norm (orthogonality of scalar eigenvectors implies orthogonality of their gradients). Min–max for A1 restricted to gradient rows and A1≥diag(A_{q−k,−p}+a_k) gives
  **N(q,p;Λ)≤1_{q=0,p=+}+Σ_k N(q−k,−p;Λ−a_k).**
Each recursion consumes at least r>0, hence ordered paths ending at the constant with total rate ≤Λ give a finite explicit multiplicity upper. No converse or claim Ritz vectors exactly span the low eigenfunctions. Exact integer dynamic program count_charge_paths.py for original R3, q=(2,2,0), p=+, verifies zero eigenvalues below 38, at most one eigenvalue at 38 or 39; extra paths arise at 40. This can certify low spectral cluster size if independent variational lower data identify a Ritz eigenvalue in that interval. It does not itself show that a particular polynomial Ritz complement has that spectral gap (overlap must be controlled).
