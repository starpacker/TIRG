# Auxiliary exact spectral obstruction for the complete five-frame weak movie (not only pair lags)

This strengthens the collaborator's finite-lag positive-rate Markov counterexample to all bounded observed **five-frame** statistics. It is an auxiliary obstruction to inferring frozen finite-film nonvanishing from actual local current nonvanishing, not original M1, not a physical counterexample to TIRG, and not a replacement for true passive finite-gap spectral calculations.

## 1. Reversible baseline and a deliberately non-invariant observation

Use eight latent states partitioned into three visible cells of sizes 6,1,1, stationary uniform measure. Observed test space is span{1,a,b}, where a is a normalized centered cell-constant contrast of cell 1 versus cells 2/3, b normalized contrast between cells 2 and 3 (zero on cell 1), and they are orthogonal. H0 is the five-dimensional space of vectors supported in cell 1 with within-cell sum zero. Set H=span(a,H0), choose orthonormal η_1,…,η_6 in H with a=Ση_i/√6. Let passive L0 have eigen 0 on 1, −μ on b, −λ_i on η_i with λ_i=μ+iδ, μ>0 and δ>0 sufficiently small. At δ=0 this is symmetric complete-graph rate matrix offdiagonal μ/8; δ perturbation op norm≤6δ, so δ<μ/96 ensures all rates remain strictly positive. Thus genuine reversible irreducible passive chain, real positive spectral decay, no oscillatory modes.

Fix original h>0 (.004 may be used), z_i=e^−iδh. Let u=Σ u_i η_i with barycentric u_i=1/∏_{j≠i}(z_i−z_j). Then Σ u_i z_i^k=0 for k=0,…,4. In particular u orthogonal to a,P_h a,…,P_h⁴ a and to b,1. Define desired one-gap perturbation K_h=u b^T−b u^T. Actual skew generator T in the passive eigenbasis:
  T_{η_i,b}=u_i/k_h(λ_i,μ),  T_{b,η_i}=−same,
  k_h(λ,μ)=(e^−μh−e^−λh)/(λ−μ)>0,
other entries zero. T1=0 and finite real; L0+γT genuine positive-rate generator for sufficiently small |γ|. Its stationary uniform law unchanged and
  **∂_γ exp[h(L0+γT)]|0=∫₀ʰ P_{h-s}T P_s ds=K_h.**

The original observation multiplication M by any bounded cell function preserves
  S_k=span{1,b,a,P_h a,…,P_h^k a}.
Indeed it acts as scalar on H0 (all supported cell 1), and preserves cell-constant span{1,a,b}. Also P_h S_k⊂S_{k+1}. A full five-frame product M0 P_h M1 P_h M2 P_h M3 P_h M4 thus has every one-gap derivative term a pairing between vectors in S_4 with the insertion K_h. Because u⊥S_4, each such pairing is zero. Hence **the entire observed five-frame joint distribution has zero weak first derivative**, not merely its pair difference; rectangles/product tests span the finite observed law. Adding independent Gaussian original detector noise at frames only changes the cell multiplicative likelihoods and preserves this conclusion. All four pair lags inherited by marginalizing the five-frame law likewise vanish.

## 2. Yet local projected weak generator current is nonzero

The short-lag coefficient on original observed contrasts is
  〈a,T b〉=Σ u_i/[√6 k_h(λ_i,μ)].
Here k_h^-1=e^{μh}(-log z_i)/(h(1−z_i)). The function F(z)=−log z/(1−z)=∫₀¹[(1−s)+s z]^-1 ds has strictly signed nonzero fifth derivative on 0<z<1. Barycentric weighted sum Σ u_i F(z_i) is its fifth divided difference at six distinct z_i, nonzero by the mean-value theorem. Thus **〈a,Tb〉≠0**, despite all five-frame weak derivatives zero at h. This is not a generic warning about analytic zeros; it uses the explicit passive spectral kernel and actual non-invariant observation algebra.

## 3. Affine sign-even second-order extension

Add an independent latent sign z∈{±1}, flip rates κ(1−γ c z), c≠0 fixed and |γ c|<1. Its stationary π_γ(z)=(1+γ c z)/2. Given current z, x generator L0+γ z T. All rates positive for sufficiently small |γ|, joint stationary uniform x × π_γ(z) because each x generator preserves uniform and z autonomous. Internal z→−z exchanges γ signs and leaves observation (x cell) fixed. This is an affine-generator, physical-like sign-even observation model with passive reversible baseline.

At order γ², a single T insertion averaged under true stationary z path is γ E_γ z=γ² c, yielding exactly c times previous one-gap K_h insertion in the original five-frame expansion, hence zero for every observed product. Two T insertions at order γ² use passive z path; its stationary correlation E_0[z_t z_s] is symmetric under path reversal, and T^T=−T twice produces plus. Thus all two-insertion contributions are direction-even for any full five-frame word. No perturbation of detector or stationarity is omitted. Therefore the **complete observed five-frame weak second directional contrast at the frozen h vanishes identically**, while local weak second projected current at h=0 is c times the nonzero T pairing (because stationary E_γ z=γ c).

This rigorously defeats a general implication from nonzero original projected weak even current to nonzero frozen full-movie weak arrow, even with reversible positive-rate passive spectrum and sign-even symmetry. The actual M1 could still have genuine nonvanishing at h=.004: use its true finite-gap signed spectral matrices and source residual bounds, not this auxiliary example as a physical claim. No new physical acquisitions, no confirmation or Phase04. Gate D unchanged.
