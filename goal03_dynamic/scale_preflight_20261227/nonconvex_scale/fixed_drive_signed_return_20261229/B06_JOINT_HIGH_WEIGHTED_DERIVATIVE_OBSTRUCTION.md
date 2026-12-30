# B06/B10 — rigorous obstruction to the naive all-high weighted Bernstein route
2026-12-30. Original Fourier cutoff and physical derivative D=∇/R. Mathematical counterexample to a *norm estimate* used in candidate proof approaches; **not proof of physical instability or noncriticality**. The signed variational target of 6b52802 remains open. 

## 1. Why ordinary factorwise Bernstein cannot supply broad-high contraction
The exact signed target for broad |k|/R≥1/4 contraction, τ≥−.234, is |∫ψ D²(v²)|≤6||ψv||||Dv||. A tempting approach directly controls ||ψ Dv|| or ||v Dψ|| by C||ψv||, followed by Cauchy or completion of the active square. That norm inequality is false uniformly in R, even for real v whose spectrum is entirely in the specified high band.

In approximation theory a logarithmic penalty in the product derivative estimate is known to be sharp, not a technical defect of a proof; see Erdélyi & Szabados, [On a generalization of the Bernstein–Markov inequality](https://www.mathnet.ru/php/archive.phtml?jrnid=aa&option_lang=eng&paperid=868&wshow=paper), 2002, Theorem 1 and its sharpness construction. The author's [manuscript](https://people.tamu.edu/~terdelyi/papers-online/bernstein02.pdf) describes the split-zero example. Below adapt the idea with an explicit high carrier and give a self-contained estimate in original 3D Fourier geometry.

## 2. Explicit band-compatible construction
Let R=8n, n positive integer. In the x₁ coordinate let α_j=jπ/(2n+1), j=1..2n, and set
 P(x)=∏_{j=1}^{2n} sin²((x−α_j)/2), Q(x)=∏_{j=1}^{2n} sin²((x+α_j)/2).
Both are real ordinary trigonometric polynomials of degree 2n. Their product is a nonzero positive constant times S(x)=[sin((2n+1)x)/sin x]², since both sides have the same zero multisets and degree 4n. Rescale one constant so P Q=S. Work on 3D normalized Haar torus with fields depending only on x₁; hence their 3D norms are these same one-dimensional norms.

On x∈[0,π/(4(2n+1))], S≥c n² by sin y≥2y/π for 0≤y≤π/2 and sin x≤x. Also
 |P'/P|=|Σ_j cot((x−α_j)/2)|≥Σ_{j=1}^n cot(α_j/2)≥c n log n
 since all terms have the negative sign throughout the interval, and cot y≥(√2/2)/y for 0<y≤π/4. Consequently ∫ |P' Q|²≥c n⁵ log² n. On the other hand the ratio sin((2n+1)x)/sin x is a finite geometric sum of 2n+1 phases; its squared product S has at most 4n+1 Fourier coefficients, each of magnitude at most 2n+1. Parseval gives ||P Q||²=||S||²≤C n³. Thus
 ||P'Q||₂/||PQ||₂≥c n log n.

Now modulate by high carrier L=4n and take v_c=P cos(Lx), v_s=P sin(Lx), ψ=Q. Both real candidates v have Fourier support 2n≤|k|≤6n, exactly inside original high band [.25R,.75R], while ψ supported |k|≤2n inside original full sphere. Pointwise
 |Q v_c'|²+|Q v_s'|²=|Q P'|²+L²|QP|²,
 |Qv_c|²+|Qv_s|²=|QP|².
At least one candidate v (depending on n) has
 **||ψ D v||₂/||ψ v||₂≥c log n→∞.**
This is valid with any normalization of v,ψ. Product Bernstein for ψv (bandwidth≤R) gives ||D(ψ v)||≤||ψv||; the triangle inequality then implies ||v Dψ||/||ψv||≥c log n−1 as well. All derivatives here are in original scaled D; other two spatial directions are zero. Thus neither norm inequality can have an R-independent constant even on the desired high tangent subspace.

## 3. Exact limitation and next consequence
The actual signed integral depends on |∫ψ D²(v²)|/||ψv||||Dv||, not either of these individual derivative product norms. The above construction does **not** estimate its growth: the large derivative weighted region may have very small unweighted v or Dv energy, and signs may cancel. In fact the general signed product lemma used by B02 has a different structure precisely to handle such zero-set behavior. Do not infer a counterexample to the full high-block contraction from this norm counterexample.

The easy square-completion approach via a globally bounded ||vDψ||/||ψv|| is now ruled out, so the next proof must exploit signed integral cancellation or actual stationary typicality, or construct an explicit true signed counterexample using the exact background optimizer from 6b52802. It is no longer justified to use ordinary Bernstein for each product factor separately. No experimental/model change. Gate D OPEN.
