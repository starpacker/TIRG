# R164 — Joint true conditional field/gradient thermal matrix in the collective amplification regime

31 December 2026. Original zero-field, fixed-drive M1, unchanged sharp sphere and physical clock. This is an actual joint stochastic constraint on the same adaptive rank-one hidden uncertainty used in R163, now retaining all diagonal and off-diagonal pairings of the local observed conditional field and its physical gradient. It directly includes the variable driving the active-gradient force. We do not assume Gaussian latent fields or initiate any physical integration or confirmation. The original deep collective drift is still undecided.

## 1. True energy budget pays the *weighted* spatial gradient of the conditional mean

Use exactly R163's notation: M=(I−sK)^−1, s=.12, G=I−sK, d=X−m, w=M d, B(y)=E[w(y)^2|G_t], Z=V E<d,Md>, b_0=E∫B. The R153 pointwise signed square, retained for the true secant from m to X, gives

    D_M/V ≥ d_s E<Gw,Kw>
          + α E∫(m²+m d+d²/3)w²
          + ζ E∫_0^1 ||w ∇m−c_s∇G w+θ w∇d||² dθ,

    d_s=9−6a²/s=4.14, α=(1−4s)/6, ζ=s/6=.02, c_s=6a/s.

This is the same genuine D_M=V E[β||d||_M²−<Md,b(X)−b(m)>] from the conditional hidden energy equation, not an auxiliary Gibbs form. For vectors A=w∇m−c_s∇G w and C=w∇d,

    ∫_0^1|A+θC|²dθ=|A|²+A·C+|C|²/3≥|A|²/8+|C|²/24.

Therefore the previously discarded real square yields

    H_grad := E∫ B |∇m|² = E∫|w∇m|²
      ≤ (16/ζ+2c_s²/d_s) D_M/V.                           (1)

Indeed split w∇m=A+c_s∇G w and use ||∇G w||²≤<Gw,Kw>. Together with R163's H=E∫m²B and C4=E∫B², the **same true amplified interval I** with inf_I Z→∞ obeys

    average_I [H+H_grad+C4]/(D Z) ≤ constant.              (2)

The bound is volume-uniform (its coefficient need not be small). It prevents illicitly factoring the conditional mean gradient from the adapted hidden variance.

## 2. Exact thermal covariance matrix of the local conditional field/gradient

At each spatial y define the deterministic 4×N real evaluation map L_y v=(v(y),∂_1v(y),∂_2v(y),∂_3v(y)). The vector of *actual* observed conditional field and its gradient is a_y=L_y m. For any fixed positive semidefinite real 4×4 matrix Q, define

    H_Q=E∫ B a_y^T Q a_y.

By (2), its average relative to D Z is bounded uniformly over ||Q||≤1. Because the original retained sphere contains full sine/cosine pairs and is symmetric under cubic-axis permutations,

    T_R := L_y L_y^T = diag(N, n_2/3, n_2/3, n_2/3),
    n_2=∑_i |physical k_i|²,

independently of y. Moreover ||L_y||²_op=N, and ∫L_y^T Q L_y dy≤||Q||(I+K)≤2||Q||I. In the original volume convention,

    2D T_R → (8π/3) diag(1,1/5,1/5,1/5).

The exact thermal covariance coefficient of a_y is 2D L_y(I−R)^2 L_y^T, where R=E[U|G] for the actual adaptive rank-one U. The lost term 2D L_y(2R−R²)L_y^T is retained in the identity, not discarded by assuming independence.

## 3. All rank-one noise losses still vanish at the principal collective scale

The actual R163 conditional B dynamics is unchanged:

    dB = [2 E(w M b(X)|G)+2D <M e_y,S M e_y>]dt
          −2 sqrt(2D) z_y·dW',
    S=2R−R², |z_y|²≤B r(y), ∫r≤||M||².

Set ℓ_Q(y)=tr[Q L_y S L_y^T]≥0. Since S≤I and tr S≤2, ∫ℓ_Q≤4||Q|| and pointwise ℓ_Q≤2N||Q||. Hence

    Loss_Q:=2D E∫B ℓ_Q
        ≤2D||Q|| sqrt(8N C4).

The exact Itô cross pairing between the quadratic local conditional mean and B is

    Xc_Q=−8D E∫a_y^T Q L_y(I−R) z_y.

Using ||L_y||²=N, Q²≤||Q||Q, |z_y|²≤B r and ∫r≤||M||² gives

    |Xc_Q| ≤8D sqrt(N||Q||) ||M|| sqrt(H_Q).

Divide both bounds by D Z. By (2), DN uniformly bounded and inf_I Z→∞, their averaged relative size tends to zero, **uniformly for all Q≥0 with ||Q||≤1**. The local hidden covariance's own martingale quadratic variation was already shown to vanish at this scale in R163. Thus even if Q is chosen after identifying the relevant signed active/thermal field gradient combination, the rank-one stochastic terms cannot remove the leading direct visible thermal matrix.

## 4. Joint conditional drift matrix inequality — same long path, no separately favorable marginals

The actual mixed drift is

    F_Q = 2 E∫B a_y^T Q L_y hat b(X)
            +2 E∫(a_y^T Q a_y) E[w (M b(X))|G_t],
    J_Q = 2D E∫(a_y^T Q a_y)<M e_y,S M e_y> ≥0.

The first term includes all real conditional cubic/active terms in the observed mean field; the second includes them in the hidden variance's true dynamics. Exactly by the product Itô rule,

    H_Q'=F_Q+J_Q+2D b_0 tr(Q T_R)−Loss_Q+Xc_Q.               (3)

Choose one shortened interval I' of I, retaining at least 3/4 of its length, with endpoint (H+H_grad)/(D Z) uniformly bounded, possible by (2). This single endpoint works for every PSD Q with bounded operator norm. Since Z'/Z≤2β+2p_*/Z and H_Q≥0, the derivative quotient H_Q'/(D Z) minus 2β H_Q/(D Z) has nonpositive limiting averaged upper, just as R163. As b_0/(D Z)≥1 and J_Q≥0, (3) therefore proves the simultaneous condition

    limsup average_{I'} [F_Q/(D Z) − 2β H_Q/(D Z)]
         ≤ −(8π/3)[Q_00+(Q_11+Q_22+Q_33)/5]                 (4)

for all Q≥0. The o(1) in the corresponding finite-box statement is uniform over ||Q||≤1, by the shared endpoint and (2). Equivalently the maximal eigenvalue of the averaged real symmetric matrix representing the left-side linear functional in Q, plus (8π/3) diag(1,1/5,1/5,1/5), is ≤o(1). This matrix statement does not require convergence of the individual drift matrix entries. For Q selecting only the local field one recovers R163. For Q selecting all three gradients the thermal price is 8π/5; for the full identity Q it is 64π/15. Off-diagonal Q also imposes the true signed mixed response constraints. These are conditional actual mean and hidden-variance covariances on the *same* true selected long time interval.

## 5. What remains

Any putative collective low-state amplification under original M1 has to supply this full signed visible thermal matrix using the joint conditional drift, not adaptive removal of the visible thermal bath. Yet F includes physically real diffusion (which can dissipate this direct thermal input) and nonlocal projected cubic and active-gradient terms. No joint lower or incompatibility with (4) has yet been established at β=.15625/.234. A noncritical process also satisfies its own thermal balance; thus the thermal matrix alone does not distinguish a diverging collective profile from a bounded one. This is a genuine new necessary-condition matrix, not a no-go theorem or PASS.

The accompanying exact rational finite-dimensional algebra check independently verifies the R163 covariance/cross identities on three different evaluation vectors, 12/12 checks. It exercises arbitrary rank-one posterior projections, not the actual physical simulator or new data. No changes of model, drive, protocol, or confirmation access.
