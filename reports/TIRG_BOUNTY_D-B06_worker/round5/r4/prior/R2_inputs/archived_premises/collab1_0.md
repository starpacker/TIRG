# Independent B06 lower bound from genuine B-exclusive signed conditional readout

Companion to DIRECT_SHARED_COVARIANCE.md. The original common film is invariant under drive inversion; both measured sign and sign/playback posterior marks have conditional mean zero there. This gives an exact independent lower for the original B norms using the actual B third leg, without using H_A/H_B to define them.

Let S=Y_S be the frozen common noisy prefix or entire common film, V the vector of B-only original raw readout components (e.g. all real/imaginary third-leg exposures in physical units). m(S)=E[V|S], C(S)=Cov(V,V|S). Its original detector noise is independent of S and the physical path, so C(S)=Cov(X_Bexclusive|S)+Sigma_detector and C(S)>=Sigma_detector positive definite (known original noise matrix in the corresponding coordinates). No hidden marginal Gram inverse is needed.

For true U_B=E[sigma|Y_B], W_B=E[sigma epsilon|Y_B], set Z=(U_B,W_B)^T and

G(S)=E[ Z (V-m(S))^T |S ]
    = [ E[sigma V^T|S] ; E[sigma epsilon V^T|S] ].

The last equality is tower and each mark has conditional zero mean on S. Because V is an original B-exclusive readout independent noise added to the corresponding latent, the conditional covariance equals the corresponding true signed latent-signal mean. Conditional covariance Schur complement gives, exactly,

E[ Z Z^T |S ] >= G(S) C(S)^-1 G(S)^T.

In particular

p_B² >= E[G_1 C^-1 G_1^T],
J_B² >= E[G_2 C^-1 G_2^T].

These are *independent true original observed posterior lower bounds*, not inferred from A or the ratio H_A/H_B². The joint inequality also retains the comparison between their two signed directions. The global cross E[U_B W_B] is zero if the four-arm mixture is playback-symmetric (U time-even, W time-odd), but conditional cross terms at a particular S should not be discarded.

Equivalent variational certificate: for any S-measurable vector coefficient k(S),
p_B² >= E[2 k·G_1 - k^T C k],
and same for J_B; maximizing over exact k gives the expression above. Thus a frozen finite basis of k(S) estimated on authorized development data and independently certified signed moments under the fixed original protocol supplies a lower without needing an exact nonparametric conditional inverse. Choosing a fixed k and scaling it optimally recovers standard bounded witness inequality. Higher degree exclusive readout features can be added with conditional observed Gram and Gaussian Hermite corrections, but their actual integrability and conditional sampling uncertainty must be paid. Upper bounds require pricing the residual orthogonal to the chosen features; this lower theorem is not an independent upper.

This is a specific B06 handoff that aligns exactly with the A hidden q=c_B common component: the latter is G_1(S) and the observable conditional signed-direction lower uses its squared physical covariance normalized by C. This lets the independently estimated p_B and J_B use the same actual signed source without circularly defining them from A. No new sampling or reading sealed confirmation, no transfer from separately calibrated uniform field, no finite-box lower extrapolated to xi exponent. B06 remains OPEN.

