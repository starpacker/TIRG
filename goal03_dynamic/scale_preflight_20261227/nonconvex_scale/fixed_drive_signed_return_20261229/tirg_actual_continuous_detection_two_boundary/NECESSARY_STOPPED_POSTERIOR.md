# Necessary continuous detection cost via actual stopped posterior innovation

Companion to the sufficient single-neutral-source bound in SYMMETRIC_SOURCE_CANCELLATION.md. This is a true *observed* direction posterior, with the entire history from the same continuously evolving physical trajectory. No independent block restart, no hidden observations, no data purchase. The auxiliary Gaussian readout-strength interpolation is a mathematical bridge over each real original frame and does not increase precision or record budget.

## Exact discrete posterior bracket

Under the equally weighted mixture M=(P+Q)/2 of the two true forward/reversed continuous observed record laws, let sigma=+1 or -1 label orientation and r_j=E[sigma|Y_1,...,Y_j]. Initial r_0=0. The groups Y_j may be individual frames or the original nonoverlapping five-frame blocks. The laws conditional on the same observed past are p_j and q_j. They come from their respective actual dynamics and filters, not a reset or artificial shared state. Write for each history

m_j=(p_j+q_j)/2, d_j=(p_j-q_j)/(p_j+q_j), h_j=integral m_j d_j².

With prior r=r_{j-1}, the true mixture prediction is m_j(1+r d_j), and Bayes gives r_j=(r+d_j)/(1+r d_j). The conditional martingale difference and bracket are EXACT:

r_j-r=(1-r²)d_j/(1+r d_j),
E_M[(r_j-r)²|history]=(1-r²)² integral m_j d_j²/(1+r d_j) <= 2(1-r²) h_j.

At saturated r=±1 the increment is zero. Thus H^{(n)}=E_M r_n² is the sum of exact brackets, and can be upper bounded by the sum of these discounted conditional one-block affinities. It is the actual long-movie direction posterior norm, which equals E_{P_n} r_n² by global time reversal of the observed record (for equally spaced original exposures). It need not equal n times one-block H. The pointwise cap does not need a lower density ratio even for nearly saturated pasts.

## Gaussian observed innovation identity: exact per-frame prediction cost

For frame j, let X be the actual whitened latent signal at that exposure, conditioned jointly on sigma and the entire *original observed* prefix. The readout is X+N, N independent standard Gaussian in the original real coordinates. On an enlarged mathematical space define U_lambda=lambda X+B_lambda, 0<=lambda<=1, with B independent standard Brownian detector noise. Its endpoint is the original observation. Conditional on U_1, the rest of the bridge is independent of X, sigma and the physical path; this follows from B_lambda-lambda B_1 independent of B_1 and X. Earlier completed bridges do not add information. Use the true prefix (including any earlier frames) and U_[0,lambda] to define r(lambda)=E[sigma|prefix,U_lambda], m_+(lambda)=E[X|sigma=+1,prefix,U_lambda], m_-(lambda) similarly. At saturation define the coefficient by zero. Let D(lambda)=m_+-m_-.

The mixture conditional mean m(lambda)=E[X|prefix,U_lambda] is the actual readout innovation drift. The Brownian innovation W_lambda=U_lambda-integral m d lambda is a standard Brownian motion in this observed filtration. To justify the posterior identity, the conditional likelihood of X is exp(U_lambda dot X-lambda |X|²/2). Both normalizer and signed numerator are backward heat-equation solutions; Itô ratio gives

dr(lambda)=Cov(sigma,X|prefix,U_lambda) dot dW_lambda
          = (1-r(lambda)²)/2 D(lambda) dot dW_lambda.

For finite boxes finite second moments suffice by localization; on lambda>0 the Gaussian likelihood damps any fixed exponential linear tilt, and the bounded posterior admits the L² martingale limit at lambda=0. Equivalently approximate X by bounded variables and use the square-integrable observation filter identity. The mixture probability, not either isolated sign arm, defines all expectations.

Concatenating the bridges for successive original frames yields the exact identity

H^{(n)} = (1/4) Σ_{j=1}^{n frames} integral_0^1 E_M[(1-r_j(lambda)²)² |D_j(lambda)|²] d lambda.       (1)

Neither the whitened predictor difference nor its time history may be evaluated under an added true hidden state. No singular division by a small sign probability is required: the integrand is 4 |Cov(sigma,X|original prefix, readout bridge)|². Original detector noise for each frame is used exactly once.

## Stop before substantial orientation detection

For a fixed 0<gamma<1, stop the continuous observed posterior martingale at its first |r|=gamma across all frame bridges (or record end). Its paths are continuous within and across the concatenation; completed endpoint is next bridge prior. Let tau_gamma be the hitting time, define the stopped cost

E_gamma(N)=(1/4) Σ_{j<=N frames} integral_0^1 E_M[1_{(j,lambda)<tau_gamma}(1-r²)² |D_j(lambda)|²] d lambda.

Optional stopping and (1) give E_M r_{tau_gamma wedge N}²=E_gamma(N), hence Pr_M(tau_gamma<=N)<=E_gamma(N)/gamma². The endpoint total variation equals E_M|r_N|. On the event of no hit, |r_N|<gamma; more sharply E|r_N| 1_nohit ≤sqrt(E_gamma(N)) by Cauchy, while on hit it is <=Pr(hit). Therefore

TV(P_N,Q_N) <= sqrt(E_gamma(N))+E_gamma(N)/gamma².      (2)

This condition is sufficient for a necessary detection cost, even when large predictive discrepancy is allowed *after orientation has already become distinguishable*. With a fixed target success 1-eta (equal priors), TV≥1-2eta, so E_gamma(N) must exceed the positive root of sqrt(e)+e/gamma²=1-2eta, squared appropriately: e≥[gamma²/2*(sqrt(1+4(1-2eta)/gamma²)-1)]². For gamma=.5 and eta=.1, e≥approximately .1156 (exact expression above).

If the actual pre-detection cost per original five-frame block is bounded by K_xi H, K_xi=xi^{o(1)}, uniformly in the number of preceding observed frames up to the target length, then E_gamma(N)<= N_blocks K_xi H, and any fixed target success requires N_blocks >= c_eta,gamma/(K_xi H). Together with the sufficient c=a+b negative norm from the sister theorem, the true continuous record detection cost would equal H^{-1} xi^{o(1)} blocks, without assuming independence or whole-system fast mixing. Clock scaling and independent xi,z remain separate.

## Scope and remaining physical input

Equation (1) is exact and (2) rigorous, but the uniform pre-detection bound for actual M1 is not implied by one-block H. In particular history can act as side information. The needed object is an averaged, not pointwise, true conditional covariance between orientation and the next original whitened signal, only while direction is uncertain. Physical routes: use true signed low-history filter response with actual camera conditional projection and retain J² competition; or prove a sharp sector-specific memory bound. An ordinary stationary moment bound on the signal or a comparison Gaussian path alone is insufficient. No change to original h/drive/observation budget, no sealed data, no Gate D pass.
