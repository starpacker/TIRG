# Sign synergy is the actual sign-odd conditional dependence, not total A/B correlation

Companion to JOINT_SIGN_SYNERGY_TRANSFER.md. This gives a more specific criterion for the true joint increment δ without estimating two large arm-dependent A correlations separately.

Let S be the original shared noisy film, A the A-exclusive original detector data and B the B-exclusive data, under actual equal sign mixture. R drive inversion fixes S and A and maps B to RB (third leg sign reversal). Thus for every S, σ is conditionally fair, A's conditional marginal is the same in both signs, and the sign-conditioned joint law is conjugate under B→RB. All statements keep the original observed channels.

## Exact interaction and information difference

By the chain rule for conditional information and I(σ;A|S)=0,

I(σ;A|B,S)=I(A;B|σ,S)-I(A;B|S).                          (1)

The first term equals the average conditional A/B dependence in the individual original signs (equal by inversion). The second is the same dependence after sign mixing. Thus δ sign gain is driven only by **the loss of inter-camera dependence when drive signs are mixed**, not by total high A/B correlation. Conditional binary KL and Pinsker give

δ=E[(U_AB-U_B)²] <= 2 I(σ;A|B,S).

So an actual bound on the nonnegative signed information difference in (1) at p_B² xi^o suffices for full hidden c_B mark transfer. This is not a proposal to subtract two broad unrelated MI estimates; use a joint signed conditional criterion below.

## Exact posterior increment from the sign-dependent conditional A law

At fixed S,B, write prior r=U_B(S,B), let p_+(a|S,B), p_-(a|S,B) be actual conditional observed A-exclusive laws in the two sign arms. They use the real shared noise and B-exclusive readout, not hidden latent values. Let m0=(p_++p_-)/2, t=(p_+-p_-)/(p_++p_-). Then conditional mixture prediction is m_r=m0(1+r t), and

U_AB-r=(1-r²)t/(1+r t),
E[(U_AB-r)²|S,B]=(1-r²)² integral m0 t²/(1+r t).

Define triangular discrimination T_A(S,B)=integral (p_+-p_-)²/(p_++p_-). Because 1+r t>=1-|r| and |t|<=1,

E[(U_AB-r)²|S,B] <= ((1-r²)(1+|r|)/2) T_A(S,B)
                 <= (1-r²) T_A(S,B).                    (2)

Saturation r=±1 gives zero increment. Actual observed conditional densities are positive Gaussian mixtures at finite box, and no lower bound on them is needed. Under drive inversion p_-(a|S,B=b)=p_+(a|S,B=Rb). Thus T_A is a *single actual sign-odd conditional A prediction difference*, rather than two independent covariance errors. If p_+(a|S,b) is invariant under B-exclusive sign flip, T_A=δ=0 exactly even if A and B are strongly correlated within each sign.

Since the A conditional marginal given S is same in both signs, write p_±(a|S,B)=p_A(a|S) R_±(a,S,B). Then T_A=integral p_A(R_+-R_-)²/(R_++R_-), the true signed conditional dependence-factor change on reversal of B's odd leg. This expression retains the same S,B and same A density, not the invalid product baseline for full movies.

## Use actual Gaussian low signal conditional coupling to pay T_A

For the matched S,B, let the actual two sign-conditioned latent A-exclusive signal laws be coupled arbitrarily (mathematical coupling, preserve both conditionals). Their original additive Gaussian detector is unchanged. By convexity/data processing of triangular discrimination, T_A is at most the joint expectation of triangular discrimination of the two component Gaussians. This is <= E min(2,d²/2) where d is their whitened latent signal difference, as proved in WEIGHTED_CONDITIONAL_REPLICA.md. Hence the signed conditional A-predictive coupling need only be controlled under original mixture weight (1-r²):

δ <= E_{S,B}[(1-r²) E_coupled min(2,|X_A^+-X_A^-|_white²/2)].

This is a sufficient condition, not a proof of the size of the real coupling. The coupling must be between the two actual **conditional** sign-arm signal laws at the identical B and shared readout. A coupling of independent physical histories or of a passive Gaussian proxy will not certify it. It can be constructed per conditional history as a proof object, without new physical acquisition. At saturated B histories (1-r²) discounts the comparison, as it should. All measurements are original and no extra signal precision implied.

This gives a narrow actual B03/B06 observable target: conditional mirror of the A-exclusive prediction when only B's odd leg is flipped, with no charge-neutral total cross correlation requirement. Need real low-history dynamics/moment estimates or the exact weighted derivative/coupling to prove the critical budget. The even unmarked J² sector remains an independent constraint. Gate D stays OPEN.
