# Keep fixed-arm B direction norm separate from the four-arm cross mark

The B06 worker's convention is authoritative for the final physical target: J_B²=H_B on the **known positive-drive** forward/playback binary mixture, p_B² from the four-arm unknown-drive sign classification. Several analysis handoffs use U_B=E[σ|Y_B] and W_B=E[σε|Y_B] in the equal four-arm mixture. Denote the latter actual norm J_cross²=E W_B², not an equality definition of J_B. This clarification applies to all current weighted estimates.

By tower conditional Jensen, E W_B² <= E (E[σε|Y_B,σ])² = (H_++H_-)/2=H_B, because the two original drive signs are related by exact space/sign inversion. Therefore every upper estimate using ||W_B||₂<=J_B is valid, and any independent lower bound on J_cross² is also a lower bound on the known-arm J_B². But neither equality nor comparable critical exponent follows without a separate fixed-arm relationship. Same for the plain playback mark E[ε|Y_B] and higher conditional history marks.

An exact independent *direct known-arm* Schur lower can also be used. Under the true positive-drive forward/playback mixture M_+, let V be the B-exclusive raw original readout vector, S the common original noisy film, w_+(Y_B)=E[ε|Y_B,σ=+], r_S=E[ε|S,σ=+]. The shared direction signal r_S need not vanish. Define m(S)=E[V|S,σ=+], C(S)=Cov(V,V|S,σ=+) positive definite due independent original noise, G(S)=Cov(ε,V|S,σ=+)=Cov(w_+,V|S,σ=+). The conditional posterior variance identity and conditional Schur complement give

H_B=E w_+² = E r_S²+E Var(w_+|S)
 >= E r_S²+E[G(S) C(S)^-1 G(S)^T].

This uses only original positive-drive data, no A/B ratio or stronger hidden observation. Its variational lower from any frozen S-measurable k is E r_S²+E[2 k·G-k^T C k]. Independent signed-moment and covariance certifications are required; no new physical data supplied by this formula. The original four-arm Schur lower for W_B remains valid via Jensen, but is not a substitute for the direct fixed-arm definition. Do not use any four-arm projected moment as an automatically equal positive-drive KL/posterior norm. In particular the true critical p_B, J_B, xi and clock still require independent physical proof.
