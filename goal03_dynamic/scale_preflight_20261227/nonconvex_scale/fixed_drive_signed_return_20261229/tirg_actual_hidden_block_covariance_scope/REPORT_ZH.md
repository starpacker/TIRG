# Scope check: exponentially paid block mismatch does not remove the original physical conditional covariance

Continuing original physical-forward hidden thermal block at real cut. The exact augmented formula pays a separately defined mismatch term in total variation O(e^{-cR³}) by the established hidden path sign estimator; this is not a statement that original instantaneous-state mismatch or original C+D is small. Here identify explicitly what covariance still contains and where single-arm conditional estimates legitimately apply.

Let ℓ_{σ,+}, a_σ=ℓ_{σ,-} pre-window kernels on physical-forward H block; b_σ=r_{σ,+}, r_{σ,-} post kernels. All exclude shared real cut readout (assigned fixed by Z). At given latent H define sign-random physical time even/odd marks
 A_m=σ(a_σ+ℓ_{σ,+})/2, A_n=σ(a_σ−ℓ_{σ,+})/2,
 B_m=σ(b_σ+r_{σ,-})/2, B_n=σ(b_σ−r_{σ,-})/2.
Their H-conditional means are exactly m_a,n_a,m_b,n_b in nested block decomposition. The law of total tensor covariance gives
 Cov_{H|Z}(m_a,n_b)=Cov_{σ,H|Z}(A_m,B_n)−E[Cov(A_m,B_n|H,Z)|Z],
and analogous other term. Binary conditional sign covariance of bounded kernels has TV≤1−d_I² (two sign differences each ≤2). Thus second correction exponentially small integrated, and expansion yields
  **Cov_{σ,H|Z}(A_m,B_n)−Cov_{σ,H|Z}(A_n,B_m)
       =½[Cov_{σ,H|Z}(σℓ_{σ,+},σ b_σ)
             −Cov_{σ,H|Z}(σ a_σ,σ r_{σ,-})].**
The original explicit saturation mismatch precisely accounts for the difference between this and the conditional-on-H mean covariance. No improvement in total C+D follows from changing analytic cut alone.

Each pair on the right uses opposite physical endpoints. Given actual central state X0 and s, left and right hidden segments/outside windows are independent by original Markov process; condition additionally on central noisy Z preserves independence (detector independent conditional on X0). Therefore each opposite-endpoint covariance can be collapsed by tower to covariance over (X0,s)|Z of the actual centered-frame window predictions, with hats denoting whole segment marginalized to center. This returns original-state cut residual in a time-marked representation. In particular no claim of reducing original physical C_o+D_o merely by taking wider hidden block.

Splitting that covariance by actual posterior sign at Z gives genuine one-arm conditional covariance over X0|Z,s and a between-sign rank-one term. Example for two sign-marked kernels A=σℓ_σ and B=σr_σ:
 Cov(A,B|Z)=Σσ πσ Cov(ℓσ,rσ|Z,σ)
   +π+π−(E[ℓ+|Z,+]+E[ℓ−|Z,−])⊗(E[r+|Z,+]+E[r−|Z,−]).
Subtract orientations with same factors; first is exactly the true conditional hidden C part, second D part. This validates where true same-sign high contraction/conditional gap may be used (within one arm), not in mixture across nearly disjoint signs. The between-sign term still carries direction through sign-averaged predictions. Independent actual hidden block classification does not pay it. The modified representation with m/n is useful because measured B even/odd projection prices finite visible polynomial pieces directly by p_B J_B and no longer requires estimating explicit δ kernels in that decomposition.

Hence the actual new bound is limited but concrete: original five-frame equivalent decomposition now consists of (i) paid V_o from collaborator, (ii) paid finite visible polynomial marked covariance given actual relative moment conditions, (iii) exponentially paid explicit mismatch via hidden block, and (iv) remaining actual hidden/nonpoly conditional marked covariance, which retains all original physical difficulty not yet bounded, including between-arm contribution. No added measurements. Gate D unchanged.
