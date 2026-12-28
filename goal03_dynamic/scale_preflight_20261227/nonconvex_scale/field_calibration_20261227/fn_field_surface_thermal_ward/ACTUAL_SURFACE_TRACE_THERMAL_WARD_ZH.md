# 真被动 Gibbs：外 cutoff 面积迹与 r/u 项的联合有号 Ward

Mathematics only. No new physical trajectories or changes to original M1 camera/h=.004. Continues exact high+low gradient trace in tirg_outer_trace_surface, fn_field_high_mixed_schwinger. This section gives exact finite-R interaction formula for physical parameters where Gibbs is integrable; supplementary asymptotic estimates require strictly positive fixed r and fixed u=1, not nonconvex physical critical family r_R,u_R. No Gate D claim.

## 1. Actual joint scalar covariance expression

Let a be one sign of power mode i, j other, W_a=(S_j−P_j)X_{−a}. B_R full retained ball, T high shell, I_a={t∈T:a−t∈B_R}. Define κ_k=K_k+r, Q_k=(φ²)_k, C_k=(φ³)_k, (MC)_t=Σ_{l∈B_R,t−l∈B_R}X_l C_{t−l}. No truncation of intermediate Q. True Gibbs scalar Ward δ gives, for any p retained and F polynomial,
    κ_p μ[X_p F]=μ[∂_{−p}F]−(u/6)μ[C_p F].
This identity doesn't require κ_p positive; dividing needs κ_p≠0 (for high weights, κ_p>0 if high conditional convexity). In raw centered low power:
    A_ij=Cov(S_i,S_j)=E W_a X_a,
    E W_a C_a = −6κ_a A_ij/u, u≠0,
where derivative of W_a w.r.t X_{−a} is f_j of mean zero. S complex conjugation reflection ensures real expectations. The latter equality *does not divide by* κ_a, hence may hold even κ_a negative. 

The exact already-paid combined trace contribution for this component =−n_out(a) A_ij. Remaining non-G terms in root high V coefficient:
    R_a=r Σ_{t∈I_a} μ[W_a X_{a−t} Q_t],
    U_a=(u/6) Σ_{t∈I_a} μ[W_a X_{a−t} (MC)_t].
For large R t−a high-ish, not a low slot of W, use unconditional SD. Let w_t(a)=1/κ_{a−t}, B_a=Σ_{t∈I_a}w_t(a). Exact derivatives ∂_{t−a} Q_t=2X_a, ∂_{t−a}(MC)_t=C_a+3Σ_{l∈B_R,t−l∈B_R}X_l Q_{a−l}=4 C_a−3Cmiss_a(t), where Cmiss_a(t)=Σ_{l∈B_R,t−l∉B_R}X_l Q_{a−l}. Thus

    R_a =2r B_a A_ij −(ru/6) Σ_t w_t E[W_a Q_t C_{a−t}],
    U_a =−4κ_a B_a A_ij −(u/2) Σ_t w_t E[W_a Cmiss_a(t)]
          −(u²/36)Σ_t w_t E[W_a C_{a−t}(MC)_t].

The missing l cone is independent of a apart from shifted charge and t mask/weight. Apply another exact SD (when κ_l≠0; if κ_l=0 do not divide, keep original term):
    E W_a X_l Q_{a−l}=κ_l^-1(E[(∂_{−l}W_a)Q_{a−l}]+2 A_ij−(u/6)E[W_a C_l Q_{a−l}]).
Let D_a=Σ_t w_t Σ_{l∈B_R:t−l∉B_R}κ_l^-1. Combining this one trace+thermal block, exact coefficient

    [−n_out(a)+(2r−4κ_a)B_a−u D_a] A_ij
    −(ru/6)Σ_t w_t E[W_a Q_t C_{a−t}]
    −(u²/36)Σ_t w_t E[W_a C_{a−t}(MC)_t]
    −(u/2)Σ_t w_t Σ_l^miss κ_l^-1 E[(∂_{−l}W_a) Q_{a−l}]
    +(u²/12)Σ_t w_t Σ_l^miss κ_l^-1 E[W_a C_l Q_{a−l}].                  (1)

No signs inferred for last four terms. The real b,c antisym trace takes twice coefficient difference (a=b versus a=c, sign from f_c∇f_b−f_b∇f_c), hence common covariance factor. All other original mixed terms still retained, including weighted low divergence, low derivative G and conditional centralization, true finite-gap propagation and score endpoints. Formula (1) makes explicit where actual cancellation could occur; neither bare independent scalar covariance nor mere trace geometry proves it.

## 2. Fixed positive-r,u only: explicit contracted coefficient cannot cancel leading area coefficient

Here r>0,u constant, T fractional shell ηR≤|t|≤R, a fixed. B_a=O(R). D_a=O(R²) (sum high weights O(R) times full κ^-1 trace O(R)). But difference D_b−D_c=O(R): t masks differ by outer boundary O(R²) with each t weight O(R^-2), inner l sum ≤O(R); on common t, |w_b−w_c|≤O(R^-3) from rate difference O(R), N_T=O(R³), inner O(R). Thus *even the explicit O(R²) missing contraction is common across powers*. Together (2r−4κ_a) B_a difference O(R). With root result n_out(c)−n_out(b)=−π(√5−√2)R²+O(R), coefficient of actual A_bc in (1) is area-leading, unchanged by these contracted thermal terms. This does not prove total pairing nonzero, since all remainders remain and A_bc may vanish with R. Additionally physical critical r_R may be negative/renormalized O(R²), u_R may scale R, in which case NONE of the O(R), O(R²) coefficient comparisons in this section automatically transfer. Exact (1) remains subject to κ nonzeros.

## 3. Actual remainder scale in one first high-V block at fixed r,u>0 (absolute, not relative)

Moment bounds all under actual full strongly convex passive μ, Hess≥diag κ. For real centered F, BL applied to F² plus BL to F yields
    (E F⁴)^(1/2) ≤ (2+sqrt5)(E|κ^-1/2∇F|⁴)^(1/2),
by solving x²≤y²+4xy (x=√EF⁴,y=√EΓ(F)²), and complex version by separate components with fixed constant. All linear Fourier and local φ subGaussian under tilted Hess lower. Fixed low W and derivatives uniform Lp. Raw ||Q|| over retained coordinates has Lp≤O(R) by ∫φ⁴; ||C|| Lp≤O(R^1.5) by ∫φ⁶. Sup φ Lp=O(√(R log R)) using deterministic trigonometric Bernstein grid (grid spacing c/R, O(R³) points, derivative sup ≤const R sup; union subGaussian tails). Consequently first remainder in (1) O(R^.5) by w≤CR^-2, CS over t and low W Hölder. Second O(R^1.5√log R) via ||MC||₂≤||φ||∞||C||₂ at each state.

Third derivative remainder: only finite l supporting W, t missing condition forces t within width |l| of outer cutoff: weighted t sum ≤O(1+|l|), hence at fixed l O(1). Q_{a−l} L2 ≤O(R) (zero-charge disconnected), so O(R). 

Fourth remainder: swap sums; for l∈B, weighted t count over t−l∉B ≤C(1+|l|) by outer strip lattice count and w_t≤CR^-2, including |l| near R. Weight w_l=(1+|l|)/κ_l=O((1+|l|)^-1). True charged Fourier moment from above weighted L4 BL inequality:
    ||Q_k||_4² ≤ C Σ_p 1/(κ_p κ_{k−p}) ≤ C/(1+|k|), k≠0,
using true zero mean by translation and 3D discrete convolution (split near p=0,k, and tail). For C_l, mean zero by global sign, derivative 3Q,
    ||C_l||_4² ≤ C [R²/κ_l +log(2R)],
where Q_0=Z L4=O(R), and convolution Σ_p(1+|p|²)^-1(1+|l−p|)^-1=O(log R) uniformly by same split. Therefore l≠a contributes bounded by ||W||₂ [Σ w_l||C_l||₄²]^.5 [Σ_{l≠a}w_l||Q_{a−l}||₄²]^.5, O(R^1.5√log R). For l=a, Q_0=EZ+(Z−EZ) and actual BL L4 yields ||Z−EZ||₄=O(1) from Σκ^-2 finite; disconnected EZ E W C_a exact low Ward ∝ R A_ij with bounded outer weight, centered term O(R) via ||C_a||₄=O(R). Thus this block's non-contracted remainders are o(R²) absolute at fixed positive r,u. **This does not control relative to area times covariance if A_ij itself decays**, nor establish any critical exponent. It does not pay actual weighted-divergence residual or time propagation. Under critical physical scaling, the moment and κ estimates fail without new assumptions. The independent physical p_R and signed Jp relative criterion remain unpaid.

No numerical samples, no calibration transfer, no new confirmation. This exact symbolic Ward is the result.
