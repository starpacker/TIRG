# Actual joint high block: uniform volume contraction and <1% mean instantaneous unstable dimension
2026-12-30. Original fixed physical drive a=.18√3, actual stationary continuous M1, negative mass window −.234≤τ≤0. No new samples. Unlike individual shell contraction, this result treats the **entire simultaneous high block** |k|/R≥1/4 in its original Fourier sphere. It is not operator-norm contraction: a small subspace can still grow and carry collective feedback.

## 1. Actual joint symmetric Jacobian comparison
Let E be the simultaneous high block, K=−9D_sp², A=K+τ on E (strictly positive, min≥9/16−.234). The projected actual Jacobian's symmetric part B_s in original physical s units is
 B_s=−A−Π_E M_{ψ²/6}Π_E−T, T=a Π_E M_{D_sp²ψ}Π_E .
The active symmetric form follows by exact spatial integration by parts. Thermal multiplication is nonnegative and can be dropped for an upper bound, without treating active intershell terms separately. Thus B_s≼−A−T.

The number n_+(B_s) of nonnegative eigenvalues is at most the number of eigenvalues ≤−1 of A^(-1/2) T A^(-1/2), by congruence and monotonicity of positive index. Hence
 n_+(B_s)≤||A^(-1/2) T A^(-1/2)||_HS²
 =a² Σ_{k,l∈E}|(D_sp²ψ)^hat_{k-l}|²/(a_k a_l).
The actual real and conjugate-complex traces coincide. By Cauchy using zero extension of 1/a_k from E, each difference-frequency convolution Σ 1/(a_k a_{k-p})≤Σ_E a_k^-2. Also ∫|D_sp²ψ|²≤G in the original sharp ball. Therefore
 **E n_+(B_s) ≤ a² EG Σ_E a_k^-2.**
Use the inherited actual radial stationary bound EG≤[4.189+.234²/(4(1/18−a²/16))]/8+o(1)<.559 for large R. For the worst permitted τ=−.234, the Riemann limit V^-1Σ_E a_k^-2≤4π∫_.25^1 r²/(9r²−.234)² dr<.743. The block dimension/V→4π(1−.25³)/3>4.123. Directed rational interval check shows
 **limsup E n_+(B_s)/dim E < .00980 <1%.**
This is the simultaneous collective high-band instantaneous instability fraction in expectation, with original true active field and all cross-shell terms; not a statement all individual directions contract or the inverse energy is small.

## 2. Finite-volume high-band evolution: contraction of all sufficiently large tangent volumes
For any vector, weighted Young gives −⟨v,Tv⟩≤(1/2)⟨v,A v⟩+(1/2)⟨Tv,A^-1 Tv⟩. Thus
 B_s≼−A/2 + T A^-1 T/2.
For any m-dimensional orthonormal time-dependent subspace F⊂E, Ky Fan gives
 Tr_F B_s ≤ −(1/2)Σ_{i≤m} a_(i)+(1/2)Tr_E(T A^-1 T)
 ≤ −(1/2)Σ_{i≤m} a_(i)+(a²/2) G(t)Σ_E a_k^-1,
where a_(i) are ordered smallest high-block stiffnesses. The last trace bound follows by summing the actual full-band Fourier matrix elements over the other index and Parseval, not discarding offdiagonal couplings. This is a deterministic inequality for *any* time-dependent orientation F along the actual original trajectory.

Take m_R to be the number of original modes in .25≤|k/R|≤.35, about 2.7683% of E. For m≥m_R,
 V^-1Σ_{i≤m} a_(i)≥4π∫_.25^.35 r²(9r²−.234)dr+o(1)>.070,
 V^-1Σ_E a_k^-1 <1.184+o(1).
The actual time average of G tends to EG in each fixed finite R stationary ergodic law (nondegenerate confining diffusion); no exchange of R and time limit. If Y_t solves the entire projected high tangent equation Ẏ=Π_E b'(ψ_t)Π_E Y along the actual path, the derivative of log m-volume of any evolving m-frame is Tr_{F(t)} B_s. Uniform bound over orientation, integrating and taking supremum over initial unit frame, gives
 limsup_{t→∞} V^-1 t^-1 log||∧^m Y_t|| ≤−1/2(.070−.0972·.559·1.184)+o_R(1)
 <−.0028+o_R(1).
In particular for sufficiently large R, any m≥m_R volume contracts exponentially in the actual projected joint high-band (e.g. rate >.0027 V). It follows that at most m_R−1 Lyapunov exponents could be nonnegative when they exist. This is about the entire high block, not per-shell logs; the evolving frame may depend on all past. It does **not** certify a spectral gap of the largest singular value or give full tangent low→high→low return.

## 3. Arithmetic and scope
The check.mjs uses rational integer directed Riemann left sums on the monotonically decreasing integrands (r²/(9r²−.234) and r²/(9r²−.234)²), 4096 subdivisions, π upper 3.141593/lower 3.141592, actual geometric ball density limit, and exact rational final constants. It does not approximate actual law or sample Lyapunov exponents. Bounds concern limsup over sizes, not a finite R threshold. The high block omitted low κ<.25 still needs separate restoring and joint interactions, and even <3% high-band directions can retain collective hidden source memory. This narrows the actual joint high tangent obstruction; whether H_m couples to the remaining adverse sector and whether P(H_m)=O(1/V) are open. Gate D OPEN.
