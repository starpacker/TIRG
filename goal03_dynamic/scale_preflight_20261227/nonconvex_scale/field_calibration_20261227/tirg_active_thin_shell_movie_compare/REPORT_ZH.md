# 实际主动钳制薄壳：global Q4 moments 与 high composite multi-time 弱比较

数学-only。继承 fn_field_active_thin_shell_moments/ACTUAL_ACTIVE_THIN_SHELL_QUARTIC_AND_COUPLING_ZH.md 的 actual physical clamped high SDE at x=0, safe shell c4−3.9366>0 等真实刚度条件。原 physical g̃=.02√3,ũ=1/3,V=R³,n=N_H/V。主动 clamped system 只作为 proof intermediate，不等同真实全耦合 active conditional μ，仍有 low flux。参考是相同 shell 的实际 interacting Gibbs，不是 Gaussian。

## 1. Uniform global moment hierarchy 无需投影 quartic Q6 sign

写 Z=∫y²,Q4=∫y⁴，physical generator ℒ with diffusion 1/V。前置严格 Lyapunov 给 E Z^m≤C_m n^m，L Q4≤−d₄ Q4+C n Z for margin d₄>0（constants absorbing factor 4），stationary E Q4=O(n²)。不假设 raw Q6 有耗散符号。

对整数 m≥1，

    ℒ Q4^m = m Q4^(m−1) ℒ Q4 + (m(m−1)/V) Q4^(m−2)||∇Q4||².
    ||∇Q4||²=16||P_H y³||² ≤16 ||y||∞² Q4 ≤16 N_H Z Q4.

最后一步是 finite Fourier exact evaluation bound，∑e_k²=N_H；noise scaling 1/V 正好给 n=N_H/V。于是

    ℒ Q4^m ≤−m d₄ Q4^m+C_m n Z Q4^(m−1).

用真 stationary Lyapunov 局部化/finite-R 高阶矩支付 generator test，Hölder给
    E Q4^m ≤ C_m n (E Z^m)^(1/m)(E Q4^m)^((m−1)/m),
从而 **E Q4^m≤C_m n^(2m)**（每个固定 m）。这不是 E∫y^{4m} 本身的点态矩 bound，特别未证明 raw true Q6=O(n³)；但对固定 low Fourier composites 已足够。

定义 Z_a=∫e_a y²,O_a=∫e_a yK' y,C_a=∫e_a y³。K'≤9, fixed phase |e_a|≤1；exact |Z_a|≤Z, |O_a|≤9Z, |C_a|≤√(Z Q4)。故任意固定 p≥1，

    ||Z_a||_p+||O_a||_p=O(n), ||C_a||_p=O(n^{3/2}).

实际被动 stationary high Gibbs 同样（strong convex concentration）。没有用高斯 Wick 替换主动。

## 2. Actual active-passive synchronized weak comparison

先前证明 zero-background actual stationary coupling with same additive noise，
    (E||y_A−y_P||²)^1/2≤C |g̃| n,
只需 passive strong monotone 与 clamped actual E Q4=O(n²)，不要求 active globally contractive。可通过 time-averaged joint coupling 得 stationary version；单时上界延伸到任意时刻的同一 coupling。

对任意 fixed Fourier charge a，quadratic composites difference L¹：
    E|Z_a(A)−Z_a(P)| ≤ ||y_A−y_P||_{L²prob,L²x} (||y_A||+||y_P||) ≤ C |g̃| n^{3/2};
O_a 同理因 K' op≤9。Cubic difference
    E|C_a(A)−C_a(P)| ≤ E||y_A−y_P||₂ (||y_A||₄²+||y_A||₄||y_P||₄+||y_P||₄²)
                       ≤ C |g̃| n².
因此按真实 passive scale normalize Z/O by n,C by n^{3/2}，各 normalized observable difference L¹ O(|g̃| sqrt n)，高 p moments uniform from §1。L¹→L² interpolation using L⁴ (θ=1/3) gives

    ||F_norm,A(t)−F_norm,P(t)||₂ ≤ C (|g̃| sqrt n)^{1/3},

uniform t (stationary coupling). For two normalized composites and arbitrary two times,

    |E_A[F(t)G(s)]−E_P[F(t)G(s)]| ≤ C (|g̃| sqrt n)^{1/3}.

因此**clamped actual high composite signed two-time arrow** normalized absolute ≤C |g̃|^{1/3} n^{1/6} (passive reference detailed balance ⇒ arrow zero)，uniform times including engineering h=.004. More finite bounded products similarly with moment interpolation Lp. This is genuine actual active convergence of these composite histories in thin shell, not merely weak-drive Gaussian expansion.

Limitations: the estimate gives weak observable difference, not decay rate of high memory, derivatives wrt background field, or total variation of entire high field. Actual full conditional invariant differs from clamped one via low flux; nonlinear generator and spectral gap of active remain unproved. Raw local pointwise six-point moment and true critical source normalization not paid. Thus cannot iterate this directly into Gate D. No new physics integration, no confirmation.
