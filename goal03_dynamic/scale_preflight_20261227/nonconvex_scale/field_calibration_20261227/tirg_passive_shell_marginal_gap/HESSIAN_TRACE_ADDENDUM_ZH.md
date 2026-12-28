# 被动薄壳 marginalization 的真实非局域 Hessian correction 有 density 价格

沿用 REPORT_ZH.md。已消去 safe band B rank b，保留 safe modes A 和其他 fixed low x，normalized physical V=R³, field Ψ=x+y+z。对于 y coordinate i∈A,

    ∇_z U_i = (ũ/2) P_B M_{Ψ²} e_i,

因为 quadratic 在不同 Fourier sets 对角。设 actual conditional G operator: A→B columns ∇_z U_i，conditional Witten D_B≥cI。真实 covariance correction matrix

    C_{ij}= V Cov_{z|x,y}(U_i,U_j)
          = E_{z|x,y} <G_i,D_B^-1 G_j> ≥0.

矩阵 Loewner C≤c^-1 E G*G，不是把 D_B 换成 scalar，只作严格 bound。Exact effective Hessian

    Hess_y Ueff=(K'_A+r̃) + (ũ/2)P_A M_{E[Ψ²|x,y]}P_A − C.

第一部分依然局部 multiplication；真正非局域减项 C 明确。由 rank and trace Jensen, for p≥1,

    Tr C ≤ (ũ²/(4c)) b E_{z|x,y}∫ Ψ⁴,
    ||C||_{S_p} ≤ (ũ²/(4c)) b^(1/p) E_{z|x,y}(∫|Ψ|^(4p))^(1/p).

证明 G=(ũ/2)P_B M_{Ψ²}P_A，GG*≤ũ²/4 P_B M_{Ψ⁴}P_B；Tr(GG*)^p≤(ũ²/4)^p b∫|Ψ|^(4p)（eigenbasis Jensen，边界 Fourier 投影 diagonal density b）。Schatten norm triangle + matrix positive order 得上式。No Gaussian.

在 x=0 joint A+B 都 safe 时，原 true high Gibbs local Ψ moments uniform from strong convexity, marginalizing y 再积分上式可得

    E_y Tr C/V=O(b/V),    (E_y ||C||_{S_p}^p/V)^(1/p)=O((b/V)^(1/p)).

Thus true nonlocal Hessian correction after deleting a thin shell has an explicit normalized trace density price. It does not assert pointwise operator norm small (rank small may still carry large op norm), nor accumulated corrections vanish; sum of normalized trace prices can be finite order one. For fixed shift S, normalized ||[C,S]||_p≤2||C||_p is small per shell but not the stronger q/R modulus needed after summing. To continue Schatten bootstrap after actual marginalization requires control of Ueff'''[w] rather than Hessian C alone; previous exact third derivative contains derivatives of these conditional covariance/Poisson terms. Dynamic memory and original active stationary remain independent. No new physical sampling, Gate D not passed.
