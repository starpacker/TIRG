# R5 高-only Gaussian Poisson 逆 trial：实际中心源的静态名义缩小
原独立共轭场/质量校准真被动连续参考，不是原MH。没有新物理购买、时间箭头/确认、Phase04或任何真实动态轨迹。固定旧shell χ̂、energy w、两原数学Sobol规则和简单OU-only projected primal b；此次新增仅通用数学trial，均值/矩未认证。

## 1. 真实完整源中心保持与变换符号
原 a=Rχ=Q(F_g−Lχ̂−bbar U_x)，b=R0∈Q。设 extra y-only neutral ψ，加入χ̂，a'=a−Lpψ=a+Aψ；P Lpψ=0由条件Gibbs自伴，故仍严格中性条件中心（真实bbar情形）。设v=−ψ，a'=a−Av；则
    <a,Tb>=<v,b>+<a',Tb>,
其中 v 不需严格Q中心，因为b Q，Av Q；T=Q A^-1 Q。即原 C+signed residual 转成 C−Eψ b+新残差，不改变目标。W为原简单primal完整Gaussian control后的flux，b=div_μ W，故修正 −Eψ b=E∇ψ·W 的 Gibbs 分部弱表达完全等价；两数值版本都记录不按表现选。若以后两侧均加 v,u，则 <a,Tb>=<a,u>+<v,b>−<v,Au>+<a',Tb'>，保留符号。立方群Hodge结构与原投影仍成立，ψ built from all neutral triad/5-tuple same rotational coefficients, x不参与。

## 2. Gaussian inverse 无需逐项枚举N⁵
先前明确高Wick分解，x-averaged a0(y)=I3(E_x h3(x))+u/6 I5(f5)，高2及高4因x奇消失，高3 kernel h3avg显式。定义 L_G,high 负自伴，ψ3=−A_G^-1 I3，通过每中性三元Σλ精确分母。ψ5=−u/6 ∫ P_t I5(f5)dt。对于 z=e^{−λt}y 和 s_t=s e^{−2λt},
    P_t I5(f5)(y)=K5(z)−10 Tr_{s_t} f5(z)
（最后三次trace无高线性项）。Tr同上级报告的pair contraction formula，K5=Σ C_p(z) (z³)_−p。梯度由稀疏p=q+l与FFT求：
    ∂/∂ z_-k K5 = 2Σ_l c(-k,l) z_l (z³)_{k-l} + 3Σ_p C_p(z) (z²)_{k-p}.
在真实正交Fourier表示共轭映射保留梯度norm。有限 quadrature trial 对所有系数仍合法，只需 Lpψ 实际精确，不要求解析积分已收敛。
因 degree5 rate sums=9 integer Ksum+5m，s=e^{-9t}，weight s^(5m/9−1)，固定Gauss–Jacobi规则的数学 scalar 检验覆盖0..125所有整数。n8/12/16/20/24的max relative inverse error .42877/.04249/.001276/1.209e−5/3.550e−8；按预冻结≤1e−6规则自动选择24，与任何系数及结果无关。该浮点scalar误差尚未 directed；若要严格，可认证一维节点weights与整数多项式矩，Gaussian L2 leftover≤ε||degree5||₂，L4 hypercontractive factor3^(5/2)。本轮实际 L_Gψ5 由有限和每项semigroup导数−Σw ∂t P_tI5精确计算（含trace s_t derivative），不拿scalar误差当实际generator误差。真实
   L_pψ = L_Gψ + (b_p+(K+m)y)·∇ψ，
   b_p+(K+m)y=(m−r−(u/2)(S+x²))y−(u/2)x(y²)_high−(u/6):y³:_high.
匹配mass自洽使ℓ=m−r−uS/2很小。真实δL仍须实际矩认证，不能假设为零。

## 3. 两旧数学规则、固定 ψ 之结果
原R5 r=-1.9815948315247183,u=5/3,g=.01549193338482967,N=515, m=2.9078145815721927。固定旧beta/w输入，trial协议SHA在 PRECOMMIT 文件，原两规则各512静态已知密度节点。Fixture解析梯度FD≤3.22e−16，semigroup dt FD≤9.36e−11。无拟合新函数参数，仅通用OU inverse rate和原数据定系数。两root旧 Rχ RMS精确重现；simple projected b保持（旧root报告不同control均值，不因符号追逐选择）。同时记录直接未中心 R_w=F_g−Lχ̂−w Ux+w′，它Q后的精确a_w与真实a误差已有strict bbar bound，未假装当前未中心norm严格。

| old mathematical rule | Rχ old | Rχ cubic only | Rχ cubic+quintic | R_w old | R_w cubic+quintic |
|---|---:|---:|---:|---:|---:|
|0|1.679076|1.602164|1.279101|1.679724|1.280241|
|1|1.645175|1.473162|1.008194|1.646866|1.009059|

即真实已知密度的nominal source shrink 23.8%/38.7%，非抽取单一根。两个规则固定simple projected b的 direct修正新signed区间：
root0 [-.190717,-.069190],[-.290165,-.166704],[.307219,.428971]；
root1 [-.178438,-.093933],[-.248918,-.164053],[.274360,.374775]。
weak correction版本对应root0 [-.189044,-.067517],[-.290174,-.166713],[.305993,.427745]；root1 [-.177565,-.093060],[-.247523,-.162657],[.274653,.375067]。均名义排零，弱/直接修正最多差约.0017（已知密度静态积分差而非真物理不同）。原未新增trial的该simple诊断也6/6，故本次价值是减少source residual和证书不确定性，不重复宣称新的物理通过。

小固定prefix32数学fixture用于解析inverse/δ控制（非独立积分）：Gaussian逆 a0 miss RMS5.91e−11/6.68e−11，δLpψ35 RMS .08973/.17374，∥∇ψ35∥ RMS .06434/.07162，表明dominant y-only Gaussian chaos确实移去且非线性generator mismatch未恶化到原source规模。全规则 Rχ/R_w上表为主数值，不以prefix挑trial。
独立纯Gaussian代数 preflight of explicit x-part R̃−a0：高2/3/4/5 variance root0 .923053/.037649/.402966/0，root1 .927036/.037599/.404232/0，Gaussian RMS约1.168/1.170，mixed L4 envelope2.38645/2.39092。新同Gaussian density p6 strict2.305636（协作者）的插值若这些矩 directed，则 explicit 部分预期2.25017/2.25443（不含δLpψ及bbar）；同旧全源3.3869/3.4941改善。仍不是严格实际 residual 上界，需要更紧积分/flux。

## 4. 不依赖 L2 residual 的 exact H^-1 Hodge 结构（下一步）
取 δμ=-div_μ 为Gaussian/Gibbs adjoint，A=δμ∇。a'=δμ(F) 的原flux为 (C_y+∇ψ, β0−bbar) 其中C_y=β_y+∇χ̂。定义 Gaussian high potential φ_G=A_G^-1 δν C_y（纯 cubic），C_s=C_y−∇φ_G 为Gaussian divergence-free。真实正交实坐标 λ_i 对角，C_s,j=Σ w_{j;ik} y_i y_k，w_{j;ik}=w_{j;ki} 且三元 λ_j w_{j;ik}+λ_i w_{i;jk}+λ_k w_{k;ij}=0。线性antisymmetric 2-form
   B_{ij}(y)=Σ_k [2(w_{j;ik}−w_{i;jk})/(λ_i+λ_j+λ_k)] y_k
满足 δν B=C_s（展开 quadratic coefficient；constant trace 因中性空间平移无固定非零向量而零）。真实 δμ δμ B=0（antisymmetric mixed partial and gradient），故可从高flux减去δμ B：
   F_y=∇(φ_G+ψ)+(δν−δμ)B，
即 F^H_j=−Σ_i ΔG_i B_{ij}, ΔG=∇U−Λy。中性Fourier triad实现可直接用c differences，因gradient φ_G 与 χ̂的完全对称c在差中抵消。
进一步用**原已冻结** bbar high energy conditional control q(x,y)（A_y q≈β0−w）的混合2-form B_{i0}=∂y_i q、B_{0i}=−∂y_i q。其真实散度分量：
   (δμ B)_0=A_y q,
   (δμ B)_j=−δ_{μ,x}∂y_j q.
减去这 true solenoidal flux 保持同一 a′，得到
   F_y=∇(φ_G+ψ)+(δν−δμ)B_high+δ_{μ,x}∇_y q,
   F0=β0−bbar−A_y q=Q(β0−A_y q−w).
这里 δ_{μ,x}h=−∂x h+U_x h；q为已有shell energy系数时∇q=2(c+d x²)y, ∂x∇q=4d xy。故高flux完全可计算多项式，无 bbar derivative；低flux精确Q且 ||F0||≤||β0−A_y q−w||。若ψ=−φ_G，高gradient项消失。由能量双对偶：
    ||a'||_{A^{-1}}² = sup_f (2E F·∇f−E||∇f||²) ≤ E||F||²。
更有完整 Schur high+centered low derivative 结论，F0 条件中心抵消任何p(x)导数；无需全局gap。对另一已构造b=−div_μ G，可同向量 Gram给 0≤T_Z≤E〈F_i,F_j〉matrix，保留有符号 cross，而非两侧L2范数乘积。需实际多项式Gram和严格Q低残差预算，不能把H^-1估计伪称证书。

另一未来方向 x-dependent neutral trial v(x,y)：低 p′(x)=−E(∂xv|x)严格保证 P A(v+p)=0（对test φ(x) Dirichlet积分）。修正〈v+p,b〉=〈v,b〉，而 a′=Q(a−Av)+E(∂xv|x) Q Ux，无需p″。同原bbar Jensen high generator控制可近似这个低flux，误差²≤E[(B0+B1x²)(∂xv−A_yq_v−w_v)²]。可处理当前显式x奇的high2/high4剩余，必须独立数学开发后评估两个旧规则。未共同完成该额外试验时不得将它并入结果。

结论：数学机制和静态名义收缩有实质增量，但真实Gibbs矩、实际active电影/θ尺度律仍未证明；原Gate D不变。
