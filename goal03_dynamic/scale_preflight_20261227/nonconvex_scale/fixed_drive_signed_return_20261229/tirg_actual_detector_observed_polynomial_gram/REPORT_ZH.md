# 原观测 Gaussian noise 给 fixed-degree observed Gram 下界：区别 latent Gram

原 actual camera vehicle Y=X+N (white detector noise), 原 latent X arbitrary; 不要求实际 latent law density 或 covariance nondegenerate。设固定次数 D 的全部可见坐标 polynomial space，取 standard Gaussian Hermite 正交归一基，系数 c。

逐给定 X=x，translation operator τ_x:P(y)→P(y+x) 在同一有限维空间上是可逆三角阵，逆 τ_-x；由 binomial coefficient 或 Hermite addition identity，||τ_±x||op≤C_D (1+|x|)^D（d,D固定）。故
    E[P(Y)²|X=x]=||τ_x c||² ≥ C_D^-2(1+|x|)^(-2D) ||c||².
平均并用 Jensen（(1+t)^(-2D) 凸）：
    **λ_min Gram_observed ≥ C_D^-2(1+E|X|)^(-2D).**
上界 λ_max≤C_D² E(1+|X|)^(2D)。所以若实际原 whitened signal 的固定阶矩是 subpower，则 **observed polynomial Gram 的 inverse 自动 subpower**，无需模型 latent 分布的额外 nondegeneracy。对于任意固定子空间和指定有界基变换，保留相应 conditioning 常数。

可用：把原实际 observed posterior/joint mark 投影到 Y 上 fixed-degree polynomial test bank，其 c=G_obs^-1 E[ψ(Y) mark] 由真正 p_B 或 J_B 的 L² 范控制。再用原 detector 正向 mean E[P(Y)|X] 生成实际 latent **explicit trial polynomial**（并非必然是 latent L² projection）。若选择反向 inverse Hermite 来匹配指定 latent polynomial，也仍需对应 true moment cost。

不可用：此前 C_o+D_o latent projector 的 G_lat=E[ψ(X)ψ(X)] 可能 singular 或指数近退化（X 几乎确定时即如此），原 detector noise 不会改善它。若采用该 exact latent orthogonal projection，需要真正 G_lat 的独立 nondegeneracy；或者改用 above observed-basis trial 并显式保留新 residual。不能将两种 Gram 偷换以宣布 visible polynomial piece 已 PASS。

这为 D-B03 带来一个稳定的 observed feature 设计工具，原 true normalized moments/finite-power 仍需 D-B06，且 actual hidden nonpolynomial回返与 joint denominator 仍未解。没有物理新样本，Gate D 未通过。
