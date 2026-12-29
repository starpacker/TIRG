# 固定物理驱动的真实 active 条件均值：裁剪高 pair 的熵稳定性，无需 active LSI

承接原 safe high conditional Gibbs 以及被动中心 pair O(R^-3) 方差。真正的 active ρ_H|L 未证强凸，不可继承被动 LSI。这里利用**被动参考的条件 LSI + 真实主动稳态相对 Fisher**，非微扰地比较真实 active 条件 pair 的均值。结果量级与固定物理 g_phys 成正比、R 一致，不是证明其随临界尺度消失。

## 1. 只数学裁剪 observable，原动力学和仪器不改

物理 ψ=X/√R，V=R³，给定低场 L，原真实被动 high 条件 Hessian≥cV。在其中取光滑 clip χ_K，等于 s 于 |s|≤K，|χ_K|≤C K，|χ_K'|≤C。设
    f_K=χ_K(ψ)^2,  f₀,K=f_K−E_{μ_H|L} f_K,
    C_K=Re∫ e^(-iδx) f₀,K (T f₀,K) dx.
T 是规定的有界固定乘子/高通 geometry path，不依赖还在积分的 high random field。条件 mean center 固定。由 ||f₀,K||₂≤C K²，||d f_K/dψ||∞≤C K，完全确定地
    ||D_H C_K||₂≤C K³
全高坐标（physical ψ）上全局有效，无 ||ψ||∞ 假设。χ_K 只裁剪测试，原 φ/β/ρ/相机数据仍然未修改。若实际全 pair 与 clip pair 的差需要，还须真实 tail 支付；不以裁剪改变物理验收。

被动 μ_H 强 LSI 经 Herbst 给
    log E_{μ_H} exp[λ(C_K−g_K(L))] ≤ C λ² K^6/V,
    g_K(L)=E_{μ_H} C_K.
对真实 active 条件 ρ_H|L 的熵变分，不需要它自己 LSI：
    |e_g(L)|² := |E_{ρ_H|L} C_K−g_K(L)|²
            ≤ C K^6 D(ρ_H|L || μ_H|L)/V.
再用**被动参考本身的** LSI，
    D(ρ_H|L || μ_H|L) ≤ C/V E_{ρ_H|L} |D_H log(ρ_H|L/μ_H|L)|².
条件 log 正常数与高变量无关。因此
    **|e_g(L)|² ≤ C K^6/V² E_{ρ_H|L}|D_H s|²，**
s=log(ρ/μ)，D_H 此处 physical。只在真实 active 条件 Fisher 有限时成立；有限盒尾/分部积分已由原模型证明，若需可先用密度截断。

## 2. 固定物理驱动的真实 Fisher 体积尺度

原 engineering 漂移 b=−∇_X U+g_R β，真实 v=g_R β−∇_X s，div(ρ v)=0。以 s 的截断测试，极限给
    E_ρ||D_X s||² = g_R E_ρ β·D_X s ≤ g_R² E_ρ||β||².
这是真实稳态 score energy，不是 Gaussian comparison。原 β=9Π|∇_sp φ|²（正交投影 L² 收缩，不用其 L4），φ=√R ψ。全球 bandlimit 的 **光滑延拓 Bernstein** ∥∇φ∥₄≤C R∥φ∥₄（导数乘子在球内取值、在较大球光滑截断后卷积核一范 O(R)），故 E||β||²≤C R⁴ E∥φ∥₄⁴≤C R⁶，由原真实物理四次径向矩。
原固定物理驱动 g_phys，g_R=O(g_phys R^-1/2)。D_ψ s=√R D_X s，所以
    E_ρ||D_ψ s||²≤C g_phys² R⁶ = C g_phys² V².
代回条件平均：
    **E_{ρ_L}|e_g(L)|²≤C K^6 g_phys².**
对任何真实低可测测试 Q，
    |E_{ρ_L} Q e_g(L)|≤ C K³ |g_phys| ||Q||_{2,ρ_L}.
同样条件 subGaussian mgf 给
    E_ρ|C_K−g_K(L)|²≤C K^6(g_phys²+V^-1).
最后一式用被动中心 C_K 的平方指数矩及 entropy inequality，保留 active 真实分布；不要求 active conditional fluctuation 自身集中。

## 3. 对原 directional posterior 的可用范围

若 Q 是原实际 camera movie posterior 在低场 L 上的条件投影（按正确等权臂混合），Jensen 给其 L² 不超过真实 movie posterior norm p_C；正臂边际≤2倍混合密度，因此上式中的 ||Q||₂,ρ+≤√2 p_C。由此**低条件均值这一个贡献**的主动修正有真实 p_C 因子和固定 physical coupling，不能等同全部 reached covariance。真正原 movie posterior 同 high fluctuation 的剩余相关、另一个物理 J_B 因子、clip 大场部分、dressed inverse 的场依赖和其他 competing sources 仍要支付。并且 K 若增长只能计入实际损失。

这不是 O(g_phys R^-δ)：g_phys 固定，常数可能不小，无法从本结果推出主导 exponent 或同一 IA<IB critical scaling。其意义是无需错误地宣称 active Gibbs/LSI，已证明 clipped high-pair 的真实 conditional mean correction **不随体积放大**，并给低权定向价。Gate D 未通过。无新 physical 数据或 confirmation。

## 4. 同时保留实际 p 与 J 的矩条件

若低条件均值贡献的测试可进一步严格写为 Q(L)=q_L(L) a_L(L)，其中 |q_L|≤1 是原电影 posterior 的真实低条件投影且 ||q_L||₂≤p_C，a_L 是另一个实际低物理方向（目标规范 J），则任意固定 k>2：
    ||Q||₂ ≤ p_C^(1−2/k) ||a_L||_k.
证明对 q_L² a_L² 用 Hölder，q_L 的高阶矩由 |q_L|≤1 与 E q_L² 控制。若已独立证 p_C 有有限 ξ 幂下端、||a_L||_k≤J ξ^{o(1)} 对全部固定 k 成立，则 ||Q||₂≤p_C J ξ^{o(1)}（令 k 任意大），从第2节得 clipped conditional-mean active correction ≤K³ |g_phys| p_C J ξ^{o(1)}。这是真实有号条件均值的一条足够上界。不能把乘积因子化成 p_C J 的假设，不能由低场全域矩推出 normalized a_L 矩，且真正 posterior 与 high fluctuation 的 covariance 尚独立；这三者是连接 Gate D 的实际条件。
