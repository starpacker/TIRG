# 原 R5 冻结 A 物理驱动：二阶静态双 Hodge 的有号开发

**状态：精确 Gaussian reference 以及真实 μ 的部分残差范数；真实 μ 的二阶静态符号尚未认证。** 不改变原 A 三通道，不采物理数据，不等同另一 controlled Jp family，不等同 h=.004 或固定物理驱动指数。

## 原观测与真投影
取 a=(1,0,0),b=(−1,−1,0),c=(1,2,0), a+c+2b=0。f=X_aX_c,h=X_b²；48 cubic rotations 平均（真实各向同性期望不变，不多付观测通道）。W=f∇h。令 Aμ=−Lμ, Aν=Gaussian OU，δμ 为加权负散度。W_s=P_sol^μ W，χ=Aμ^-1 δμ β，V=β−∇χ。原二阶 half-skew 静态系数 K2=Eμ[χ β·W_s]。

Gaussian W0=W−∇qν；qν=(λ_h/(λ_f+λ_h)) f h，因四腿无互反共轭，纯 Wick4。显式 B_W 的 covariant k,l 词为 (∂_l f ∂_k h−∂_k f ∂_l h)/(λ_f+λ_h)，Gaussian δνB_W=W0 逐系数 exact。Z=(δν−δμ)B_W=−Σ_l B_W,kl D_l，D_l=∂U−λX=ℓ X_l+u/6 Wick φ³_l；W_s=W0−P_grad^μ Z（P_grad^μ δμB_W=0）。

WITNESS_HODGE.json：B_W 96 项，输出 42 模/3 立方轨道。Gaussian ∥W0∥₂=.002867771400；∥Z∥₂=.000198306020（1/3/5-chaos）。真实 μ 的保守 Dp/HC 上界最小 .006710226 和 .000604015。Z 修正不可按全场无符号范数忽略。

## 有号 χ 误差
G=β·W0 的 exact Wick map 14088 项（5阶14016、3阶72），无纯零模词；Gaussian ∥G∥₂=.001097131998。ψ_G=Aν^-1G，Gaussian ∥∇ψ_G∥₂=6.606170804e−5，真实 μ HC ≤1.780513167e−4。NEUTRAL_SCALAR 的 exact Eν χ_G G=+1.37998907041246e−6，与独立根扫描最强 quartet 一致；χ_G 线性项贡献严格 0。

Y=β−∇χ_G−δμB_β（Gaussian solenoidal β−∇χ_G 的 Hodge form），等于 anchor_source.cpp ε=0 的真实漂移差向量。Gaussian 符号按 Y_p=Σ_{q+l=p} [2g(K_q−K_p)/(λ_q+λ_l+λ_p)](−D_q)X_l，δμY=Aμ(χ−χ_G)。SIGNED_Y_POISSON exact selective overlap Eν Y·∇ψ_G=−6.58873712255773e−7（2阶 −6.68958724494e−7，4阶 +1.00850122386e−8）。
Rψ=(Aμ−Aν)ψ_G；PSI_RESIDUAL 复用经独立 toy 验证的 native directed rank3/rank2 overlap，并使用 actual binary r,u。Gaussian 方差 degree1/3/5/7 分别 5.88105e−11/2.70530e−10/2.38641e−9/1.27689e−9，真实 μ HC L2≤.000213800070。纯零模一阶 residual 从源本无纯零模中生成，不得省略。即使 χ 误差仅 .1，粗乘积仍约 2.1e−5，高于目标。

## 有号 W 对比修正
ζ_G=Aν^-1 δν Z。利用 δν(χ_G β)=Aν(χ_G²/2)−V0·∇χ_G，V0=β−∇χ_G，计算
Eν χ_G β·∇ζ_G=Eν [χ_G²/2−Aν^-1(V0·∇χ_G)] δν Z，
其中 δνZ=Σ_k λ_k :X_k Z_cov,k:。逐稀疏 Z Wick 词用 2/4/6 阶目标系数，无全局多项式膨胀。SIGNED_Z_PROJECTION exact 结果 −2.061302790237916e−8（degree6 +2.436003349e−9,degree4 +1.844608605e−8,degree2 −4.149511730e−8），独立五模 29 个中性 Wick 词 labeled-slot 对照逐值相等。Gaussian 一阶合并开发值 **+7.41728386059e−7**，说明大 χ correction 吃掉近半，Z 有号项远小于其全场 norm fee。

## 真实 μ 尚未支付的项
eχ=χ−χ_G，ζ=Aμ^-1δμ Z，eζ=ζ−ζ_G。精确恒等式（所有期望下标 μ）：
K2 = E[χ_G G + Y·∇ψ_G − χ_G β·∇ζ_G]
     − E[eχ Rψ] − E[χ_G β·∇eζ] − E[eχ β·∇ζ].
前三项至今仅算了 reference Gaussian 均值，不能偷换成真实 μ；三个剩余亦未支付。可对 ζ_G 剩余 Z−∇ζ_G 重新做 Gaussian Hodge，因其 δν=0，真实投影差从第二次 D 耦合产生；而 eχ Rψ 可用新的有号 Poisson residual。单纯 ∥Y∥₂∥∇ψ∥₂、∥Z∥₂∥χβ∥₂ 都太大，不能认证符号。没有宣称真实实际 ε²、非零 lag、实际有限驱动或 Gate D。

依赖：../passive_R5_KB_joint_scalar_overlap.py 与所导入 passive_R5_weak_C_* native directed contraction 引擎；R5 密度 D2/4/6/8 取 fn_field_R5_primal 已证 upper。所有其它物理系数由原 R5 exact binary 参数直接生成。
