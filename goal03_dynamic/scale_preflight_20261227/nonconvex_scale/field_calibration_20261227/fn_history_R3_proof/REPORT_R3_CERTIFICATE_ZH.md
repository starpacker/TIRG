# R3：有限三维连续被动参考的弱 B 系数严格符号证书
独立校准连续分支，未修改 R5、离散 MH 原路径及任何时间箭头/确认数据。有限 R=3 模型 N=123；r=3270426516460233/2251799813685248, u=1, m=6547816333015511/2251799813685248, g=5764607523034235/288230376151711744（二进制模型实际参数，原冻结相机尺度）。

## 结构
高条件空间 Q（对唯一低模 x 条件中心化）与全立方群交换。主动源及相应高-only Gaussian 势均立方群不变；因此 B 原相机的三项配对可准确替换为 48 群平均（24 个不同有序朝向），非人为删选四个/选择性计入。高 Hodge 2-form 按确切正交 Fourier 度量构造。令 δ 为负 Gibbs divergence、A=−Lp，冻结 b=δZ、经 Gaussian 势重写的 a'=δY（低分量用 Q r_b）。用变分/梯度正交投影得到
K=C_new+<a',A^{-1}b>, |<a',A^{-1}b>| ≤ ||Y|| ||Z||。
无需把两个条件 Poisson 的有符号交叉当独立变量；此处保守采用完整乘积上界。C_new=E[(β−∇φ_G)·W] （弱式；低方向通量消失，因为 W 无零模）；原 bbar 控制的 q 及低投影来自两个旧数学根冻结系数，不再拟合。高 Y=(δν D−δμ D) 的精确高谱表达式、混合低高 antisym 2-form 与 R5 既证结构一致（本例完整 122 高模 9 个不交立方群轨道）。对 q 的选择不依赖物理数据。

## 真实密度
以实际 m 的 Gaussian ν 为基准，令 Y0=log unnormalized ratio−Eν log unnormalized ratio。精确有限 Fourier pair convolution 得 Eν Y0²≤.03021749539240977，点态 Y0≤d=2.1357303878514586。对 p>0，残余比 (e^{py}−1−py)/y² 单调递增（积分表示），故 Eνe^{pY0} ≤1+Var(Y0)(e^{pd}−1−pd)/d²；Jensen Eνe^{Y0}≥1。得到 ||dμ/dν||₂≤1.199824802009，CV≤.663007960371，D_p 列在 DENSITY.json；无数值 Gibbs 积分假设。

## 严格结果
C_new 理想 K+m camera rate intervals：pair2 [−.228572045,−.166447428]；pair4 [−.243983544,−.190504498]；pair5 [.389093627,.450263071]。Gaussian Poisson 控制按 exact rational binary r,u,m 求解，守卫 native overlap 逐项保留；Gaussian 残差 SD .046850582/.040330621/.046130248。实际 frozen camera binary rates 的矢量误差 1.91e−16/1.73e−16/2.70e−16，C 和 b 都付款；native full-orbit fixture 数值误差见 ledger。
高 a 采用完整 charge-block Wick 4阶图界、所有立方轨道全覆盖，真实高范数 ≤.107026391/.107086287；低 Q r_b ≤.028813730/.030120960，平方相加。b Hodge vector 对实际 frozen binary rate 误差另加，真实 b 范数约 .398112/.367130/.292919。
全严格静态配对：
|冻结控制根| pair2 | pair4 | pair5 |
|--|--|--|--|
|0|[-.272697642,-.122321831]|[-.284675178,-.149812864]|[.356627434,.482729264]|
|1|[-.272858741,-.122160732]|[-.284823739,-.149664302]|[.356508903,.482847796]|

所有六项严格符号排除零，最小余量 .1221607（有限 R3 被动参考 weak B coefficient，实际校准二进制参数）。这不等价于完整弱 KL、实际固定驱动的主动稳态时间箭头、临界指数 θ，或 Gate D。原物理确认仍封存。

## 重现
先编译本目录两个 native 守卫程序，然后运行 r3_prepare.py、r3_low.py、hodge_coeff.py、hodge_rate_bridge.py。执行 ./a_full_orbit_blocks REPS.txt A.block > A.json；对 i=0,1,2，./hodge_product_blocks HODGE_B$i.txt > B$i.json；最后 r3_finalize.py。依赖 SHA 单列，均指向同一独立静态研究工作树的已存源数据。无 Git 操作。
