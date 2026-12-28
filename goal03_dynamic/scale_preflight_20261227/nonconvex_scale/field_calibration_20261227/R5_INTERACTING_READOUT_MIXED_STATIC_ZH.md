# R5 真实相互作用的同预算控制读出：mixed jp 初始响应严格排零

这一步检验真实 R5 偶被动 Gibbs（实际 binary 参数，u=5/3），而非替换成 Gaussian dynamics。数学控制族的 V=δμ B 是明确 linear Gaussian Hodge 2-form B 的**真实 Gibbs 加权散度**（真实 invariant μ），readout p 的切向为同三复数非零 Fourier 低模的 E=-φ²/2。不是原微观主动模型的实际 RG p 映射，不修改 frozen A、不采新数据。

A 原 closure 的共轭写法 a=(1,0,0), b=(1,1,0), c=(1,2,0)，a+c=2b。原 2|2 cross U=X_a X_c、W=X_-b²，约定有号方向差 D(t)=Re E[U_0 W_t−U_t W_0]。对 readout p 求导后 U'=E_a X_c+X_a E_c，W'=2 X_-b E_-b。用真实 weighted solenoidal v:
  ½ ∂_j∂_p D'(0)=〈U',v·∇W〉+〈U,v·∇W'〉
                   =−Σ E B_kl[(∂_{X_-l}U')(∂_{X_-k}W)+(∂_{X_-l}U)(∂_{X_-k}W')]。
由于 tensor antisym，Hessian 项消失，剩下精确 quartic polynomial。B_kl=2g(K_k−K_l)/(λ_k+λ_l+λ_{−k−l}) X_{−k−l}，所有 modes 包含零腿。48 个 cube transformations 取均值，实际群对称保证原 ensemble expectation 不变。不是增加传感器资源。

原 K-rational、actual g、精确 polynomial 和完整 Wick 变换，真实 μ 密度 CV 与 signed mixed-rank Gaussian Poisson residual 付清；binary mismatch 单列。结果（raw unnormalized half-mixed sign，j 是 calibrated g 的倍率）：
  **[-0.00031953474681729963,-0.0001627625509297164]**。
真实 interacting μ 的零时 derivative 严格非零。独立确定性复 Fourier gradient contraction 与 exact raw polynomial abs error 4.34e−24，核验所有符号和 scale。

结合 INTERACTING_READOUT_MIXED_KL_UPPER_ZH.md，有数学 controlled family 的全五帧真实 interacting KL upper O((jp)²)；以及 instantaneous mixed witness 非零，由连续性在充分小正 lag 仍非零。**尚须证实阈值包括冻结 h=.004、五帧 bounded test 实际 mixed coefficient 的严格非零、以及 physical M1 到该控制方向的 RG 匹配。** 不能用 instantaneous 代替固定帧距，也不能声称实际 θ 已证明。

复算：python interacting_readout_mixed_static.py；python interacting_readout_mixed_fixture.py。
