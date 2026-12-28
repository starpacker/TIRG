# 真相互作用固定 h：generated quadratic gradient 与物理共轭场的精确 Ward

**非微扰恒等式，适用真实 u>0 finite Galerkin，原 A/B 相机均只读非零 Fourier 模。** 不新增物理采样，不改 original H=0 or independent calibration 协议；数学 family 上允许 extra tangent 以识别被生成的 p-like local source。没有把 Gaussian 混合系数移植到实际 active。

在实际 polynomial drift 上明确添加系数 ε 的局域 gradient quadratic 源，并把 K 的线性系数记为 a（原 a=1）：

    b(X)=−(aK+r)X−(u/6)Pφ³+λ Vλ(X)+J VJ(X)+H e0+ε Pφ².
    Vλ=−P|∇φ|²−2P(φΔφ), VJ=2P(φΔφ).

令 X=Y+m e0, m=2ε/u。加性噪声 unchanged，所有非零 Fourier coordinates 与每一条电影记录逐路径相同；因 translation 是可逆，真实 invariant law 也对应。quartic 平移恰消去 quadratic ε，活性两独立 derivative 源平移只给对角梯度项（2m(λ−J)KY）。因此数学 family 的**完整任意 fixed h、任意电影长度**观测分布恒等：

    Law_camera(a,r,u,λ,J,H,ε)
    =Law_camera(a−4ε(λ−J)/u,
                r−2ε²/u,
                u,λ,J,
                H−2rε/u+8ε³/(3u²),
                0).

这不是改变原物理模型来满足门槛，而是完全同一生成器经零模坐标平移的精确参数冗余。可对任意有界, polynomial finite moment, 或已合法微分的观测泛函 F 使用；KL 只有其导数存在时才逐项求导。特别在 ε=0，

    ∂_ε F = −(2r/u)∂_H F −[4(λ−J)/u]∂_a F.

原实际 λ=J=−g，kinetic coefficient 项**严格消失**，故生成的局域 gradient quadratic direction 的真实电影 response 与独立物理共轭场 response 精确绑定：

    ∂_ε F |λ=J = −(2r/u) ∂_H F.

这个 Ward 对 actual nonconvex r<0, u>0, fixed-drive 仍成立，不需要弱场、Gaussian、conditional high gap。r=0 的特殊点一阶 ε response 精确零（原 λ=J）：此时变化从二阶质量和三阶场才进入。若物理 a/λ/J 一起随 scale 变化，完整 form 必须保留；不能把它简化成独立 RG eigenfield 后假设系数固定。

## 与已有 Gaussian UV 路线的连接

此前 generated scalar gradient cubic 写作 D2°=−½P(φ²−σ²)，系数记作 e。对 frozen σ²，ε=−e/2，同时 H shift 加 eσ²/2。因此实际 finite-u tangent 精确

    ∂_e F = (r/u+σ²/2)∂_H F + [2(λ−J)/u]∂_a F.

在真正被动 λ=J=0 对 J 再微分（∂_a F=0，纯 gradient 可逆），得到 mixed ∂_J∂_e F=(r/u+σ²/2) ∂_J∂_H F，其中可能另有高阶 λ/J 方向需按实际定义处理。前面 Gaussian u=0 的独立 mixed tree 非零不违背此式：u=0 不能除 u，当 u→0 时 physical field mixed 需相应趋零（已独立用 field shift 展开验证其 quartic derivative）。这给出了 **actual generated local gradient direction 与真实物理 field probe 的非微扰对应**，不是把裸 λ 或静态 SH 当作 p_R。

若以后要在当前实际原物理 family 下给此 local generated direction 付价，应使用独立真实 field response 的 signed bound 与已知 r/u 物理尺度；无需再为形式上多出一个 quadratic vertex 购买实验。反过来，若独立 field/mass 校准已使相应 response 确实被抵消，必须用实际物理证据证明，而不是仅靠这条坐标等价。原零场与独立校准分支仍分开。此式不证明剩余非局域/记忆、source normalization 或整个 J² vs Jp 的临界 bound。

`ward_check.py` 用 exact symbolic polynomial 展开核验五项 drift coefficients，无物理积分。无 Gate D PASS。
