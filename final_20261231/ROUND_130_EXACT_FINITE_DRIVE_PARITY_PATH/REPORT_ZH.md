# R130 — 固定驱动原 A 全电影：真实时间奇乘积与端点的非微扰有界后验身份
接 R129 静态 Hodge product，现推广到任意有限物理路径时间，保留真实连续初末态和非 Markov 观测。原 F=0 固定物理驱动，无新增积分、无改原 A/B 传感器或确认。与旧弱路径二阶公式相容但不需要弱 g 假设。

## 1. 真两符号路径混合
同一原物理模型 b_σ=b0+σ g β，b0 为梯度，β=P|∇X|²，div β=0（原实 Fourier 平移对称）。参考真被动稳态路径 P0 可逆，真实符号稳态密度相对参考 r_σ(X)=ρ_σ(X)/ρ0(X)>0。对固定有限盒和任何有限 T，按真实 Girsanov（以有界场局部化再取极限；不要求似然高阶指数矩），
    P_σ/P0 = r_σ(X0) exp[σ(U+W)−Q],
    U = −g/(2D) ∫ β·b0 dt, 
    W = g/(2D) ∫ β∘dX,
    Q = g²/(4D) ∫||β||²dt.
U,Q 在物理时间倒放下为偶，W 为奇。对 A 的 sign/time 复合空间对称 S，原冻结 A 读数不变，且 P_−=S_*P_+，故 A 正向观测与全路径等权混合 P=(P_++P_−)/2 的推动完全一致。其倒放也是 Q_path=P^rev 在 A 上的推动。混合隐路径一般非 Markov；本公式没有将其改成单一生成元。

定义静态
    B(x)=½ log(r_+(x)r_−(x)),
    A_s(x)=½ log(r_+(x)/r_−(x)) .
因 r_σ=exp(B+σ A_s)，真混合 forward/reverse 比为
    P/P0 = exp[B(X0)−Q] cosh[U+W+A_s(X0)],
    Q_path/P0 = exp[B(XT)−Q] cosh[U−W+A_s(XT)].
令
    E0=B(X0)−B(XT),
    V=U+[A_s(X0)+A_s(XT)]/2,
    Z=W+[A_s(X0)−A_s(XT)]/2.
V 是真实符号奇/时间偶得分，Z 是真实符号奇/时间奇得分，E0 为 sign-even/time-odd 端点。精确恒等式
    ℓ=log(P/Q_path)
      = E0 + log cosh(V+Z)−log cosh(V−Z)
      = E0 + 2 atanh(tanh V tanh Z).               (1)
这里词“得分”指精确有限幅度作用量差，不是线性化 score；所有项由真实初末态和真实完整路径定义，不用已知 EPR 代替 movie likelihood。

## 2. 有界全路径后验精确传入冻结 A 电影
记 M=(P+Q_path)/2，
    u=tanh(E0/2), v=tanh V, w=tanh Z.
则全路径真反序后验 r=tanh(ℓ/2) 满足
    r=(u+v w)/(1+u v w),                           (2)
严格保留乘积与端点的联合非线性。它为真正的原物理正反似然，|r|<1 a.s.；边缘 camera posterior 由实际固定噪声条件期望 r_A=E_M[r|camera A]。因此真正 A 的反序 KL
    I_A=2 E_M[r_A atanh r_A].
在极值附近不做二阶截断。对所有实数 u,v,w ∈(-1,1)，由 tanh 加法或同/异号分别比较，|r|≤|u|+|v w|。故原 frozen A Hellinger 亏损满足
    H_A ≤ E_M r_A²
        ≤ (||u||_2+||v w||_2)² .                  (3)
这是**任意固定驱动、任意有限时间、实际噪声电影**成立的非微扰上界，但需要真实混合路径的端点和乘积控制才能在数值上有用。R119 的统一尾条件若成立可由 H_A 推出 KL 的对数因子上界。不能分别证明 |v|、|w| 非零就推断原 A 的 signed conditional product 非零；它可能与 u 或隐藏投影抵消。相机 B 不满足此 sign-invariant 映射，不能直接采用同上界消去奇驱动。

## 3. 物理和 Gate D 范围
若真实固定幅 sign 反演的纯 current homotopy 共享被动 ρ0 且 β 是该真参考的无散度 current，即 div(ρ0β)=0，则 r±=1、U=0（divβ=0），因此 E0=V=0，(1)–(3) 全历史严格零。原实际 M1 不是这一特殊情况，已有真 bare J² 静态尾与低高耦合非零。一般情形 E0 与实际静态符号非对称进入乘积，裸 J 自身也可能诱生有效偶端/可逆成分。弱展开时 (1) 退化为端点二阶项加两个线性 score 的乘积，与旧 source-only 全路径展开一致。
R129 是真实固定盒短窗的精确 stationary sign-density mixing 身份；(1) 是全路径有限幅度进一步结果，直接界定 **J²/Jp 可能通过哪两个可逆/不可逆方向以及额外端点进入原 A**。仍未在真临界族独立识别哪个物理尺度流主导、控制真实条件抵消、给出固定帧距 H_A 或 KL 的体积一致界。Gate D 未通过。
