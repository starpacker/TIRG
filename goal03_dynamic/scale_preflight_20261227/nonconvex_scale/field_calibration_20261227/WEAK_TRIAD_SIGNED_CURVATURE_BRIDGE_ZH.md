# 弱有限帧距：中性三元组的精确时间曲率与有号 Taylor 桥

范围：R3–R5 的偶被动连续 Gibbs 参考、真实 generator，固定 engineering lag .004。以下结构恒等式不需要新增轨迹；最终有限 lag 误差尚待定量。令 L=Δ−∇U∇ 为真被动生成元，自伴；A=v_1·∇ 为弱 active 方向的真实加权无散度 current，v_1=β−∇χ（包括零模补偿）。所有变量时间反演偶。

记 K(f,h)=〈f,Ah〉，实际弱方向反对称有限 lag 导数为
  D1(t)=2∫₀ᵗ K(P_{t-s}f,P_s h) ds。
注意此处使用实际 μ、实际 P=e^{tL}，而非 Gaussian 替代动力学。

## 1. 精确首个时间曲率只需要物理 curl

对于足够光滑的多项式，利用 Gibbs 分部积分和 A 反自伴：
  K1=K(Lf,h)+K(f,Lh)
    =〈∇fᵀ(∇v_1−(∇v_1)ᵀ)∇h〉
     +〈v_1·(Hess f ∇h−Hess h ∇f)〉。
这里 (∇v)ij=∂j v_i。由于 v_1 与 β 只差梯度，curl 等于 curl β，完全不需要再求 stationary density score。此式可在复杂 Fourier 坐标按双线性形式使用，在真实共轭实场上取实部。

实际 quadratic active drive β_p=g/2 Σ_{a+b=p}(K_a+K_b−K_p)X_aX_b。复 Fourier 正交坐标内积用相反荷共轭。故双线性 curl 梯度因子
  ∂_{X_{−q}}β_p−∂_{X_{−p}}β_q=2g(K_q−K_p)X_{p+q}。
当 f=X_qX_l、h=X_p、p+q+l=0、三模及共轭互异，Hess f∇h=Hess h∇f=0。
  K1=2g[(K_p−K_q) E|X_l|²+(K_p−K_l) E|X_q|²]。
此为精确相互作用 Gibbs 恒等式：无逆算子、无未知 current 梯度。B 相机 p 取最高壳 Kp=45、q=9、l=18 时 K1>0。若 K0=K(f,h)<0，那么 K1 具有直接量化的衰减方向。条件高模强 log-concavity（Hess≥K+r）与平移使条件均值0，给 E|X_k|²≤1/(K_k+r)，R5 r≈−1.98159，Kq,l+r 均正。也可以直接认证两个二阶静态矩来收紧。

对之前径向–闭环配对 f=|X_i/S_i|²、h=Re triad，Hess f=P_i/S_i²，Euler 关系给 Hess f∇h−Hess h∇f=(2P_i−I)∇h/S_i²。A 无散度消去全 gradient，K1=curl 项+2〈v_1,P_i∇h〉/S_i²。此余项是低一阶的 cubic current，而非未知高阶 inverse。正在用 exact Gaussian Poisson + Hodge source 证书处理。

## 2. 使用有号 K1 而非分开绝对值交叉

固定非负 OU reference shifts α,β，定义 r_f=(L+α)f、q_f=(L+α)²f，r_h, q_h 同理。精确 Duhamel:
  P_x f=e^{−αx}(f+x r_f)+R_f(x),
  R_f(x)=∫₀ˣ (x−u)e^{−α(x−u)}P_u q_f du。
Markov Lp 收缩给 ||R_f||_p≤x²||q_f||_p/2。Hess U≥r 后真实 gradient semigroup bound（有限维强光滑扩散；必要时局部化）给
  ||∇R_f||_p≤x² exp(max(0,−r)x)||∇q_f||_p/2。
设 w(s)=exp(−α(t−s)−βs), J=∫w(s)ds, Δ=∫(t/2−s)w(s)ds，则保留两个首阶 signed 项之和：
 D1(t)/2 = J[K0+t/2 (K1+(α+β)K0)] + Δ[K(r_f,h)−K(f,r_h)] + higher。
因为 K(r_f,h)+K(f,r_h)=K1+(α+β)K0 是上节精确 curl，**无需分别给它们巨大绝对值。** Δ 的振幅受不同 rates 的差控制：
 |Δ|≤|α−β| e^{max(0,−α,−β)t}t³/12，
由 about midpoint 的配对差、w'=(α−β)w 与 ∫₀ᵗ |s−t/2|² ds=t³/12。若取共同 shift 则 Δ=0，代价是较大的 q 残差。

higher 可明确拆成：
- w(s)(t−s)s K(r_f,r_h)；
- K(R_f(t−s), e^{−βs}(h+s r_h))；
- K(e^{−α(t−s)}(f+(t−s)r_f), R_h(s))；
- K(R_f(t−s),R_h(s))。
借助 K 反自伴，可以把 derivative 放在局域低阶函数、避免对最高残差求不必要的梯度；使用真实 v_1 的局域分量/weighted norm，最后 mixed O(t³) 项才需全局 v 费用。该桥的剩余数学积分需要严肃的 directed 证书，不能只凭短时首项、或认为 t=.004 足够小而宣布 finite gap 非零。

## 3. 科学意义与限制

在实际被动 Gibbs 中，K1 的三元组精确式把原来隐藏 stationary score 的首阶传播误差化成真正可认证的静态二点量；对 R5 h=.004，参考 λ_p + λ_q + λ_l 约80.7，纯 Taylor/OU 变化不能忽略，但有号修正可消除一部分过宽误差。剩余 O(t³) 必须进一步计算。此桥只处理 weak g 导数，不处理实际固定 drive 的 nonlinear remainder，更不是 θ 或 Gate D。
