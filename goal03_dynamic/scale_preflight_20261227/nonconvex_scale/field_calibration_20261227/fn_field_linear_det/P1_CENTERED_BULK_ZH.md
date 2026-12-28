# 实际 accepted-edge 的中心化 bulk 线性项 P(1) 严格价格

范围：冻结 B witness 的四步线性展开中的单边项；这里仅把 P(K)=K²+(d_a+d_b)K+d_a²+d_a d_b+d_b² 替换成明确的 frozen scalar P(1)=1+d_a+d_b+d_a²+d_a d_b+d_b²，再独立 bound 这一真实 accepted-edge correction。不是对 P(K) 原传播项的替代；P(K)−P(1)、e 中实际 rejection variation、OU gate-gradient、h² drift residual 与准备态误差需另证。不能与覆盖同一 deterministic/bulk correction 的旧固定 dual 项重复收费。不做物理采样或 Git 写入。

## 精确逆边化简
原冻结三联模式 t=(p,q,r) sum0，历史线性参考 D_i=1−h(Q_i+.7)，d_a=D_p D_q,d_b=D_r。令 r_i(x)=.7x_i−Pi(x³)_i/6，R_a=D_p x_p r_q+D_q x_q r_p，R_b=r_r。实际 charged a_mode 使用相反 p,q；写共轭 wedge 后统一用 t=(p,q,r) 原方向（复数实部）。独立 det residual e=h R。
中心化 bulk r0=.045:
 R_a^bulk=(1−r0) R_a + r0/h (1−d_a)x_p x_q,
 R_b^bulk=(1−r0) R_b + r0/h (1−d_b)x_r.
定义完整 W_R(x,y) 为各 c_l P(1)_l times [R_a(x)y_r−R_a(y)x_r + x_p x_q R_b(y)−y_p y_q R_b(x)] 的 24 distinct orientation 平均实部；所有 leg/orbit 先相加后取范数。W_R(y,x)=−W_R(x,y) 恒等。原 J 接受边积分 <u,Jv>=.5 E_{μq}[α(tf−tr) wedge]，其中 tf=.5 f_x·eta，交换 x,y 后 tf 与 tr 对换；被动接受测度 μ(x)q(y|x)α(x,y) 对称（真实 MH detailed balance）。因 wedge 被交换翻号，E α W_R tr=−E α W_R tf，从而**精确**
 C_bulk(P1)=h/2 E_{μ,eta}[α W_R(x,y)(f_x·eta)].
det 同理。这一步消去反向 fy/G 梯度与 score 的大 cancellation 代价；不假定全 gate, 仍真实 α∈[0,1]。eta 是真实 forward proposal residual，非替代噪声。

## Exact/guarded polynomial reference
同一实际 Gibbs target 用 source c=2.4 比较，Gaussian covariance s_i=(K_i+2.4)^−1，eta independent variance2h。y_l=(1−hQ)x+eta，y_t=y_l−h Pi(x³)/6。首先 W_R(x,y_l) 与 B=f_x·eta。C++ 原始 R 三/五阶系数展开：线性 r 项折成 .7(Dp+Dq+1)(xp xq yr−yp yq xr)，bulk 额外 .045/h(2−da−db)，非线性项按 ordered cubic Pi triples 枚举，乘 .955（bulk）。恰好24 full orbit，所有 w 权重原 c 与 P1 rational 精确形式，历史 decimals 由 integer division 输入。每次 y factor 替换为 D0_i x_i 或 eta_i，并先完整 raw coefficient 聚合，再 Wick order。20,522,160次 raw contribution，raw degree3 168组、degree5 1,558,656组，1,640,196次 Wick贡献。两个方案均独立 deterministic complex conjugate Fourier fixture 直接计算原 wedge vs polynomial：det abs difference 1.46e−24；bulk 1.19e−22。mode reversal i→122−i，covariance 只配 opposite mode 同 gaussian block。

C++ long double≥64 significant digits、round-to-nearest IEEE，编译 -fno-fast-math -ffp-contract=off；normal/finiteness、总 calls<1e9 守卫，γ_(1e9)<5.5e−11，相对 absolute-mass guard 1e−8（含源 coefficient conversion 与 recurrence、accumulation），positive norm/block sum再向上1+1e−8。输入 rational decimals 的整数均≤2^60，D0、P1、.955 等用 basic multiplication/division 有限 normal，不用不受审计的 pow。Python parse_float=Fraction 保留精确输出 decimal 作为 upward mass bound，mpmath.iv 50digits与最后 nextafter。C++ score Wick B degree1/3；可与 W degree1/3 direct opposite coefficients配对，2,452 terms，保留 signed mean 及 absolute mass。实际 W degree5 通过共享 source/noise chaos contraction，不构造 O(1e9) 巨型乘积。

Score momentum-block flattened tensor Frobenius：选择 r source、s noise index，block label input total wavevector；B translation invariant，输出剩余 wavevector 相反，故 blocks 正交。对应 normalized Frobenius mass按 C(e,r)C(m,s) subset分配；重复模式 multiplicity 由 ordered symmetric tensor 组合保证。一般乘积 W_{d,H} B_{e,m}，r=s=0 由 source/noise 双独立块 exact sym identity，sum_j,k C(d,j)C(e,j)C(H,k)C(m,k) ×blockmass(j,k)；非零 contractions 用 Wick product normalization，operator norm≤max block Frobenius。按 output source/noise chaos 分组，只同组 triangle、不同组 orthogonal。此前 fn_field_static_rejection/BLOCK_TENSOR_AUDIT.json 164/164 independent exact fixture支持此 sym/Frobenius identity。

实际 proposal mean shift 只作用 W，绝不替换真实 B=f_x·eta。将 E/√(2h)=-h Pi(X³)/(6√(2h)) 展成 g1+g3 source Wick chaos；用同 prior static rejection proof 的 frequency convolution flatten bound coef_g sqrt(max_p cs[g−r](p) Σ_{q:p−q∈K} cs[r](q))，逐 finite polynomial Taylor through noise order，处理 source contraction r 与 η derivative H、normalization sqrt((d+g−2r)!(H−1)!/(d!H!))，全部 directed。这样得到真实 ΔW 的 grouped norm，然后与同一个 B 进行独立 block product norm；signed mean shift abs另由同 source/noise degree orthogonality Cauchy。真实 nonlinear mean change 完整收费，不把参考 y_l 当真实 proposal。

## Signed accepted weight 下界
D_density=dμ/dν 归一化；之前 exact L4 Taylor c2.4 CV≤.2265742731052907，ρ=sqrt(1+CV²)。真实 rejection mean≤.0664526566644，因此 joint source-noise p=αD≥0, E p∈[ma,1], ma=1−.0664526566644，E p²≤1+CV²，centered sd(p)≤.4240580844462634。对 reference product S=W_l B 的 exact signed mean m、norm bound，E pS 在 [min(ma m,m)−sd(p)sd(S),max(ma m,m)+sd(p)sd(S)]；mean 区间取外端。actual ΔW B 的受接受价格取 min(ρ L2, |mean|upper+sd(p)L2)，都合法。乘 h/2 得实际 P1 correction。

**数值结论**（冻结 B、同一个 actual accepted J，非 actual P(K) propagation）:
- det: W_ref L2 .016207571454357004, W_shift .004800413434530232, score L2 .11896740830536522；reference product mean [−.00018791297277866704,−.0001879129535748517]，L2≤.005618564133309903；actual C_det(P1) interval [−1.530641996973144e−6,+1.3489726912897362e−6]。det alone 未达到1µ，保留。
- centered bulk: W_ref L2 .00959900046385453, W_shift .003348324542622746；reference product mean [−.00004505195904345714,−.00004505193659506862]，L2≤.0035117563005877895，shift product L2≤.0007314102871232066，shift mean abs≤.00005184411517364675；**actual accepted C_bulk(P1) interval [−.9480613093464114µ,+.9045062719644577µ]，absolute≤.948062µ**（达到≤1µ）。
对 centered bulk 只单独收这项，不额外叠加 det。β variation/gate-gradient 与 K propagation 尚未付费，不能推断四步/跨尺度 Gate D PASS。
