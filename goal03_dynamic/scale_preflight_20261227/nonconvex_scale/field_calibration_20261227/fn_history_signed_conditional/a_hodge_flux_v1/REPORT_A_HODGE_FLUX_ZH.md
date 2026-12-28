# R5 完整 dual source 的 H^-1 混合 Hodge flux 与有符号交叉区间
独立连续共轭场尺度，真实偶被动 Gibbs；零物理采购、无时间箭头/确认/原MH/Phase04。本报告给新的严格源逆范数和交叉区间，C_new为主管正式fixture正在收尾的关联主项；条件组合不可当整个 Gate D 或额外 θ 通过。

## 1. 精确符号及 flux 变换
统一 δμ=−div_μ（故 A=δμ∇=−L_p≥0）。原 a=δμ(β+∇χ̂−bbar e0)，b=+div_μ W=δμ(−W)。原 K=C+〈a,A^-1 b〉，C=E[(β+∇χ̂)·W]。
对高Gaussian δν，C_y=β_y+∇χ̂=∇φ_G+δν B，φ_G=A_G^-1 δν C_y。以 ψ=−φ_G 加入χ̂，a′=a−L_pψ=a−Aφ_G，原系数
    K=C+〈φ_G,b〉+〈a′,A^-1 b〉
     = C_new+〈a′,A^-1 b〉,
    C_new=E[(β−∇φ_{G,β})·W].
因Gaussian gradient部分完全抵消原∇χ̂，C_new独立两个旧χ̂ root（而低flux控制仍有两root）。**旧 C_old 区间不能直接与本Y匹配**；主管已在独立数学程序计算新C_solenoidal，并正在完成正式fixture。

对高实正交 Fourier 坐标，Gaussian solenoidal quadratic W_s,j=Σ w_{j;ik}y_i y_k，Gaussian divergence-free等价于对全neutral triad的加权sym λ_j w_{j;ik}+λ_i w_{i;jk}+λ_k w_{k;ij}=0。取antisymmetric linear B_ij=Σ2(w_{j;ik}−w_{i;jk})/(λ_i+λ_j+λ_k)y_k；展开supplies δν B=W_s，trace常量高mode因平移没有固定非零向量而零。真实 δμδμ B=0，故从flux减去δμ B不改source。在实际complex Fourier physical representation，gradient所有三元对称系数差消掉，c_p−c_{−q;−p,l}=g(K_q−K_p)，得到
    Y^H_p=Σ_{q+l=p; p,q,l≠0} [2g(K_q−K_p)/(K_p+K_q+K_l+3m)] [P_q+(K_q+m)y_q] y_l,
P为真被动drift−∇U，λ=K+m。注意P+λy=−(∇U−Λy)，符号已固定。与用 λ_q y_q 替代 drift difference 的Gaussian solenoidal identity在确定性全态逐mode测试，max差3.05e−17（不只是小输出norm）。

原bbar高energy q(x,y)=Σ_K(c_K+d_K x²)Σ_{mode K}|y_k|²。定义混合 antisymmetric form B_{i0}=∂y_i q、B_{0i}=−∂y_i q。其真实δμ 分量 (δB)_0=A_y q，(δB)_j=−δ_{μ,x}∂y_j q。从flux再减该真实coexact分量得到
    Y_y=Y^H+Y^mix, Y^mix_p=2(c_K+d_K x²)y_p U_x−4d_K x y_p,
    Y_0=β0−bbar−A_y q=Q r_b,
    r_b=β0−A_y q−w(x).
真实a′=δμ Y，β0完整物理fluctuation保留；没有bbar导数。对Q低分量 norm，||Y_0||²≤E r_b²；高/低正交，||Y||²≤||Y_y||²+||r_b||²。由变分或A=δ∇，gradient投影 Pgrad，
    〈a′,A^-1b〉=〈Pgrad Y,Pgrad Z〉,
    0≤Pgrad≤I,
    〈a′,A^-1b〉∈.5〈Y,Z〉 ±.5||Y||||Z||.
b的Hodge physical flux Z由协作者返回−div convention，等于原covector的负反序。b的Z0实际恒等0，故完整signed Gram不含a低conditional Q或bbar误差。若未来其他b flux低分量不恒零但b∈Q，则test低φ(x)给 marginal density×E(Z0|x)常量，L²积分使常量零，也可替换 r_b而不改cross。此处无需额外假设。

Parent的另一等价结构 K=E[V·(I−Pgrad)W] 同样适用，因为原V和W减去δμ coexact 与梯度保持源/完整物理响应变换；δμ B正交任意gradient。直接 exact main C_new 或 curl main 可用更紧 signed 控制，但目前本报告只组合已核验的-bound。

## 2. 本地名义检查与严格高 vector Gram
使用两旧known passive数学规则、Gaussian unweighted及真实 Gibbs weight名义多项式矩，实际Hodge高+mixed+low surrogate Gaussian RMS .177101/.180762，Gibbs nominal .161924/.165882；Gaussian full signed cross with three b flux root0 [.004213,.002547,−.004463]、root1 [.004735,.002508,−.004750]，Gibbs类似。高能量control r_b逐值复算原对应A_y energy，max差1.78e−15。名义值不是严格积分。
高 vector 真Gaussian Wick 结构的独立浮点 preflight 得 RMS .178879/.178758，total-degree2 variance .0152972/.0152597、degree4 .0167003/.0166943、degree6 约3e−7。用实际 cubic symmetry 26 ordered abs orbit reps 覆盖全部514高mode，协作者的严格guarded code按四组互不重叠任务求 **positive block masses**，汇总相同charge后再平方，不能直接合四个平方和。本人完整执行12个 z>0 reps，6+6两作业exit0，inputs与原冻结code逐字节。POS1/2 chunks已给协作者精确合并；26 reps覆盖核验514，无新增物理数据。合并结果 A_FULL_MERGED_BOUND.json 给真实匹配 binary reference Gaussian high RMS ≤.178879135905/.178757585466，L4 ≤.252870866400/.252396911618；结合严格当前 density p4得真实 high ||Y_y||≤.263257907099/.262921705085。

## 3. 低flux r_b 的匹配binary严格实际 norm
固定旧energy config reg=1e−4 两root，无重拟合；采用同实际binary严格参数：
m=6547816333015511/2251799813685248，
r=−4462154872427011/2251799813685248，
u=7505999378950827/4503599627370496，
g=8930491573653433/576460752303423488。
用 exact Fraction parent Wick moment engine，逐chaos degree0/2/4/6，低 r_b 的 Gaussian L2≤.022635272853/.023201433979；独立 exact rational charge-block L4 unweighted ≤.093610353795/.098954375602（无需B(x)权重及其下包；不从nominal Jensen推断）。匹配最新严格 density Dp=||dμ/dν||p（p2 1.205727436382,p4 1.532160859907,p6 1.995267486160,p8 2.778613830253）；Hölder及Gaussian L2/L4 interpolation，低实际 norm ≤.051321461369/.053148227103。每项计算向外取整；Q收缩使它直接是Y0 norm上包。高低合并得完整严格 ||Y||≤**.268213754396/.268239738012**（非 .263高-only误用）。无额外bbar derivative/error叠加；该flux公式精确含真实Q r_b，低bound直接涵盖它。

## 4. 有符号 inverse bound（与正式新C组合）
引入协作者严格b H^-1 flux norms ≤.527531440807/.510941552120/.433100422236，HODGE_CROSS_BOUND的共同δ signed true Gibbs cross。用以上PSD projection式直接 directed 区间加减，保留真符号：
|冻结root|pair2|pair4|pair5|
|---|---|---|---|
|0 inverse|[-.111342751,.115902479]|[-.107149930,.109848511]|[-.092154345,.087459561]|
|1 inverse|[-.111295779,.115812896]|[-.107093182,.109782848]|[-.092095783,.087421433]|

主管当前 C_new candidate区间 pair2[-.2273179055,-.0758586510], pair4[-.2352157271,-.1015457273], pair5[.2556955127,.3900698345]（formal parameter/fixture尚在最终确认，本报告明确条件）。组合出
|冻结root|pair2|pair4|pair5|
|---|---|---|---|
|0 complete candidate|[-.338661,.040044]|[-.342366,.008303]|[.163541,.477530]|
|1 complete candidate|[-.338614,.039955]|[-.342309,.008238]|[.163599,.477492]|

因此pair5两root严格结构下稳定正（待C_new formal），pair4距排零约.0083，pair2约.040，不能标全过。独立C与cross区间相加保守；可考虑在同一个Gaussian参考上对 C_new+.5〈Y,Z〉联合算有号Poisson残差，利用可能的协方差抵消，而不是另购数据或删交叉。根本对象仍是完整实际主动 finite-g/H noisy movie 与尺度 θ，远未证明。所有JSON、source SHA和组合假设保留。
