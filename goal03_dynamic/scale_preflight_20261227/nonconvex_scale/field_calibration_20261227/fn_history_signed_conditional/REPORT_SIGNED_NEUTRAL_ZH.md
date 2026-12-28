# 真被动四次 Gibbs 的中性条件逆与有符号双残差证书
独立共轭场连续尺度路径（R3–5），静态数学推导/旧规则已知密度积分；不读取任何时间箭头样本，不新增物理采购、不触碰原零场离散 MH、不使用确认或 Phase04。本结果仍不足以证明额外临界 θ。

## 1. 严格改进：中性条件谱隙至少 2η

在工程 D=1 的实正交 Fourier 坐标中，均匀零模 x 和全部非零实模 y。真实有限截断值
U(x,y)= 1/2 Σ(K+r)|φ_k|² + u∫φ⁴/24，参考常场 H=0（加常数共轭场不改变条件 μ_x(y)）。
固定 x，条件 Hess_yy U ≥ diag(K_k+r) ≥ η I，η=9+r>0。每个非零 Fourier cos/sin 对受空间平移的非平凡二维正交表示；T³ 平移下没有固定非零向量。截断对空间平移封闭；实际 camera A/B closure charges 用整数相加均为0，径向多项式亦中性。高-only triad 壳 trial 和 generator/marginal centering 都保持此中性空间。

记 A_x=−L_{y|x}，L_{y|x}=Δ_y−∇_y U·∇_y。对于中性光滑紧支撑 f(y)，条件梯度向量按非零 mode 表示等变；因 Gibbs 条件平移不变，E_x ∇_y f=0（这是向量固定空间为零，不声称每个非中性 f 的导数均零）。条件 η-Poincare 对每个梯度分量给 E_x||Hess f||²≥η E_x||∇f||²。Bochner 分部恒等式：
    ||A_x f||² = E_x ||Hess f||² + E_x[(∇f)^T Hess_yy U (∇f)]
                ≥ 2η E_x||∇f||² = 2η〈f,A_x f〉.
此为对真四次势的非微扰严格不等式，不是Gaussian/Wick闭合。

**谱域**：在每个固定x的有限维欧氏空间，U为平滑多项式且强凸；正四次最高项 ∫y⁴≥||y||⁴，径向梯度的三次主项及 ΔU 的二次增长使Gibbs ground-state transform的Schrödinger势 |∇U|²/4−ΔU/2 平滑、全局有下界且趋于+∞。故标准 Friedrichs 自伴闭包由光滑紧支撑函数提供 graph core（等价地用椭圆正则化和径向 cutoff 的能量估计扩展 Bochner）。T³平均保留 compact support、与自伴生成元对易并在 graph norm 为收缩，故平均后的中性 core 对中性约化谱空间仍稠密。按 graph norm 取极限，L²与能量内积连续，Bochner不等式扩至完整约化算子域。若中性空间谱投影在 (0,2η) 非零，取有界闭子区间上的谱向量即违反 ∫λ²dν≥2η∫λdν。核仅常数（零 Dirichlet 意味函数常数），得中性条件 Poincare
    Var_x(f) ≤ E_x||∇_y f||²/(2η).
该证明对每个 x 成立，不要求 x=0 的额外奇偶性或高斯条件独立。

## 2. 低高反馈与压缩逆：不需要全局低gap作为误差分母

令 A=−L_p 为真实完整被动自伴非负生成元，总空间中性。P=E(.|x)为正交投影，Q=I−P。对任意中性 form-domain f=p(x)+q(x,y), Qf=q；高梯度不受p影响。条件中性不等式积分给
    E||∇f||² ≥ E||∇_y q||² ≥ 2η||q||².
若 a∈Q 的中性子空间（均值自然为零），由 operator inverse energy variational characterization（已独立证明实际全局 gap>0 确保 mean-zero 逆存在），
    〈a,A^-1 a〉 = sup_f {2〈a,f〉−E||∇f||²}
                 ≤ sup_q {2〈a,q〉−2η||q||²}
                 = ||a||²/(2η).
对称正算子压缩 T=Q A^-1 Q 在中性Q空间满足
    0 ≤ T ≤ I/(2η).
这里不要求条件低导数的正则性、不做任何无穷维Schur inverse域交换。中性场平均可投影任一试函数，不会减小变分值。

形式上若 p(x) 导数可选至 −E(∂_x q|x)，低消元后的精确二次型为
    E[||∇_y q||² + Var(∂_x q|x)].
即负反馈（从全能量优化掉低导数）不是任意扣除高模梯度；任何未证 derivative minimizer 可达的情形只用上一严格不等式，其不依赖等式。故全局 R5 gap .75676 不控制该 signed 高中心误差。

## 3. 完整主动源的精确中心与 signed PSD contraction

对 B 的弱主动一阶 K_B，f,c均仅依赖 y，h_p=fL_p c−cL_p f，每个固定 x 自伴积分给 P h_p=0；实际原Gaussian+high-shell ψ0 trial 为中性 y-only，P L_pψ0=0，故 b=R0=h_p−L_pψ0∈Q。对真实 V_g=β·∇，由空间平移等变 β 得 F_g=V_g*1 中性。令 bbar(x)=E(β0|x)，G=bbar∂x 为保守梯度。条件 BL 上包 E||y||²，给 bbar 全局有界（β0为有限模二次），积分 primitive 至多线性，添加小系数仍能定义真 confining Gibbs。B 的一阶系数对纯保守 perturbation 为零，故可用 Ṽ=V_g−G。对仅依赖x的任意 test φ，有〈Ṽ*1,φ〉=E[(β0−bbar)φ']=0，严格 P F̃=0；F̃=F_g+bbar'−bbar U_x。χ̂ 中性 y-only，则 a=Rχ=F̃−L_pχ̂∈Q。完整源含均匀模 fluctuation，不能把β0整体删掉。

**去除 spline derivative 的下一步**：精确恒等式 P F_g=−bbar'+bbar E(U_x|x)（对低 test 分部）；因此
    a = Q(F_g−L_pχ̂−bbar U_x).
即 ||a||²=E Var_x(F_g−L_pχ̂−bbar U_x)，〈a,b〉=E Cov_x(F_g−L_pχ̂−bbar U_x,b)。若用任意已知 w(x) 近似 bbar、仍精确条件投影，则 a_w=Q(F_g−L_pχ̂−w U_x) 严格中心且
    ||a−a_w||²=E[(bbar−w)² Var(U_x|x)]≤E[(bbar−w)²(B0+B1 x²)]
由原已证明 conditional BL B0,B1。该式将 conditional bbar 与 derivative 误差分离，不让数值近似污染Q空间。这仍需要 bbar 与条件 covariance 的认证；本文数值只复现旧 spline derivative 名义积分，不冒充严格中心。

真实系数 exact residual identity（原同一符号约定）：
    K_B=E[r_g−χ̂ b]−〈L_p^-1 a,b〉=C+〈a,T b〉.
由 0≤T≤I/(2η)，自伴算子中心平移 T−I/(4η) 满足 ||T−I/(4η)||≤1/(4η)，所以
    C+(〈a,b〉−||a||||b||)/(4η)
       ≤ K_B ≤
    C+(〈a,b〉+||a||||b||)/(4η).
原包 ±||a||||b||/η 的 halfwidth 严格缩至1/4；保留真实 signed inner product center，不把正负反馈绝对化。算子层上该收缩 sharp：二维 PSD cap 允许投影 T=(1/(2η))[[1/2,±1/2],[±1/2,1/2]]，对正交a,b达等号；无额外信息不能继续任意缩。原任意 y-only 或全场 Ln control 的零均值修正可以保留于 C；名义 quadrature 未证精确时不按测得效果挑 selected C。

## 4. 实际参数的严格有理常数（工程/物理单位）
按旧校准声明小数r及u=R/3为精确有理数，从原已审核gap certificate读取；实际 Fourier modes 整数核验 Kmin=9，高模式数122/256/514。Python Fraction 精确，gap向下12位、1/(4η)向上12位；不依赖QMC。
| R | r | u | 中性条件工程gap≥2η | 物理≥2η/(R/3)² | signed radius factor≤1/(4η) |
|---|---:|---:|---:|---:|---:|
|3|1.4523611275675177|1|20.904722255135|20.904722255135|.023918040810|
|4|−.0783919686473071|4/3|17.843216062705|10.036809035271|.028021854258|
|5|−1.9815948315247183|5/3|14.036810336950|5.053251721302|.035620628049|

这些是**中性固定x条件 gap及压缩逆 cap**, 非全被动谱隙≥此数，更非实际主动gap。全被动gap仍用原严谨 R3/4/5 包，不改旧实验。

## 5. 原来512×2数学Sobol规则的独立复算和新 signed 名义值
R3/4保持原7个高对称cubic dual及独立Galerkin，R5保持旧3壳×7 cubic dual residual最小化。全场固定 Gaussian proposal、精确generator表达式与旧seed 202612281701/02相同，两根互换拟合/积分；条件 splines 21点x=0..5，实际每点512 nodes。旧 beta 逐项复核1e−9、旧 residual乘积和基准mean 1e−8 与原文件一致；新输出所有A/B 6pair，不挑 pair 或根。C 的 controlled 版本继承前一独立规则冻结的 Lp ψ_g 零均值控制，没有新拟合其权重；同时保留未加该control的名义区间。以下为B三 closure pairs (2,4,5)，仅积分候选：
| R/root | pair2 | pair4 | pair5 |
|---|---|---|---|
|3/0|[-.231827,-.207989]|[-.274275,-.201906]|[.500724,.536307]|
|3/1|[-.210377,-.179861]|[-.240195,-.183382]|[.438503,.481685]|
|4/0|[-.204506,-.094139]|[-.217679,-.120698]|[.291499,.414103]|
|4/1|[-.269945,-.161854]|[-.268307,-.150842]|[.266571,.375494]|
|5/0|[-.327728,-.057292]|[-.451207,-.037798]|[.177812,.548341]|
|5/1|[-.230922,.035800]|[-.339241,.011626]|[-.023430,.380842]|

原 high product 的 nominal符号排零 R3 6/6、R4 2/6、R5 0/6；新 signed 中性受控 R3 6/6、R4 6/6、R5 3/6。R5第二个数学规则三pair仍全部跨零，**不能忽略**。未加零均值控制的名义排零分别6/6、3/6、2/6；留出间差异并不小。已知 Gibbs Sobol只有数值预检、真实条件bbar及所有矩未严谨积分，排零数不能算 Gate D PASS。没有真实时间箭头、确认、Phase04或额外 θ 的证据。R5需继续真条件残差/静态精度修复，不能只用第一个数学规则。

下一可严格矩阵 refinement：令 Z=(a,b1,b2,b3)，G=Gram(Z)，U=G/(2η)，T_Z=〈Z,A^-1 Z〉。任意合法中性试函数 φ 的能量 E 与 B=〈φ,Z〉，若 E正定则 L=B^T E^-1 B≤T_Z（变分），且 T_Z≤U。若半正定用同一线性空间的可逆子基或验证伪逆条件。由 0≤M=T_Z−L≤D=U−L，D/2±(M−D/2) PSD，有限矩阵的 Cauchy 再给
    (T_Z)_ij ∈ (L_ij+U_ij)/2 ± (1/2)√[(U_ii−L_ii)(U_jj−L_jj)].
该严格矩阵不等式保留已知有符号 lower contribution；下一步只用独立静态数学节点验证是否真有改进，不能据R5第二根结果挑候选。
