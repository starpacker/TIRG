# R5 中性中心全源 a_w：可计算 Wick 张量结构，尚不足的实际矩包
独立连续尺度真被动参考，不是原离散MH；没有读/购买时间箭头、确认或轨迹。固定旧 shell cubic χ̂、原energy cross-fit reg=1e−4 w(x)=w0+w1 x²+w2 x⁴，以及同一 Gaussian reference mass 2.9078145815721927，两个旧规则的冻结系数完整保持。本次是用解析 Fourier/Wick 结构作纯数学、浮点未认证 preflight；**无新的严格实际 Gibbs 数值上界**。

## 1. 完整源的低维 Wick 分解
令 x=φ0，y全非零模，A=-L_p。精确 a_w=Q(F_g−L_pχ̂−w U_x)。在真实μ中Q收缩，并消掉任意x-only函数，所以可将任意高Gaussian条件均值标量移除后再通过全真实密度比较。β空间梯度平方漂移的散度为零（对高mode的自变量偏导会留下零mode，梯度系数为零）；χ̂为完全对称非零三元neutral cubic，Δχ̂=0（两项收缩留下零mode而trial不含零mode）。故
   R=F_g−L_pχ̂−w U_x = (β+∇χ̂)·∇U−w U_x.
设 C=β+∇χ̂，C_p=∑_{q+l=p;q,l≠0} c(q,l)y_q y_l。c为原实际β、旧固定21 cubic系数的合成；若 p 不在实际球则c=0，而p=0只有β0，c(q,−q)=g K_q。对称c(q,l)=c(l,q)=c(−q,−l)。
   R = Q2(x,y)+Q3(x,y)+(u/2)x K4(y)+(u/6) K5(y) − w(r x+u x³/6)。
Q2 diagonal 系数 q2(k,x)=gK_k(r x+u x³/6)−(u/2)x w(x)。
Q3 在高三元中性(k,l,m) coefficient为
   [c(k,l)(K_m+r+u x²/2)+c(l,m)(K_k+r+u x²/2)+c(m,k)(K_l+r+u x²/2)]/3−u w/6。
Kn 的中性n元原高多项式对称 kernel f_n=Sym[c(k1,k2)]（n=4,5）。在协方差 s_k=(K_k+m)^−1 Gaussian 高模（E y_k y_l=s_k δ_{k,−l}），消掉 Gaussian y 条件标量，
   R̃ = I2(h2(x))+I3(h3(x))+(u/2)x I4(f4)+(u/6)I5(f5),
   h2=q2+3u x Tr f4, h3=q3+(5u/3)Tr f5.
一阶高 Wick chaos不可出现，因单一非零动量无法中性。令 S=∑s_q，T0=∑s_q c(q,−q)，Csum(k)=∑s_q c(q,k)，则对中性余下n−2 indices t，
   Tr f_n(t)=[T0+2∑_i Csum(t_i)+S∑_{i<j}c(t_i,t_j)]/binom(n,2).
此等式来源于收缩±q两坐标及被选pair内部、跨两组、完全余下三类；不逐项枚举515⁵。R̃条件Gaussian中心，但真实Q仍需使用；严格 ||a_w||_μ≤||R̃||_μ，且原已证明 ||a−a_w||_μ≤.209512/.223959（用户主任务另一报告）。

## 2. 真实对称高阶 kernel 范数和 contraction 无需 N⁵
在高 Wick tensor白化权重 ∏s 下，令 U2、U1、U0 依次为两个被选pair同2/1/0个标号时中性n元的加权c c'内积。对称化
   ||f_n||²=[U2+2(n−2)U1+binom(n−2,2)U0]/binom(n,2).
U2由加权pair-square charges与剩余n−2折卷积；U1固定共享q，仅对另外两索引 l,a 求和再乘剩余n−3折卷积（N³）；U0由两个pair-weight charge卷积与余下n−4折卷积。对称化有显著 signed抵消，直接用Jensen平均平方极粗。

为了计算高阶真实 contraction，在 Fourier charge p=q+l 的每个 block flatten row=(q,l)，column=(a,b)或(a,b,c)总charge−p。四次的block matrix显式6 pair和/6；五次 coefficient写
   [A_row+S_R+F_row·n_R]/10,
其中A_row=c(q,l)，S_R=c(a,b)+c(a,c)+c(b,c)，F_row(k)=c(q,k)+c(l,k)，n_R为triple中各mode重数。用加权triple矩 z0=∑weight，zS、zS²、zN、zSN、zNN；zN_k=3s_k conv2(t−k)，zNN_kl=6s_ks_l s_{t−k−l}+δ_kl zN_k（t=−p）。zS、zS²、zSN通过N³ triple charge分组即可。各block实际 Gram
    diag(sqrt(w_row)) * [z0 AA^T + zS(A1^T+1A^T)+zS2 11^T
      + A(F zN)^T+(F zN)A^T+(F zSN)1^T+1(F zSN)^T+F zNN F^T]/100 * diag(sqrt(w_row)).
总trace是真f5范数²，Frobenius Gram平方和为r=2（及r=3）contract norm²。r=1（及r=4）按row第一索引 q 累加block diag 因单mode charge唯一，故∑_q mass(q)²精确。f4同理。所有实际R5矩阵目前浮点，计划若有意义再用定点区间/有理卷积作 directed；不会把它伪装严格积分。

## 3. Mixed Wick connected graph 不等式避免 Minkowski 浪费
对固定x，V(x)=∑n!||f_n(x)||²。第四矩的Wick graph在四个标号顶点间边重数m_ij，行degree n_i，总乘数 ∏ n_i!/∏m_ij!，无自环。所有不连通图恰对应两pair分离，积分总贡献 3 E_x V(x)²（包含不同高degree的交叉方差）。
对于连通图选三种切分之一 (ij)|(kl)，对剩余连边tensor contraction用Cauchy，
   |graph|≤||f_i⊗_{m_ij} f_j|| ||f_k⊗_{m_kl} f_l||.
交叉 contraction norm²≤||f_i⊗_{n_i−m_ij}f_i|| ||f_j⊗_{n_j−m_ij}f_j||（flatten两矩阵的Hilbert–Schmidt内积）。记 A_nr=||f_n⊗_r f_n||²，再对x用 Hӧlder4，图积分绝对值 ≤∏四项 (E_x A_{n,n−m})^(1/4)。三切分选数学最小上包不是根据数据拟合；所有连通图乘数求和。n2 diagonal、n3单mode charge的A_nr(x)为标量多项式，Gaussian x moments逐项给出。n4(x)=(u/2)x f4；n5=(u/6)f5；精确E_x缩放。该数学上给混合L4 upper，不是假定各chaos独立或纯Gaussian总和。

## 4. 两个原冻结规则的实际数值预检与严格边界
| held rule | Gaussian R̃ RMS | 初粗Jensen block+parity L4 | actual contraction+parity L4 | mixed connected diagram L4 |
|---|---:|---:|---:|---:|
|0|1.755997|8.763747|5.032992|3.599011|
|1|1.814451|8.939483|5.205734|3.700959|

Gaussian L2 variance high degree2/3/4/5分别 root0 .923053/.285307/.402966/1.472199，root1 .927036/.480605/.404232/1.480361。实际高f4/f5对称范数用U类别和charge-block Gram两个独立计算相符≤1e−14。实际f4 contraction fraction root0 [.00274548,.00162186,.00274548]，root1 [.00274704,.00162461,.00274704]；f5 root0 [.00297755,.00095196,.00095196,.00297755]，root1 [.00297605,.00095552,.00095552,.00297605]。替代粗Jensen后 fourth/variance² envelope f4 55.88→4.463，f5 446.97→11.174（第二规则55.72→4.464、444.66→11.181）；mixed图把剩余triangle浪费再降。

精确有理toy中性四次90 tuple、五次360 tuple核验trace/U类别与charge块 pair-vs-triple公式；独立的256个混合degree图count与Hermite多项式积分一致；实际冻结R5三固定数学态完整 R 同真实原 Fourier drift/χ导数一致误差≤7.11e−15。toy本身无物理数据，先前±unit奇数中性为空的平凡toy也保留。

使用协作者已严格校验同Gaussian reference下D_p=||dμ/dν||_p（p2 1.7437191473、p3 2.200418316719、p4 2.998232766573、p6 6.269708107235、p8 14.0259484702），由
   ||a||_μ ≤ sqrt(D_p) ||R̃||_{2,ν}^{1−2/p} ||R̃||_{4,ν}^{2/p}+ε_bbar。
代入**尚未 directed 的** RMS/L4 envelope得到下列名义待认证上包：
|p|rule0|rule1|
|---|---:|---:|
|2|4.962005|5.111073|
|3|4.412415|4.552856|
|4|4.562487|4.711025|
|6|5.794650|5.985765|
|8|8.078244|8.344850|

最优现有p3也明显高于旧真Gibbs nominal source RMS~1.65–1.68，无法直接闭合当前signed point margin及保守primal包。故**本轮不投入更耗时的定点/NTT directed封装一个已知过宽的L4不等式**，不宣称实际a_w上界4.4严格成立。此负结果为具体矩误差瓶颈；建议优先联合signed source-primal negative norm/更精确真密度高矩的直接认证，而非继续增加物理样本。任何未来严格数值化要单独考虑原χ系数二进制/实际 g 的精确物理值语义差、c 权重有理/平方根的向外舍入、signed向量收缩、FFT卷积误差及密度比较精确输入；不能把浮点结果并进此前严格bbar certificate。

无真实新实验、无Gate D PASS、无额外临界θ结论。全部候选、失败粗包、改进实际 contraction 和 mixed图结果完整保留。
