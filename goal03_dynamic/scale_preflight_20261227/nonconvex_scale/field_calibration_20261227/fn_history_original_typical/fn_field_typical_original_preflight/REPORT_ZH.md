# 原零场 R3：典型 D3 中帧 c 流绝对 tail 费用审计与直接 bounded gate

只读原协作者 `TIRG_Phase03_typical` 归档及 FINITE_GAP_OVERLAP_ZH.md；原 r=u=1,H=0,g=.02,R3, h=.004。没有调用独立共轭场校准数据或 pilot，无新物理、无确认。所有物理总体不等式保留原证书数学与事件前提。

## 1. 原 D5 确实为中心观测窗口，有限帧距正信号

D_k 是原相机三个复读数 **中帧**各 ≤k×参考 RMS；C_k 才是全部五帧。A c covector W_{−c}=Y_a barY_b²，真实 m_h=E[(Y_{+h}−Y_{−h})/(2h)|Y_0]，real inner product 2Re。原 `main/fields.md`/`a_core.py` 的真实有限 h 有号配对下端 a_h=9.1726983420694e−6。原 archive 的 exact rational Laguerre/energy tail：p_U=P(D_k^c) upper，y_U=E1_Dc|W|² upper；扣费 e_k=J_{q_c}(h)/h sqrt(y_U)(d4 p_U^1/4 + l)，其中 source d4=.65725423018，l=.00459541947。上述程序 J 使用严格 Taylor 上包，不是把 Q 作为实际传播。

|mid k|p_U|y_U|signed tail fee upper|fee/signal|signed core lower|
|---|---:|---:|---:|---:|---:|
|3|.005920676776|1.355786382e−4|.001980909458|215.957|0|
|4|.000127793797|6.589407882e−6|.000174010457|18.9705|0|
|5|7.796697881e−7|8.911555412e−8|6.555269018e−6|.71465|2.617429324e−6|

D5 中帧 c 速度积分已正下界，非全电影 C5。W 的全二矩≤.001244640173949，则 E1_D5|m_h,c|²≥5.50435e−9。令 S=1_D5 W·(Y+−Y−)/(2h)；倒序奇、门偶，擦除区外等价于分区 KL。S 不全局有界（端点未截），但原归档严格二范≤.576550657366，P 与 Q 同二矩；由反序对合的 posterior Fisher/Cauchy，I(D5)≥2(E_P S)^2/E_P S²≥4.1219714528e−11 nat，正是原归档的微小 D5 区域 KL 条目；实际全部五帧 C5 的 A 正下界未付款，原 C6 才有 2.69467e−10 nat。不能把 D5 的正 c 条件变化直接宣称全五帧限幅或核心 Jp 主导。

## 2. 现有绝对 tail 费用对 D3 相差多远

固定实际 p_U,d4,l，要 e_3<a_h，须 y_U<2.907075016e−9，较现有 y_U 小46637.5倍。固定实际 y_U 则 combined d4 p_U^.25+l 必须 <.0008655053；现有 l=.0045954 即使 d4 消失也超5.3倍；若 l 完全消失，d4<.00312016，较 .657254 缩210倍以上。D4 现有 y 也需缩约360倍（若其他固定）。

甚至把 p,y **只作为比较 Gaussian 的精确值** 代入同样 Holder/norm fee，D3 p=.0003701837242,y=5.915762089e−6，fee=.000211998243，仍大于原 signal约23.11倍；D4 Gaussian p=3.376054862e−7,y=1.431377139e−8，fee=2.225639439e−6，数学上已可小于 signal，但并非真实 μ 的上界。D3 不是单纯 density ball 稍紧就能解决；需要直接有号 gated source 与实际传播，而非再扣绝对尾。表中 reference 数字为非物理积分诊断，不作实际置信或严格误差陈述。

## 3. 相机 D3 内的相位保留 bounded gate（源数学候选，尚无实际符号）

固定 p_i=|Y_i|²/V_i，χ(p)=1 (p≤4)，=0(p≥9)，区间内 χ=1−126 t⁵+420 t⁶−540 t⁷+315 t⁸−70 t⁹, t=(p−4)/5。C4、radial、倒序偶、phase charge 保持；W^{gate}_{−c}=Y_a barY_b² χ(p_a)χ(p_b)χ(p_c)。支持严格 D3，plateau D2。不修改原相机任何生成参数，仅是新的数学测试。参考 Gaussian 上 W 原二范² .000780331198、gate .000714424153（91.55% geometric energy retained），原/门 overlap .000729998472，差二范² .0000347584053。但这完全不是实际物理 signed current 保留比例，绝对 Cauchy 去除 fee 仍大。

直接 signed stationary IBP：\bar W(x)=E_η W^{gate}(Cx+η)，由于 detector η 独立及 μ 真实正则，E_Y Wgate·m0 =E_μ[ b·Cᵀ\bar W + div_x(Cᵀ\bar W)]（真实 orthogonal real coords，diffusion √2）。c gate 的非零散度不能丢。此一静态有号配对可以按固定 phase sector 扩展精确一般 Laguerre：对 charge m（本三腿分别 +1,−2,0），Z^m L_n^{(m)}(|Z|²)（负 charge 共轭），正交范 (n+m)!/n!，gate coefficient c_n=n!/(n+m)!∫ x^m e^{−x}χ(x)L_n^{(m)}(x)dx。两段紧积分为 polynomial×exponential，可精确有理和 e^-4,e^-9 向外界。实际 detector 条件算子使每项乘 (sqrt(s_latent/V))^{m+2n}。目前 0…16 阶数学 quadrature 及 Parseval 尾估计均存；不是严格 tail certificate。将该展开连同散度作用于真正 b，再选 source-only generator zero-mean controls 和原真实 g4 density center 定价，需证明余项（包括带 b 的高阶乘积）和源 residual 半径；不从 unconditioned sign 反推 gated sign。

有限 h 的真实 gated pairing 应写 E_μ[\bar W (P_h−P_h†)X_c]/(2h)，保留真实传播，不能仅用静态 IBP 或 OU surrogate 代替。可尝试 signed source Q-anchored Duhamel，且数学投影近似需在实际 density norm 付价。尚无可读量级 D3 finite-h 严格正下界，已有极小解析延拓结论仍成立；Gate D 未通过。
