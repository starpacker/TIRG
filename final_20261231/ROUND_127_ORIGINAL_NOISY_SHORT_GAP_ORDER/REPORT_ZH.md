# R127 — 固定原高斯噪声下，原相机 A/B 真实五帧短窗 KL 领先系数严格有序
**真正的原 R3 连续主动稳态，同一实际相机、同一噪声、同样五帧：h↓0 时两台均为正的 h² 阶，B 的领先系数严格大于 A。** 这不是弱驱动或弱噪声近似。实际冻结 h=.004 的严格有限窗排序是另一独立旧证据；不能从短窗极限外推到所有帧距或三维临界族。无新增积分、确认或物理观测改动。

## 1. 精确的一般固定噪声短窗定理
取有限盒真稳态 X、diffusion D、全偶反演、漂移 b 与 j=b−D∂logρ。线性相机 C（实正交坐标），固定正定测量噪声 Σ，各帧独立 N(0,Σ)。信号有共同均值，减去即可。n 帧的时刻为 h t_l (t_0=0, t_l+t_(n−1−l)=T)，即对称的真实时间网格。令 c_l=t_l−tbar。记 U=CX+N(0,Σ/n)，v(U)=E[Cj(X)|U]。
证明
    lim_(h↓0) I_C(h)/h²
              = 2 Σ_l c_l² E[ v(U)^T Σ^(-1) v(U) ].          (1)
固定噪声情形和 R126 无噪连续路径的 h 阶极限严格不同。

## 2. 真实多时概率密度的导数与严格 KL 展开
φ_l(x)=φ_Σ(y_l−Cx)。共同零窗密度 m(y)=E∏φ_l(X)。以相同参考噪声乘积 Φ(y)=∏φ_Σ(y_l) 表示真实 p_h、倒放 q_h 的密度比。固定有限盒的原三次耗散漂移满足 L z≤C(1+z)−c z², z=||X||²，因此用 exp(δ z²) 截断 Lyapunov（δ小且正），可得真稳态任意平方指数矩有限。只在每个固定盒使用，不声明 R 一致。b 为多项式，故其任意有限阶矩同时成立。

说明严格展开：X_(h t_l)−X_0=√(2D) W_(h t_l)+∫_0^(ht_l) b(X_s)ds。对多帧高斯密度比作为全部状态坐标的函数在共同 X0 作二阶 Taylor。其各阶导数的 L^p(Φ) 范由常数、多项式和 exp(C_p Σ||x_l||²) 控制（直接高斯配方）。沿端点连线、稳态各时刻矩、Hölder 支付三阶余项 O(h^(3/2))。第一阶 Brownian 均值在给定 X0 时为零；漂移积分 h t_l b(X0)+o_(L^p)(h) 由短时连续与多项式矩。二阶交叉 Brownian Cov=2D h min(t_l,t_k) I，与 drift 交叉是 o(h)。这些证明 p_h/Φ=m/Φ+h p'_0/Φ+o_(L²)(h)，q_h 是同一 p_h 的倒放，不需反向 score 高矩。上述 Taylor 给
    p'_0=E[Σ_l t_l b·∂_l F
          +D Σ_lk min(t_l,t_k) ∂_l·∂_k F],
其中 F=∏φ_l(x_l) 在 x_l=X 取值。
倒放时 t_l→T−t_l；min 差为 t_l+t_k−T。故由共同态分部 Σ_k ∂_k=∂_X，
    p'_0−q'_0=2 E Σ_l c_l (b−D∂logρ)·∂_l F
              =2 m(y) (Σ_l c_l y_l)^T Σ^(-1) E[Cj|y].
注意 Σ c_l=0。零窗下平均读数 bar y 与所有中心化噪声对比独立，E[Cj|y]=E[Cj|bar y]，bar y 的噪声协方差正是 Σ/n。故
    ∫(p'_0−q'_0)²/m =4 Σ_l c_l² E[v^T Σ^(-1)v].
对真实原密度，因中心化及 Jensen，p_h/Φ 和 q_h/Φ 均≥exp(−E Σ_l||CX||_(Σ^-1)²/2)>0（一致于 h）。利用恒等式
    u log(u/v)−u+v=(u−v)²∫_0^1 (1−s)/(v+s(u−v))ds,
在公共 Φ 测度上用证得的 L² 展开和有界乘子收敛，得到 KL/h²=½∫(p'_0−q'_0)²/m+o(1)。证明 (1)。
对原五等距 t=0,1,2,3,4，Σ c_l²=10，领先系数恰是 20 倍的 **平均原噪声（Σ/5）下真实白化条件电流平方**，不是原单帧条件均方直接代入。

## 3. 原 R3 真 A、B 的有号验收
继承原条件连续稳态证书；原相机 a,b,c 的复噪声方差 ν 来自 [anchor.npz](https://github.com/starpacker/TIRG/blob/c9ec665462ebbb704e6e0d50c43dcc9d982338b2/out/steady/recovery012/anchor.npz)（ZIP64 stored 的 var.npy 用数值字节读取）：.0007476619160650642, .00043839161449976796, .0002236587457687685。实正交 cos/sin 坐标每分量方差 ν_i（实范数是复范的二倍）；采用保守 nu_low=.0002236587, nu_i_up=(.000747662,.000438392,.000223659)。
A 的原清洁条件电流平方上界 .0019383005641491767，来自 [speed.json](https://github.com/starpacker/TIRG/blob/c9ec665462ebbb704e6e0d50c43dcc9d982338b2/goal03_dynamic/density_hidden_stein/speed.json)；加噪条件投影只能降低该欧氏范，由 ν_min 得
    E[v_A^T Σ_A^(-1) v_A] < 8.667 .
原 A 同一连续稳态四腿真实正号 [density_phase_current/REPORT.md](https://github.com/starpacker/TIRG/blob/c9ec665462ebbb704e6e0d50c43dcc9d982338b2/goal03_dynamic/density_phase_current/REPORT.md) 保证非零条件电流对任意有限高斯噪声仍非零（Gaussian convolution injective；或用其原未白化四腿多项式，噪声条件均值不变）。故实际 A 领先系数严格正。

B 使用真实可见三角 J_i=u_i overline(Y_jY_k)，u_i=(Σ q_j²−q_i Σq_j)/(25Σq_j), q=(11.974,20.974,47.974)。真实配对 E J·j≥.00476343766（同一 [density_hidden_stein/REPORT.md](https://github.com/starpacker/TIRG/blob/c9ec665462ebbb704e6e0d50c43dcc9d982338b2/goal03_dynamic/density_hidden_stein/REPORT.md)）。给 J 代入平均观测 U，因各不同 mode 的圆噪声独立，条件均值仍为原 J(X)。用加权 Cauchy：
    E[v_B^T Σ_B^(-1) v_B]≥ (E J·j)²/E[J(U)^T Σ_B J(U)].
分母写成真实静态正系数多项式（R_i=|X_i|²）
    2 Σ_i ν_i u_i² [ E R_j R_k + (ν_k/5) E R_j +
                      (ν_j/5) E R_k+ν_jν_k/25 ].
用 ν 上界、[extended.json](https://github.com/starpacker/TIRG/blob/c9ec665462ebbb704e6e0d50c43dcc9d982338b2/goal03_dynamic/density_tri_variance/extended.json) 的真实校正后 Gram/mean 及原密度半径 .4251917227372341，全系数有理数，方差平方根向上取 10^-19 格，独立精确整数算术得
    denominator ≤ .0000023567341481310,
    B 领先白化平方 >9.627,
    B/A 领先系数比 >1.110 .
因此同一原三维实际 R3，五帧 **0<lim I_A/h²<173.34<192.54<lim I_B/h²**。存在一个正帧距邻域，在其中 B 的实际含噪完整五帧 KL 严格大于 A；没有对该邻域大小给出有意义认证。两相机在有限盒的最早非零 h 阶均为二阶信息（反序密度差一阶），且未来必须证明此条件与真正临界大盒极限的交换。原 R3 固定 h=.004 的独立严格排序仍使用原 R114 证书，不能将这些领先系数直接代入 .004。

## 4. D2/3 边界
本定理真正解决固定读出噪声的短窗时间幂与局部条件当前的全路径联系，并证明相机 B 在该真实物理盒不是仅在一个孤立帧距比 A 更可见。不属于临界指数，不证明实际 fixed-drive 临界族中领先系数相对不退化、不证明 Jp 压过 J²、不将窗 h→0 与 R→∞ 互换。Gate D 仍未通过。
