# 闭合三角三条传播腿的正向误差

原 B 单盒连续稳态在一帧内的非线性余项有下列正向范数上端。令 \(k=(a,d,c)\) 为 \((1,0,0),(1,1,0),(-2,-1,0)\)，\((i,j,l)\) 遍历三种循环排列。逐个有向复腿取模，未对壳或共轭配对额外平均。设
\[
 q_i=K_i+2.974,\quad \alpha_i=q_i,\quad\beta_i=q_j+q_l,\qquad
 F_i=D_i,\quad G_i=D_jX_l+D_lX_j,\quad
 \Psi_P(w)=D\cdot\nabla R_w P .
\]
\(D\) 是原漂移与比较 OU 漂移的差，\(R\) 为比较 OU 半群。下列三列均针对真实稳态 \(\mu\)，取整段 \(0\le w\le.004\)。

| K | \(\|\Psi_{F_i}\|_2\) | \(\|\Psi_{G_i}\|_2\) | \(\|\Psi_{F_i}\|_4\) |
|---:|---:|---:|---:|
|[9](k9.json)|4.682522|1.919081|29.141061|
|[18](k18.json)|4.087973|2.463364|25.661333|
|[45](k45.json)|3.154968|3.481689|19.855101|

回执中 whole 给整段，rows 含八个覆盖小格。第 r 项从零开始，覆盖 \([r,r+1]\times.0005\)。F、G、F4 对应上表三列，table 中记录有理向上取整的各秩质量和四矩、八矩中间量。对任意 \(u\ge0\)，稳态与 Jensen 还给 \(\|P_u \Psi\|_{p,\mu}\le\|\Psi\|_{p,\mu}\)。这些是末次真实传播的正向输入，逆端点、同刻项、噪声分母、启动与时间步须另行核验。

## 输入、接触与余项

沿用[原 B 相邻帧读出](../../goal03r21/edge.md)的 \(u_i=K_i+3,\ I_i(h),w_i\) 和 \(h=.004\)。实际权仍为 \(hw_i/I_i(h)\)。在传播方程中取
\[
 \mathcal K_i(t)=\frac{e^{-\alpha_i t}-e^{-\beta_i t}}{\beta_i-\alpha_i},
 \quad\alpha_i+\beta_i=80.922.
\]
因三条腿彼此不相反，\((L+\beta_i)X_j X_l=G_i\)，且 \((L+\alpha_i)X_i=F_i\)。原两次传播恒等式的双积分在 \(\mu O/h\) 单位为
\[
 \sum_i\frac{w_i}{I_i(h)}
 \int_{u+w\le h;\ u,w\ge0}
 \mathcal K_i(h-u-w)
 \Re\mu\big[G_i^- P_u\Psi_{F_i}(w)-F_i^-P_u\Psi_{G_i}(w)\big]du\,dw .
\]
若改回以原 \(I_i(h)\) 为卷积核，会要求将 \(.026\) 和 \(.052\) 各自乘入原端点。这里全程使用 \(\mathcal K_i\)，不存在这些校正。

[budget.py](budget.py) 使用[相位正向证书](../density_phase_force/PROOF.md)的整数核、全动量分箱、四顶点 Cauchy、实部 Fock 高矩和 \(\sigma\) 转移。仅替换输入与输出动量。\(F_i\) 的输出动量是 \(k_i\)，\(G_i\) 的输出动量是 \(-k_i\)，它们均非零。对 \(D_jX_l\)，每个有序 n 次核给 n+1 次升阶词和含一个 \(-l\) 的 n−1 次接触词，后者的系数乘 \(n/q_l\)，其余 n−1 个槽仍按有序列表求和。另一支交换 \(j,l\) 后相加，保留全部符号。两次顶点均允许零模，输出至多为 5 和 6 阶。故原 7 阶容量足够，所有向上取整与溢出检查沿用。[cross.py](cross.py) 以普通幂的有序线性、二次、三次力出发，逐条乘场重新 Wick 排序，完整重建输入。随后直接以原精确顶点在 \(w=0\) 核验两个收缩和及一至三阶质量分箱。

## 同刻源的单位核验

[lag_weights.py](lag_weights.py) 独立按指数差商检查[同刻源](../density_tri_lag/tri_source.py)的三向相机权和每一个 OU 频率的有理卷积区间，重合时用极限 \(h e^{-\lambda h}\)。\(W_i'(0)=2\Re\mu X_jX_l LX_i\)，由 \(\mu L(X_iX_jX_l)=0\) 可将末项 \(q_i\mu X_iX_jX_l\) 写为 \(q_i\sum_t\mu X_{\ne t}D_t/80.922\)。故静态源按 \(2\cdot 10^6\) 计，OU 项在原相位的 \(500000/\mathcal K_i(h)\) 单位下另乘 2，两者再各乘 \(w_i\mathcal K_i(h)/I_i(h)\)。按动量壳顺序，共有 38、37、36 个不同 OU 频率。三向各 \(|w_i\mathcal K_i(h)/I_i(h)|<1\)。相位源的[接触符号](../density_phase_lag_audit/PROOF.md)继续适用。

设 \(U=2^{58},R=2^{52}\)。两词均为漂移时无端点因子，最大单项误差为 \(7704/U+50/R<3.79\cdot10^{-14}\)。只有一词为漂移时，舍入单幅、单率与至多三条协方差后乘以至多 \(2\max_i(\alpha_i,\beta_i)<138\)，误差至多 \(138(554/U+5/R)+1/U<4.19\cdot10^{-13}\)。均小于原每项 \(5\cdot10^{-12}\)。三腿与四腿之间即使计入动量不符的配对也至多 \(\sum_l\binom3l(4)_l=73\) 种，覆盖向零舍入。权重误差作用于各方向的近似源，原网格误差按真权支付。这项标量核验不独立认证全部高阶定价。

## 复算

在仓库根目录单线程执行。前两项仅交叉检查，第三项全量比对六个正向场的整段与全部时间格。

~~~powershell
python -B -X utf8 goal03_dynamic/density_tri_force/cross.py
python -B -X utf8 goal03_dynamic/density_tri_force/lag_weights.py
python -B -X utf8 goal03_dynamic/density_tri_force/budget.py
~~~
