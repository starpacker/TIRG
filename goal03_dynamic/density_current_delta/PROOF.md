# 补偿主动二次场后的反向标记联合界

在原三维连续稳态，曝光内至少五条普通均匀腿的反向标记费用可从 1.768250 减到 1.234639。
单位为 \(10^6 E O_\Sigma/h^2\)。该费用仍只涉及原五帧读出的部分历史，不能推断完整符号、方向 KL 或标度。

## 1　联合二次型和补偿符号

沿用[联合流的实 Fourier 定义](../density_current/REPORT.md)。令 \(Y=X-.824e_0\)，
\(G=|\nabla_s X|^2,\ m=2.974,\ q_i=K_i+m,\ e=.02,\ \xi_i=4K_i/q_i^2,\ \delta_i=w\xi_i\)。
\(U\) 为原显式流，记 \(N(f)=\sum_i \xi_i\|\partial_i f-U_i f\|_{2,\gamma}^2\)，
\(\rho=d\mu/d\gamma\)。对任意实 f，
\[
 2\gamma[V f^2]+wN(f)=
 \gamma\!\left[f^2\!\left(\delta_\gamma(D-\delta U)+\sum_i\delta_i|U_i|^2\right)\right]
 +\sum_i\delta_i\gamma|\partial_i f|^2.
\]
改用同一 Y 上的辅助二次向量 A，要求
\[
 \langle KY,A\rangle=\langle KY,G-4Y^2\rangle-\sum_i q_i\delta_i Y_{-i}U_i/e,\quad
 \|A\|^2+\frac{\lambda}{L}\sum_i\delta_i|U_i/e|^2\le35\int Y^2G .
\]
只有三次项的目标系数相对[原核](../density_current/targets.py)多减 4，四次项的常数改为 35。
\(\langle KY,4Y^2\rangle=8\int YG\)。非零输出 k 的二次系数中
\((0,k)\) 给
\(K_k e\partial_k A_k=-8eK_kY_0-q_k\delta_k\partial_k U_k\)；
\(U\) 的导数为 \(-2emK_kY_0/(2q_k+m)\)。
由[逐壳移频](../density_multiply/PROOF.md)，取 \(t_i\) 为
\(\sqrt{1-\delta_i/\lambda}\) 的 32 位小数下取整，\(r=m+\kappa\)，
\(T=\sum_i t_i K_i/(K_i+r)\)。故在原联合流标量式中添
\[
 +8e\int Y(G-T).
\]
这里 T 带 \(t_i\)，与未加权的补偿方案有别。原有余迹
\(\sum_i\delta_i(1-t_i q_i/(K_i+r))\partial_i U_i\) 全部保留。
一阶导数增量按 \(\delta_i\le\lambda(1-t_i^2)\le\delta_i/(1-10^{-17})\) 控制。
二次场平方用上面第二式，换得 \(35Le^2Y^2G/\lambda\) 的局部系数。
分段弱分部与两侧半轴处理同[场证书](../density_gauge/PROOF.md)。

[form.py](form.py) 按 Bernstein 系数正向分部核对。[review.py](review.py)
另以五节点插值和开方消去检查两行全域，逐壳核对 135 个主子式。
二次场按三、四次轨道展开，有理核对全部 53、781 个非平凡轨道、122 个零腿输出及 522 个主元。
矩阵按 \(10^{-12}\) 最近格化并从每个对角扣块阶数个格，误差绝对行和不超过扣量。
两组证书均给
\[
 Q'(f,f)\equiv\gamma[f(b'+\eta H-V)f]\ge wN(f)/2,\qquad
 b'=B_*/2,\quad\eta=\lambda/2.
\]

|试探|w|λ|开段数|\(B_*\) 上端|
|---|---:|---:|---:|---:|
|[原权](audit.json)|.9|1.26462075|320|95.418269881920647|
|[新权](audit2.json)|1.35|1.215|360|106.019363906016475|

## 2　密度检验与联合流使用同一个 J

取 \(R=144,C=1.02,\ \mathcal E=\gamma|\nabla\rho|^2\)，
\(J=\mathcal E-R\|\rho-1\|^2+R(C-1)\)。由[频率 144](../density_high/REPORT.md)及
[常数方向费用](../density_outer/credit.json)，\(J\ge.565564686263593\)。
在[直接平方恒等式](../density_small_k/PROOF.md)中取 k 为零，换成此处的 \(Q'\)。
令 \(t=1/(1-\eta),\ u=R-tb'>0,\ P=Q'g+L_{\rm phys}\psi\)，
\(a=\gamma P,\ p^2=\operatorname{Var}_\gamma P,\ d=Q'(g,g),\ z=a/(d+tp^2/u)\)。
则
\[
 J+\frac{tw}2N(\rho-zg)+u\|\rho-1+tz(P-a)/u\|^2
 \le R(C-1)+t(b'-az).
\]
注意这里 A 的定义中 L 是辅助参数，\(L_{\rm phys}\) 才是真实生成元。
按[原极化与 Fisher 恒等式](../density_current_check/PROOF.md)记
\(Z=\sum_i\xi_i |U_i|^2-\delta_\gamma(\xi U)\)，\(P_N=(H_\xi+Z)g\)。侧项为
\(N(\rho)-N(\rho-zg)=2z\mu P_N-z^2N(g)\)。
[budget.py](budget.py) 以新有理系数重算 \(g-1\) 的全部核和梯度，逐图复用原四顶点核上包。
极化只需 \(\sigma\le.709455662369069\)，由[原完整二点核](../density_compensate_check/REVIEW.md)给出。
新的[第二行](price2.json)有 \(\mu P_N\le.592236,\ N(g)\ge.062479\)，故
\[
 J+(270/157)N(\rho)\le9.817416762426498752,\qquad
 N(\rho)\le5.379780651694726679.
\]
后一式已扣 J 的下端。第一行对照在 [price.json](price.json)，两行没有交叉使用系数。

## 3　对原读出的直接费用

[account.py](account.py) 使用[原有符号时间核价格](../density_multiplier_t/checked.json)和
[输入 G 矩](../density_multiplier_t/inputs.json)。半群始终采用已有定价，不把本页新的 \(\eta,b'\)
移入原传播估计。以 \(A_i,T_i,V_i,G_i\) 表示该回执的四行 units；
\(n_i=6,24,12,\ K_i=9,45,18\)。取 \(\sigma\le.689262880928201\) 自
[常数方向与能量联立](../density_outer/combined.json)。沿用[原余速球](../density_multiplier_t/PROOF.md)的 g，
令 \(G_*=\|g\|^2\) 和 \(\tau^2=\gamma G_*+\sigma\sqrt{\operatorname{Var}_\gamma G_*}\) 取各自上端。
费用三部分为
\[
 \sqrt{N(\rho)\sum_i A_i^2/(n_i\xi_i)},\quad
 \tfrac12\tau\sqrt{\sum_i(A_i^2+\sigma T_i^2)/n_i},\quad
 \tfrac12(\sigma\sum_iG_i+\sum_i A_i\|g_i\|_{2,\gamma}).
\]
[回执](account2.json)依次给 .903592、.239049、.091999，未舍入合计不超过 1.234639。

## 4　与同刻项的支撑联立

仅在本节考虑两个指定截面。沿用 [density_reprice](../density_reprice/cost.py) 的常数、
r6 及带风险下端。old 是其非常数部分；combined 额外加入
[2440 个代表](../density_rise_check/candidate3.json)的带符号源。
令 \(m_k=J+k\mathcal E=(1+k)J+kR(\sigma^2-.02)\)，
\(m_k\le B_k\) 取[原联合上端](../density_outer/combined.json)与[直接平方上端](../density_small_k/checked.json)。
令 \(M=9.817416762426498752,\ a_N=270/157\)，故 \(J+a_N N\le M\)。

第一种在 \(\sigma\) 上分 1200 格。使用原[负谱投影与常数平移](../density_outer/combine.py)，
每格有
\(m_{.1}\le\min_k\{1.1 B_k/(1+k)+(1.1/(1+k)-1)R(\sigma^2-.02)\}\)，
按符号取格端点。另有 \(m_{.1}+1.1 a_N N\le1.1M+.1R(\sigma^2-.02)\)。
设原平移为 c，原下端为 l，原预算 Y，舍入费用 \(\epsilon\)。
静态上端可取 \((c-l)\sqrt{m_{.1}/Y}-c+\epsilon\)，其中 c 在正系数处向上、负系数处向下，
额外保留全部舍入费用。与动态第一项联立即最大化
\(\sqrt{qm}+\sqrt{p(Z-m)}\)，顶点是 \(Zq/(p+q)\)，再限制于许可区间。
余速两项在该格内均随 \(\sigma\) 上升。

第二种见 [centers.py](centers.py)。对
[零权](../density_outer/zero.json)和[.10 权](../density_outer/joint.json)
的有理平移及多项式中心，保留 \(m_k\) 与 \(Y-m_k\) 两项。
若记 \(q=\text{raw}+\text{inverse},\ p=\text{P}\)，则静态费至多
\(\sqrt{q m_k}+\sqrt{p(Y-m_k)}-c+2\cdot10^{-12}\)。
这是[同一分解](../density_outer/joint.py)中对两个正交分账分别用 Cauchy。
缺陷上端涵盖原 .000000000001809 与代表行误差。
对 \(m_k\) 分 2400 格。取格下端 h，得到
\(\sigma\le\|tz(P-a)/u\|+\sqrt{(Y-h)/u}\)，此处所有系数来自 small_k 对应 k。
再取
\(J\ge(h-kR(\sigma^2-.02))/(1+k)\)，并对每个 \(r>k\)
用 \(J\ge(rh-kB_r)/(r-k)\)。两法都取全格最坏价，并和分开取界的价格择优。
[核对表](centers2.json)中的 peak 仅标记最坏格，各格上端已全部支付。

|读出范围|不保留中心，359 部分下端|保留中心，k=0|保留中心，k=.10|
|---|---:|---:|---:|
|old|5.487724|5.380506|5.452196|
|combined|4.020620|4.321406|4.069272|

以上各栏为替代上界。同刻部分没有支付全部跨阶返回与未选高阶源；
历史部分没有支付不足五个普通均匀腿的情形。没有新增样本、确认读取、物理初态或步长操作，
没有改变原误差要求、重开条件和 Gate D。

## 复算

在仓库根运行 python -B -X utf8 goal03_dynamic/density_current_delta/verify.py。
两套 Gram、标量和极化都由独立进程复验。可选 fit.py、offer.py 和 budget.py --fit 的浮点候选
不参与最终有理上端。后缀 2 的回执对应 --new。
