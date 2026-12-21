# 比较势的配分与可预见漂移

单场比较律在原三维盒上有低成本的配分上包。半径 5 时，取下式指定的中心常数，\(Z_R\le1.034562435\)。若共享可见坐标的两份权重在最后一步共同除以 \(Z_R^2\)，此结果只解决正规化常数的上界。共享坐标的二阶权矩和观测路径 KL 都要另行控制。

## 测度、中心与符号

沿用[比较势与曲率](../density_stationary_lsi/PROOF.md)，并同[原二形式](../hodge_force/PROOF.md)独立核对符号。实 Fourier 场 \(X\) 满足 \(X_{-i}=\overline{X_i}\)，球 \(|i|\le3\) 中正负频率都计，\(K_i=9|i|^2,\ m=2.974,\ b=.824,\ q_i=K_i+m,\ Q=\operatorname{diag}(q_i)\)。令 \(\gamma=N(be_0,Q^{-1}),\ y=X-be_0,\ v=\sum_i q_i^{-1}\)。对 \(i+j+k=0\)，记 \(S=K_i+K_j+K_k\)，则完全对称的有序三腿核为
\[
 g_{ijk}=.01\frac{S^2-2\sum_{a=i,j,k}K_a^2+mS}{S+3m},\qquad
 J_i=g_{0,i,-i},\qquad
 \alpha=\sum_i\frac{.02K_i-J_i}{q_i}.
\]
重复腿计重。程序对每个有序动量对核对
\(g=.01(K_i+K_j-K_k)-[(K_i-K_k)q_i+(K_j-K_k)q_j]/[50(S+3m)]\)，且
\(\alpha=\sum_i.04K_i/(2K_i+3m)\)。因此
\[
 \Psi=\tfrac12\langle y,Qy\rangle-\tfrac12\langle X,(I+K)X\rangle
  -\tfrac1{24}\int X^4+\tfrac13 g(X,X,X)-b\sum_iJ_i|X_i|^2+\alpha X_0,
 \qquad \nabla_X\Psi=D-U=C.
\]
主动三次势带正号。把 Wick 中的零模移回 X 后二次补偿带负号，零模线性补偿带正号。三次期望恰好抵消二次补偿，故
\[
 M=\gamma\Psi=\tfrac12[(m-1)v-b^2]-(b^4+6b^2 v+3v^2)/24+\alpha b
 \in[2.782836379948092186776129,2.782836379948092186776130].
\]
本页的权为 \(w_R=\exp(\Psi-M-\varphi_R),\ Z_R=\gamma w_R\)。未减 M 的上包对应 JSON 中 raw。若分子使用另一人为中心，正规化常数也需乘同样的常数。

令 \(s^2=X_0^2/40+\|X_\perp\|^2\)，
\[
 \varphi_R=10.25[(s-R)_+^3/3+(R/2)(s-R)_+^2],\quad R=5,6,8 .
\]
引用上游的逐场 Hessian 配方，direct.py 独立核对
\(E_i=K_i+2bJ_i-8J_i^2\in[K_i,82]\) 及
\[
 40(2\max_{i\ne0}J_i/E_i)^2+
 \max_{k\ne0}\sum_{i+j=-k,\ i,j\ne0}\frac{4(g_{ijk}-J_i-J_j)^2}{E_i E_j}
 < c^2,\qquad c=.112113 .
\]
具体地，写 \(h=h_0+u,\ u_0=0\)，在 \(\|Xh\|^2/2-4\langle Xh,Ju\rangle\) 中完成平方。剩余三次项的零模用对角系数，其余按 k 分组 Cauchy，得修正前曲率下界 \(\|h\|^2+(1-cs)\langle u,Eu\rangle\)。因 \(10.25\ge82c\)，稳定项曲率至少补 \(10.25(s-R)_+\|u\|^2\)，合并后得
\[
 Q-\nabla^2_X(\Psi-\varphi_R)\succeq I+\kappa_R K,\qquad \kappa_R=1-cR.
\]
该不等式在穿过 \(s=R\) 的直线上按分段积分理解。令 \(z=Q^{1/2}y\)，
\(f(z)=\Psi-M-\varphi_R\)。白化后的曲率记作
\(I-\nabla^2 f\succeq \operatorname{diag}(\lambda_i)\)，
\(\lambda_i=(1+\kappa_R K_i)/q_i\in(0,1)\)。

直接核验 \(\log\gamma e^{5s^2}=\frac{5b^2/40}{1-5/(20m)}
-\tfrac12\sum_i\log(1-10a_i/q_i)<19.827\)，\(a_0=1/40,a_{i\ne0}=1\)。置 \(t_R\ge e^{19.827-5R^2}\)。因 \(s^j e^{-5s^2}\) 在尾段对 \(j\le8\) 递减，
\[
 \gamma\varphi_R\le 10.25R^3t_R/2,\quad
 \|\nabla_X\varphi_R\|_{2,\gamma}\le10.25R^2\sqrt{t_R},\quad
 \|\nabla_X\varphi_R\|_{2,\mu}\le10.25 R^2(1.1807880010842570\,t_R)^{1/4}.
\]
最后一项仅在换回真实稳态时使用，该处才调用[密度二矩](../density_mark_center/mass_checked.json)。配分上包不依赖 \(\mu\)。对 R=5 这里得到后两项小于 \(8.104\,10^{-21},1.503\,10^{-9}\)；[精细半径表](../density_stationary_lsi/radius.json)给更小的真实项。Jensen 给 \(Z_R\ge\exp(-\gamma\varphi_R)\)。

## 变分上端中保留时间信息

下面给出计算使用的不等式。设标准高斯坐标上 \(f\) 一阶连续、上有界、导数至多多项式，且 \(f''\preceq I-\Lambda\) 按直线成立，\(\Lambda=\mathrm{diag}(\lambda_i)\), \(0<\lambda_i\le1\)。令 \(G_i=\partial_i f\)，\(G_{i,p}\) 是其 p 阶正交 Hermite 分量。则
\[
 \log\gamma e^f-\gamma f\ \le\
 \tfrac12\sum_{i,p\ge0} d_p(\lambda_i)\,\gamma|G_{i,p}|^2,\qquad
 d_0(\lambda)=1/\lambda,\quad
 d_p(\lambda)=p\int_0^1\frac{(1-t)t^{p-1}}{\lambda+(1-\lambda)t}\,dt,\quad p\ge1 .
 \tag{1}
\]
这里 \(\gamma\) 在 z 坐标为标准高斯。

**证明。** 在原布朗路径 \(B\) 上用 \(e^{f(B_1)}/\gamma e^f\) 倾斜路径律。写
\(H(t,x)=E\exp f(x+\sqrt{1-t}\,Z)\)，其中 Z 为独立标准高斯。\(H(t,B_t)/H(0,0)\) 为密度鞅。对数 Itô 与换测度给出新律下的布朗运动
\(W_t=B_t-\int_0^tu_s ds,\ u_t=\nabla\log H(t,B_t)\)，且
\[
 \log\gamma e^f= E\left[f(B_1)-\tfrac12\int_0^1|u_t|^2dt\right].
\]
这里及下文 E 表示倾斜律下的积分。上述等式可先在密度及其倒数有界、二次变差有界的停时上应用，密度鞅有界且末端严格正，密度乘对数在有限区间有界，故由单调收敛得能量恒等式。亦可在新律下用 \(u_t=E[\nabla f(B_1)\mid\mathcal F_t]\) 直接控制平方可积性。W 在该过滤下有独立增量。

令 \(\mathcal A u=\int_0^1u_tdt\) 为从可预见平方可积过程到末端随机变量的有界算子，范数至多 1。用 \(B_1=W_1+\mathcal A u\) 和上曲率界，上式减 \(\gamma f\) 后每个 i 的贡献至多
\[
 \langle G_i(W_1),\mathcal A u_i\rangle-
 \tfrac12\langle u_i,[I-(1-\lambda_i)\mathcal A^*\mathcal A]u_i\rangle .
\]
在整个适应过程 Hilbert 空间完成平方，再用 Neumann 级数，得上端
\[
 \tfrac12\langle G_i,\mathcal B[I-(1-\lambda_i)\mathcal B]^{-1}G_i\rangle,\qquad
 \mathcal B=\mathcal A\mathcal A^*=\int_0^1 E[\ \cdot\mid\mathcal F_t]\,dt .
\]
对纯 p 阶末端 Wick 多项式，条件鞅 \(M_t=E[G_{i,p}(W_1)\mid\mathcal F_t]\) 由生成函数
\(\exp(a\cdot W_t-t|a|^2/2)\) 给出，故 \(E|M_t|^2=t^p\gamma|G_{i,p}|^2\)。不同阶的鞅增量在积分内正交。对确定性有界函数 h，条件期望截断未来增量，再交换积分，
\(\mathcal B\int h(s)dM_s=\int(1-s)h(s)dM_s\)。代入级数给 (1)，常数阶单独取 \(\mathcal B1=1\)。有限和先证，利用算子范数至多 \(1/\lambda_i\) 延拓到全部平方可积梯度。整个证明只用于理论估计，未生成任何随机路径。

用 \(d_p\le1/\lambda_i\) 即得到 direct.py 的较松价格，它也可以直接从反向相对熵的加权 LSI 推出。保留适应性后，高阶导数的全部成本不再按最差常数阶收费。

## 核、程序与判决范围

白化梯度为 \(Q^{-1/2}(C-\nabla_X\varphi_R)\)。按上游 Hodge 核，\(C_i\) 的四个 Wick 阶平方范为
\[
\begin{aligned}
 &1_{i=0}(.02\sum_a K_a/q_a-b(1+v/2)-b^3/6)^2,\qquad
 (m-1-(b^2+v)/2)^2/q_i,\\
 &2\sum_{a+l=i}\frac{(g_{a,l,-i}-b/2)^2}{q_aq_l},\qquad
 \tfrac16\sum_{a+l+j=i}\frac{1}{q_a q_l q_j}.
\end{aligned}
\]
capacity.py 枚举所有有序腿，三腿卷积中间动量不截球。对各项乘 \(d_p(\lambda_i)/q_i\)，求和后开方，再按三角不等式加 \(\|\nabla_X\varphi_R\|_{2,\gamma}\)，原因是 \(d_p/q_i\le1\)。平方除二并舍去 \(\gamma f=-\gamma\varphi_R\le0\)。对 \(p\ge1\) 用非负级数
\[
 d_p(\lambda)=\sum_{k\ge0}(1-\lambda)^k\frac{p!(k+1)!}{(p+k+1)!},
\]
递推每项向上至 \(10^{-39}\)，余和按首个未加项除以 \(\lambda\)。分数开方、指数的有限展开与正尾均向上。MGF 使用 55 位区间。结果见 [adapted.json](adapted.json) 与 [direct.json](direct.json)。

|R|直接法上端|适应性上端|未减 M 的适应性上端|
|---|---:|---:|---:|
|5|1.236408|1.034563|16.723501|
|6|1.292725|1.036593|16.756320|
|8|1.726386|1.042772|16.856205|

由同一梯度表还得 \(\mathrm{Var}_\gamma\Psi\le .047995105\)，只需把阶 p 的平方范乘 \(1/[(p+1)q_i]\)。复算从仓库根启动独立进程，默认不覆盖结果。

    python -B -X utf8 goal03_dynamic/density_stationary_weight/direct.py
    python -B -X utf8 goal03_dynamic/density_stationary_weight/adapted.py

projection.py 是早期全场曲率及标量平方分解的浮点诊断，未用于任何结果。未经稳定化的全场正曲率已有[反例](../density_stationary_lsi/PROOF.md)。配分证明无新统计事件，也不控制制备态、MH 步长、观测时间反演或 KL 指数。
