# 高频平稳方程对三壳反向标记的共同限制

在原三维连续稳态，近频带边界的高阶响应受真生成元方程约束。保留这些方程后，三壳平方范的上端由 \(1.683806\) 降至 **\(1.457537\)**。同一约束同时作用于 A1、A2 和 A3，只需各路径的反向主项之和有共同上端 \(\sqrt{q N(r)}\)。本页没有估算实际 q。演示使用 [OU 五个负范](../density_mark_project/cost.json) 与若干条件 q。表中同刻项和标记均以 \(10^6 E[O_\Sigma]/h^2\) 为单位。

|q|原联合上端，逐 q 取旧中心|新上端，固定同一组参数|
|---:|---:|---:|
|220|23.720774|21.661525|
|260|25.326110|23.100415|
|320|27.521326|25.090352|

没有新增抽样、物理轨迹或确认数据访问。这里限定于原比较高斯和真实稳态，未付反向速度的剩余项、初态、离散时间步或传播核本身的近似费用，不能推出方向信号的符号或临界标度。

## 1　高频平稳检验

沿用[原联合平方证书](../density_shared_cam/PROOF.md)，所有内积相对比较高斯 \(\gamma\)。令 \(H\) 为正 OU 算子，真生成元 \(L=-H+D_{\rm drift}\cdot\nabla\)，\(r=d\mu/d\gamma\)，四阶试探 g，\(R=L^\dagger g\)，\(x=H^{1/2}(r-g)\)。记
\[
 N(r)=\sum_{K_i=9,18,45}\xi_i\|\partial_i r-U_i r\|_2^2,\qquad
 \xi_i=4K_i/q_i^2 .
\]
实坐标求和包含各个相机壳的完整立方轨道，\(U\) 为原二次流。旧证书有
\[
 \|x-h\|^2+\theta p N(r)\le B,\qquad
 h=(1-\theta)h_0+\theta h_1,\quad p=.675/\ell_1 .
\]
直接读取 [paired.evaluate](../density_shared_cam/paired.py) 的 radius2 上端 B。采用 \(\theta=1\)，第二中心取 \((v_1,t_1,s_1)=(-27539634,-8660706,7228191)/10^8\)。第一中心的权重为零。下面的恒等式也适用任意 \(0<\theta\le1\)。

对实不变有限多项式 z，设 \(v=H^{-1/2}(I-\Pi_0)Lz\)。由 \(\gamma rLz=0\)，以及 \(\gamma(r-g)=0\)，
\[
 \langle x,v\rangle=-\langle R,z\rangle .
\]
因此对 \(\beta\ge0\)，有同一个 x 的新球
\[
 \|x-h-\beta v\|^2+\theta p N(r)
 \le B+2\beta\langle R,z\rangle+\|h+\beta v\|^2-\|h\|^2=:B' .       \tag{1}
\]
右端 \(2\beta\langle R,z\rangle\) 的正号不可略去。这里使用 \(\beta=.9\)。这一步在原有限矩阵证书完成之后使用真实方程，不改变旧 7959 列矩阵及其逆的上包。平稳分部成立所需的任意有限多项式矩由[密度尾性](../density_form/PROOF.md)保证。

直接把原全空间形式 \(b+\eta H-V\) 的右端换成 \(w\sum_i\xi_i\|2\partial_i f-D_{{\rm drift},i}f\|^2\) 会失败。取 f 为沿任一相机余弦模平移比较高斯的密度平方根。平移幅 a 趋于无穷时，形式至多为四次，右边的三次力在本模有非零投影，平方主项为正六次，而 \(2\partial f\) 只有一次。故不能对全部测试 f 给出这样的正 w。这不排除只对真实 r 的更强证书。式 (1) 作用于原反向主项，余速仍须另付。

## 2　选择高阶多项式并保留交叉

对规范闭合词 I，使用 [伴随的轨道平均](../density_adjoint4/PROOF.md) \(U_I\) 和 \(w_I=\|U_I\|^2=m_I c_I/o_I\)。以下系数除另注外均为乘 \(U_I\) 的原始系数。第 n 阶词的 \(\lambda_I=2.974n+9k,\ k=\sum_{j\in I}|j|^2\)。令 \(P=\mathcal N g\)，\(\mathcal N\) 是 N 的二次型算子，\(A=R+1.35P\)。对 \(n\ge6,\lambda>144\)，旧中心满足
\[
 H^{-1/2}h_0=(1+t_0)R/[2((k_0+\ell_0)\lambda-144k_0)],\qquad
 H^{-1/2}h_1=(1+t_1)A/[2((k_1+\ell_1)\lambda-144k_1)] .
\]
只在下表的四个子块，取
\[
 z_I={\rm round}_{10^{-18}}
 \left(a_{n,k}\ {\rm round}_{10^{-18}}
 \frac{A_I}{2((k_1+\ell_1)\lambda_I-144k_1)}\right).
\]

|n|k|频率|轨道数|\(a_{n,k}\)|
|---:|---:|---:|---:|---:|
|6|16|161.844|1108|.78|
|7|14|146.818|638|.88|
|7|16|164.818|1411|.72|
|8|14|149.792|953|.75|

[spectral.py](spectral.py) 将三、四次的闭合子词全部按槽标记划分合并。六阶还包含二加四和三加三的一条收缩边，允许零动量。遵循[伴随的式 (1)](../density_adjoint4/PROOF.md)和[相机极化核](../density_mark_center/PROOF.md)，除幂系数乘 \(o_I/m_I\) 即上式所用轨道平均系数。逐块严格核对 \(\sum_I w_I R_I^2,\sum_I w_I A_I^2\) 均在旧整数分箱内。其他子块的 z 高阶部分取零。

[stationary_probe.py](stationary_probe.py) 对每个 n 阶输入保留全部输出阶不超过 n 的真 \(Lz\)。先加 \(-\lambda_I z_I\)，再选一条导数腿和 b 条余下收缩腿，经[有序顶点](../cubic_control/lift.py)生成 \(0\le j\le\min(3-b,1+b)\) 个新腿。输出阶 \(n-1-b+j\)，被选同波矢的位置数和所有重数均保留。上面四组在归并后共 408656 个输出键。每项用整数原分母 \(10^{18}c.B\)。还以独立方向核对 \(\langle R,z\rangle=\gamma g Lz\)，右式只取输出不超过四阶，等号逐个有理数成立。

## 3　低阶补偿和升阶余量

低阶控制由 [completion.py](completion.py) 从原 [11592 列整数算子](../density_patch/staged_transfer.py)提议。原始目标为近似抵消至五次的 \(H^{1/2}h+Lz_{\rm high}\)。提议阶段用了 \(\theta=.825\) 及文件中的 TARGET，最终检验采用已保存的整数向量 [zlow.json.gz](zlow.json.gz)，无需假定迭代的误差或目标参数与最终相同。每个低阶系数格距 \(10^{-28}\)。重算其 \(Lz_{\rm low}\) 至五次全部输出，并再验证一次 \(\langle R,z_{\rm low}\rangle=\gamma g Lz_{\rm low}\)。两部分给出 \(\langle R,z\rangle\) 约 .54585525。

在低阶，对 \(d=\lambda-144,\ \phi_j=1-d/(d+\lambda\ell_j/k_j)\)（\(\lambda<144\) 时置 \(\phi_j=0\)），令 \(F_j=2[(k_j+\ell_j)H-144k_j](g-1)\)、\(J=L^\dagger1,\ Z=\mathcal N1\)。非空词上精确使用
\[
 \begin{aligned}
 2\ell_0 H^{1/2}h_0&=\phi_0[(1+t_0)R+t_0F_0+s_0J]-l\,{\bf1}_{\lambda<144}R,\\
 2\ell_1 H^{1/2}h_1&=\phi_1[(1+t_1)A+t_1F_1]+s_1[\phi_0 J+1.35 Z].
 \end{aligned}
\]
此处 \(s_1\) 所乘的 J 来自原第一中心的逆列，故确用 \(\phi_0\)。[response.json](response.json) 的 completion.series 前七个数为各列与 v 的内积，依次对应 \(1,l,t_0,s_0\) 与 \(1,t_1,s_1\)，最后一个为 v 五阶以下（含五阶）的平方范。

两部分剩余全部是无收缩升阶。原[升阶对称投影不等式](../density_patch/PROOF.md)适用于任意输入 n。对 j 个新腿、\(m=n+j-1\)，
\[
 \|\Pi_m v_{n\to m}\|^2\le
 \frac{m!}{(n-1)!}\sum_{|I|=n} w_I z_I^2
 \sum_{i\in I}q_i
 \sum_{P\ \mathrm{ordered}:\,\sum P=i}
 \frac{b_j(P)^2 c_P}{\lambda_I-q_i+\lambda_P}.
\]
这里 \(j=2,3\)，\(b_2=(\lambda_P-q_i-44.174)/100,\ b_3=-1/6\)。低阶部分只将越过五次的三个分支纳入，高阶部分纳入所有升阶。逐输出次数将范数相加所得六至十阶上端分别约 .103298、.110945、.221143、.320159、.084841。计算未截去真实 r 的任何阶。

## 4　由球到价格

令 \(v=v_{\rm kept}+v_{\rm lift}\)。低阶使用上述精确内积。六至十阶逐频率取
\(c_{n,k}\ge\|h_{n,k}\|\)，由原两中心频率范上端按权相加。记
\(C_n=\sum_k c_{n,k}^2\)，
\[
 D_n\ge \sum_k\left[2\beta\langle h_{n,k},v_{{\rm kept},n,k}\rangle+
              \beta^2\|v_{{\rm kept},n,k}\|^2\right].
\]
表列四个选中子块按完整有理振幅直接取交叉，其余用 \(c_{n,k}\|v_{{\rm kept},n,k}\|\)。令 \(a_n\) 为上节升阶范上端。则新中心该阶范至多
\(b_n=\sqrt{C_n+D_n}+\beta a_n\)，且该阶对式 (1) 的平方范差至多
\(D_n+2\beta a_n\sqrt{C_n+D_n}+\beta^2 a_n^2\)。这保留了未知的原中心平方项在差内的消去。所有平方根向上取整。证得
\(B'\le40.3588935531538251\)，故 \(N(r)\le B'/p <1.457537\)。

任何只含六至十阶的同刻源 W，若 \(\|H^{-1/2} W_n\|\le M_n\)，因 g 至多四阶，
\[
 |\mu W|+\sqrt{q N(r)}
 \le\sum_n b_n M_n+
 \sqrt{B'\left(\sum_n M_n^2+q/(\theta p)\right)}.
\]
来自 \(\langle H^{-1/2}W,x\rangle\) 分出新中心后对剩余两项作共同 Cauchy。各个标记的反向主项若只能分别控制为 \(\sqrt{q_i N(r)}\)，可取 \(q=(\sum_i\sqrt{q_i})^2\)。改取更小 q 需独立给出联合上界。

## 复算

在仓库根依次运行。第一步重新计算稀疏探针和余量，第二步重放已保存的低阶整数向量，第三步只读小型回执并检查价格。前两步直接使用旧的低阶整数表和已定型频带证书，未重建大矩阵。

~~~powershell
python -B -X utf8 goal03_dynamic/density_joint_current/stationary_probe.py
python -B -X utf8 goal03_dynamic/density_joint_current/completion.py
python -B -X utf8 goal03_dynamic/density_joint_current/joint_price.py
~~~

在本目录单独进程可调用 joint_price.price(q,n)，n 是按六至十阶排序的五个精确有理上端，默认使用上述 OU 回执。q 也应以分数或十进制字符串输入。返回分数上端和显示字典。joint_price.camera() 单独给出相机平方范的有理上端。三个脚本默认只验证，首次生成用显式开关 --write，遇到同名文件会拒绝覆盖。
