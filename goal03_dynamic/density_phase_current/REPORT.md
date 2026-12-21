# 原相机 A 的稳态四腿电流

**在原三维连续稳态的单一开发盒，A 所见的三种模式之间存在有方向的概率流。** 在下述数值前提和既有稳态能量证书下，
\[
 3.10216630\ \le 10^6\,\Re\mu(X_a X_d^2 B_c)\le\ 10.55972094 .
\]
这里 \(B\) 是**真实主动漂移**，\(a=(1,0,0),c=(1,2,0),d=(-1,-1,0)\)，驱动为 .02，未展开驱动强度。该量是零时滞两时反序差导数的一半。正号允许讨论其传到实际帧距的可能，单靠它不能更新五帧 KL。无需新的样本，不能据此宣布 Phase 03 重开。

## 1　机制与规范

三条可见腿不能闭合。\(a+c+2d=0\) 允许四次共振。取 \(f=X_c,\ g_3=X_aX_d^2\)。四条腿无相反对，故 \(L(fg_3)=fLg_3+g_3Lf\)。对 \(v=B-\nabla\log\mu\)，平稳分部给
\[
 J_c=\Re\mu(g_3 Lf)=\Re\mu(g_3 v_c),\quad
 \left.\partial_t\Re\mu(g_3 P_t f-fP_tg_3)\right|_{0+}=2J_c .
\]
\(g_3\) 只用同一相机的可见坐标。于是 \(E_\mu(v_c\mid OX)\) 在 \(L^2(\mu)\) 中非零。这个结论强于只说有限记忆可能从隐藏历史中泄漏方向。它是一个与端点功率差不同的可见稳态概率流测试。圆复噪声的纯同向幂均值为零。独立测量时该反序差的两时均值不变。

采用 \(L=-H+D\cdot\nabla\) 和比较高斯 \(\gamma=N(.824e_0,Q^{-1})\)，\(q_i=2.974+9|i|^2,\ D=B+Q(X-.824e_0)\)。固定检验源
\[
 P=10^6\Re\{g_3Lf-q_c L(fg_3)/(q_a+q_c+2q_d)\}.
\]
第二项期望严格为零。轨道规范、逐腿力顶点和全部分支见[独立审计](../density_phase_audit/PROOF.md)。在实数立方不变、平移不变的轨道平均 Wick 基中计算。令 \(U_I\) 为一个轨道上不同升序词的平均，轨道有 \(o_I\) 个词，\(m_I\) 为重数阶乘积。则 \(w_I^2=\|U_I\|_\gamma^2=m_I/(o_I\prod q_i),\ \lambda_I=\sum q_i\)。全反号已经在群中。

## 2　先消除六阶以内的非平稳部分

求任意实试探 \(x\)，由 \(\mu Lx=0\)，只需给 \(P+Lx\) 定价。前五阶用[原压缩矩阵](../density_patch/PROOF.md)。[第六阶](graph.c)含 165966 个新轨道，保持阶数的三次漂移会交换一对腿。先删该对，按剩余四腿的轨道合并，再补上所有同总动量的输入对。这样 2489490 条位置边只接到 165559 个中间状态。其余低阶与六阶间有 3658580 条双向记录。预条件矩阵
\[
 -\mathrm{diag}(w/\sqrt{\lambda})L\,\mathrm{diag}(1/(w\sqrt{\lambda}))
\]
的 [GMRES 解](graph.py)只给提案。另解[转置方程](dual.py)，含常数行。六种试探的截断平均差小于 \(10^{-9}\) 微单位。这个一致性检验没有控制被截去的稳态。对 [trial.npz](trial.npz) 的 c 列使用独立的[全低阶整数球](../density_phase_lowround/PROOF.md)验证
\[
 [P+Lx]_0\in [6.92448238532009,6.92448238532047],\quad
 \|H^{-1/2}\Pi_{1:6}(P+Lx)\|_2\le 1.102\,10^{-10}.
\]
表中的其他五列用于机制及交叉探索。只有 c 列在本目录完成有保护的区间回代。

## 3　全部高阶投影

六阶以下试探最大升两阶。[射入枚举](trace.c)逐个遍历 2361188 个七阶及 31142228 个八阶轨道。对单个有向 H 选不同多重子集 A，含两腿或三腿。记 \(p=\sum A,\ I=(H-A)+p\)。只取球内且 \(|I|\le6\)。对该 H 的有向系数贡献为
\[
 \frac{x_{[I]}}{o_I}\, n_p(I)\,\frac{|A|!}{m_A}\,b_{|A|}(A).
\]
其中 \(b_2(i,j)=-.412-.18i\cdot j,\ b_3=-1/6\)。记合并值为 \(z_H\)。[输出流](spool.py)的归一负范坐标为 \(t_H=z_H\sqrt{o_Hm_H/(\lambda_H\prod q_i)}\)。同时按[四阶伴随](../density_adjoint4/PROOF.md)式 (1) 得 \(R=L^\dagger_\gamma g\) 的同规范坐标 \(\rho_H\)，其除幂振幅需另除 \(m_H\)。七阶只枚举闭合三加四，八阶枚举闭合四加四并同时计入两个顺序。残差平方和独立复得 .1691125948 和 .0884219582。

给 \(t_H\) 乘 \(2^{46}\) 向零截断，所得格点除回原尺度记作 \(t_H^*\)。令 \(W_H=\sqrt{\lambda_H}t_H^*\)，这里的下标表示**正交归一**系数。于是 \(W\) 只含七、八阶，与四阶 g 正交。若丢掉方向，只给七、八阶负范 1.86704 和 1.40699 并使用[旧联合式](../density_full_drift/balance.py)，费用约 10.59，足以淹没符号。改善来自保留下面的整组稳态约束。

## 4　同一带符号逆内的静态响应

沿用[频带二次式](../density_extra_freq/REPORT.md) (1)–(2) 的全部定义，尤其 \(B_{\rm band}\) 为 7959 个归一稳态测试列，\(e=r-g,\ r=d\mu/d\gamma,\ d_I=\lambda_I-144,\ d'_I=d_I+\alpha\lambda_I1_{d_I>0}\) 在 1–8 阶。这里 \(\alpha=\ell/k\)，保持原常数行及更高阶规定。将该式的源 S 换成 \(S+\tau W\)。因 \(B_{\rm band}^*r=0\)，只需在原五维矩阵后增添一行一列，直接矩阵增量为
\[
 D_{66}=\sum_H \lambda_H(t_H^*)^2/d'_H,\qquad
 D_{6,1:5}=(C,0,C_-,C,0),\quad
 C=\sum_H \lambda_H t_H^*\rho_H/d'_H .
\]
\(C_-\) 只在 \(d_H<0\) 取和。逆修补的右端增添
\(c_6=B_{\rm band}^*(D')^{-1}W\)。对 \(u=(1,v,l,t,s,\tau)\)，有
\[
 4k\tau\mu W\le u^\top D u+
 \left(\sqrt{u^\top M_{\rm trial} u}+\sum_j |u_j|\epsilon_j\right)^2 .
\]
\(D\) 已含旧非负形式与低频修补，\(M_{\rm trial}\) 由试探逆解与原正定下阵 M 作内积，\(\epsilon_j\) 为各列方程残差除以 M 最小特征值下端的平方根。原五列含 \(+2kB_{\rm band}^*g\) 的常数方向，新增第六列是纯增量。旧列之间的 Gram 取[旧精确积](../density_fenchel/correction.json)，第六列相关部分由 M 对新试探的单次[精确回乘](../density_outer/signed.py)给出。

其中 \(D_{66}\simeq-8.77179\)，逆修补自身约 \(15.20603\)。必须在共同二次式中同时保留。参数见[有理账](bounds.json)，两端的联合价格分别为 3.807007 和 3.619929 以内。所有低阶与高阶坐标误差另乘 \(\sqrt{66.097562625927291}\)，合计再付 .015310。详细计算见[数值保护](ROUNDING.md)。不对数值优化器收敛或截断解无偏作假设。

## 5　边界与复现

[跨模功率](../density_power_current/PROOF.md)及 [projection.json](projection.json) 中所有方向的浮点试算均保留，尚未逐列做同样保护。没有将单个 Hodge 曲率项当作完整响应。[谱价格障碍](../density_phase_time/PROOF.md)显示，正反段分开取范即使允许多时距重加权，某一类价格也已超过这里 c 电流的上端。它不排除用动态限制或有符号抵消做有限时距计算。没有改动五帧 KL、启动、物理微步、三维指数或封存状态。[第二套全流核验](../density_phase_crosscheck/PROOF.md)逐行重建 33503416 个有符号网格、7959 个测试右端及六列下阵回乘，端点逐位一致。另以 148 个原始高阶词逐个抽验伴随 R。

从仓库根运行，要求 Python、NumPy、SciPy、支持 128 位整数的 C 编译器。若系统无 Zig 缓存，使用环境变量 CC 所指定的编译器。第一行短复算保留已存矩阵积。第二个模式在新目录还原固定试探、独立低阶核验、完整高阶射入、带符号矩阵投影及整数回乘。可加 --band 指向已有 144 带目录，否则调用上游 large 创建。原始流约 2.42 GB。二进制哈希依赖原浮点环境。异机若结果不同需重核数值回执，不能跳过断言。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_current/verify.py
$w = Join-Path $env:TEMP ("tirg-phase-" + [guid]::NewGuid())
python -B -X utf8 goal03_dynamic/density_phase_current/verify.py --full $w
~~~

[原始诊断](phase_input.py)、graph.py、dual.py、trace6.py、price7.py 可分别产生 pilot、graph、dual、rank7/8、projection 的 JSON。graph.py 和 dual.py 的首个可选参数是空工作目录，trace6.py 后接含 solution.npz 的目录和阶数，price7.py 后接完整流目录和 144 带目录。全部物理结论只使用固定试探、经核实的低高阶余量及上游证书。
