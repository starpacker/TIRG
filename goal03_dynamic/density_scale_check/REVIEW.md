# 频率重分摊的独立审查

[新分摊](../density_hist_scale/)可用于同一主动稳态的多项式历史漂移四矩。高阶图的有符号与非负上端必须各自扣除已付频段。这里复核新的价格与原假设的相容性，保留上游的有限盒、密度能量和图上包条件，没有新增抽样或确认集访问。

## 同一密度上的分配

取 \(k=.357,\ c=.301,\ b=43.27802432937124,\ell=1-\eta-k,\ \alpha=\ell/k\)，沿用原试探 \(g\)、误差 \(e=r-g\)、仿射源 S 和常数 C。\(D_\nu=\nu-144\)，只在常数坐标改为 \(2.88\)。令 I 包含全部正频率 \(\nu>144\) 中阶数至多八的行，并包含 y 试探覆盖的每个已知正行。取
\[
 J_\nu=D_\nu+\alpha\nu\,1_I,\qquad e_0=0.
\]
因 S 最高八阶且试探 y 只在已知行上，原 S 和新 W 的逆配方仍沿用原先的分母。J 在省略的九阶以上正行上用 D。正行满足 \(J_\nu\ge D_\nu\)，负行及常数保持，故 \(-B^*J^{-1}B\succeq -B^*D^{-1}B\succeq M\)。这里不能把已知且使用 y 的九阶以上正行也改为 D 而不改试探。

从[原能量式](../density_hist_radius/REPORT.md)逐行拿出 \(cJ\)，剩余价格直接化为
\[
 q_\nu=144c-b+(k-c)\nu+
 \begin{cases}
 0&0<\nu<144,\\
 \ell(1-c/k)\nu&\nu\in I,\\
 \ell\nu&\nu>144,\ \nu\notin I .
 \end{cases}
\]
由于 \(144c-b>0\)，各行都正。余项按 \((\tau U-W)^2/(4\tau q_\nu)\) 计价。常数行完全由 \(e_0=0\) 处理，但在 \(B^*g\)、\(S^*J^{-1}S\) 和逆修补矩阵中保留。基线修补向量需另加 \(2(c-k)B^*g\)，直接项另加 \(4(c-k)C\)。后一系数小于零，必须使用 C 的下端。

## 极化与频段

令 \(R=L^\dagger_\gamma g\)，\(t,s,j\) 为固定的极化和低频参数。因 \(\gamma g=1\)，极化常数与 C 为
\[
 C_0=b(s^2+2ts+t^2\gamma g^2)
 -(1-\eta)t^2\langle g,Hg\rangle
 -ts\langle g,L^\dagger_\gamma1\rangle
 -t(t+1)\langle g,R\rangle,\qquad
 C=C_0+\frac{j^2}{4\ell}\sum_{0<\nu<144}\frac{R_\nu^2}{\nu}.
\]
交叉项里的 \(2ts\) 来自常数，不能用 \(2ts\gamma g^2\) 代替等式。早期版本的这一差别因 \(ts<0\) 只会多付。此处核对的是修正后 polar.json.gz。由压缩生成元的矩阵列直接计算内积，低频六至八阶使用原分箱下端。得到 \(C\ge .063209852339585767185590\)。独立检查 128 个分桶，\(B^*g\) 用 36754 项，其中 182 项来自常数行，缩放为 \(\sqrt{2.88}\)。见 [polar.json](polar.json)。

每个守恒词满足 \(\sum |k|^2\) 偶。七阶只计已知支集外 \(j\ge11\) 的全量正算箱。八至十二阶对新收入的每个轨道独立计算两种下端，分别从 [high_signed 和 high_envelope](../density_hist_sign/PROOF.md) 扣除，再按阶取小。余词在该阶的最低可能总平方动量是 census 最后一档加 2。八阶保留 I 的价格，九至十二阶余词直接用未保留价格。

## 数字复算

[audit.py](audit.py) 直接读压缩算子，不调用原极化程序及其低阶函数。[replay.py](replay.py) 复用之前核过的目标输入与索引表，另从物理模式重建 299369 个频率。7959 维逆修补采用 20 位整数分肢，逐批只读 96 行下三角，严格下三角的转置作用单算。每个结果分肢的绝对和小于 \(3\cdot7959\cdot2^{40}<2^{62}\)。对每个方向重新计算回乘残差、二次型、正负频段、未知频段和总上端，逐项对比 \(10^{-24}\) 的输出。见 [replay.json](replay.json)。

从仓库根运行。参数为已按[上游完整模式](../density_hist_scale/replay.py)重建的缓存目录和 144 频带。两个脚本只读缓存并对照本目录的两个回执。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_scale_check/audit.py $work $band
python -B -X utf8 goal03_dynamic/density_scale_check/replay.py $work $band
~~~
