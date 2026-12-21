# 四阶密度试探与完整伴随残差

原三维连续主动稳态中，真实相对密度的九阶以上（含九阶）Hermite 梯度能量满足
\[
 \sum_{|I|\ge9}\lambda_I |r_I|^2\le11.5345933170779709.
\]
四阶试探用来消去已知响应。证书保留全部反馈，不假定真实密度在四次闭合。没有新增轨迹、抽样或确认数据访问。该式不能替代初态与时间步误差账，也不能给相机方向或标度指数定号。

## 1　低阶伴随方程

沿用[场形式](../density_compensate/energy.py)和[谱约束](../density_negative/REPORT.md)。比较律为
$\gamma=N(.824e_0,q^{-1})$，$q_i=2.974+9|i|^2$。正 OU 算子 $H=-L_0$，真实生成元 $L=-H+D_{\rm drift}\cdot\nabla$，
$2V=\delta_\gamma D_{\rm drift}$。归一实 Wick 轨道基为
$\psi_I=U_I/\sqrt{w_I}$，其中 $U_I$ 是原闭合词 I 的轨道平均，$w_I=m_I c_I/o_I$，$m_I=\prod_j n_j(I)!$，$c_I=\prod_{j\in I}q_j^{-1}$，$o_I$ 为轨道大小，$\lambda_I=\sum_{i\in I}q_i$。归一振幅平方求和时每轨道只取一个代表。

在空词加 847 个一至四次不变轨道上取 $g_0=1$，浮点提议解
$\gamma[g L\psi_I]=0$，$1\le |I|\le4$。[galerkin.py](galerkin.py) 使用 [Matrix](../density_patch/staged_transfer.py) 的原低阶整数表。若
$LU_J=\sum_I M_{IJ}^{\rm low}U_I$，则归一矩阵为 $M_{IJ}^{\rm low}\sqrt{w_I/w_J}$，其转置乘以 $g_I$ 即 $R_J=\gamma[g L\psi_J]$。原表包含所有五阶输入，恰可同时算出五次完整残差。[g.json](g.json) 各列为 I 的十六进制表示、归一振幅、下面定义的有向系数。正式试探只用最后一列乘 $T=10^{12}$ 后舍入的整数。试探无需正定或严格满足截断方程。

对每个定向多重集 I 记 $G_I$ 为 g 展开中该无序词系数乘 $m_I$。因此
\[
 G_I=g_I\frac{m_I}{o_I\sqrt{w_I}},\qquad \gamma[g U_I]=G_I c_I .
\]
[certificate.py](certificate.py) 固定空词为 1，以 $T\,\mathrm{lcm}(500q_i)^4$ 统一低阶均值的分母，用低阶整数表累加 $\gamma[g L U_J]$。伴随
$R=L_\gamma^*g=-Hg+2Vg-D_{\rm drift}\cdot\nabla g$ 次数至多 8，且 $\gamma R=0$。

## 2　高阶只遍历非空分割

记 $\widehat R_H$ 为定向无序词 H 系数乘 $m_H$，故归一振幅为
$R_H=\widehat R_H\sqrt{o_H c_H/m_H}$。对闭合子词 S，$2V$ 的同种系数为
\[
 b_2(S)=\lambda_S\,\mathrm{lin},\quad
 b_3(S)=\big[\lambda_S(\lambda_S-44.174)-2\sum_{i\in S}q_i^2\big]/50,\quad
 b_4(S)=-\lambda_S .
\]
这里 $\mathrm{lin}=m-1-.824^2/2-\sum q_i^{-1}/2$，$m=2.974$。这些核由 $2V=\delta_\gamma D_{\rm drift}$ 逐条指定漂移输出槽得到，三条腿的系数使用
$-.412-.18 i\cdot j$。对六、七、八阶 H，
\[
 \widehat R_H=
 \sum_{\substack{S\subset H,\;\sum S=0\\2\le |S|\le4,\ |H-S|\le4}}
       b_{|S|}(S)\,G_{H-S}
 -{\bf1}_{|H|=6}\sum_{\substack{|S|=3,\;p=\sum S\\p\in\mathrm{ball}}}
      \frac{\lambda_S}{q_p}G_{(H-S)+p}.                         \tag{1}
\]
按槽标签取子集。第一项是无收缩 Wick 乘积。第二项的唯一来源为四阶 $2V$ 和四阶 g 间的一次收缩，以及三阶漂移作用于四阶 g。三槽 S 连到补动量 $-p$ 时，收缩频率为 $1/q_p$，四阶系数给 $-(\lambda_S+q_p)/q_p$。减去 $D_{\rm drift}\cdot\nabla g$ 给 $+1$，余下 $-\lambda_S/q_p$。除幂记号吸收同种槽被选作收缩边的重数。即使 $p=0$ 两组和也应同时保留。

遍历有向拆分 $H=I+J$，I 只取立方群代表，J 遍历具有指定总动量的全部无序词。八阶取闭合有序四加四，七阶取闭合三加四，六阶取闭合二加四及三加三，后者允许累积动量落在整个原球。设 N 为同一 H 的合法标记拆分总数，按标签计。四加四和三加三同时计两个顺序。给定无序多重集拆分 $I+J$，对应的标记数为 $m_H/(m_I m_J)$。故每次加入
\[
    \frac{o_I c_H}{m_I m_J N}\,\widehat R_H^2                        \tag{2}
\]
会恰好给出 $\sum_H R_H^2$。重叠分割先在 (1) 带号合并，(2) 使用完整平方。六阶两种拆分共用 N。若 N 为零，(1) 必为零。程序固定一条槽所在侧时，补集在同一步计入。六、七、八阶各遍历 2380003、1376514、19933962 组，无须储存完整轨道。

[浮点先导](summary.json) 使用补偿求和。先导 36 个转置检查和[整数独立检查](witness.json)用原有向顶点逐条取导并枚举全部收缩。后者核对 107 个含全零、重复腿与共同边的词，误差最大 41.744 格。开发中的整数七次核曾错用第三阶试探槽，分阶平方对照发现后已改成第四阶，重做整数表。此表和 107 个检查均使用改正后的核。

|阶数|$\sum R_H^2$ 上端|$\sum R_H^2/\lambda_H$ 上端|
|---|---:|---:|
|1 至 4 合计|$4\,10^{-18}$|$4\,10^{-18}$|
|5|13.856715|.105903|
|6|26.311305|.162694|
|7|30.210978|.169113|
|8|22.075488|.088422|

[整数累加](fixed.json) 在未取显示位前给 $\sum R_H^2/\lambda_H\le .526130193003736987$。固定试探满足 $\|g-1\|_2\le.189791559169243914$，$\gamma|\nabla g|^2\le3.309031015514092811$。

## 3　由真实稳态方程控制误差

令 $r=d\mu/d\gamma$，$e=r-g$，$\mathcal E(e)=\gamma|\nabla e|^2$。
沿用[原稳态尾性](../density_form/PROOF.md)对多项式和 e 作截断并去掉截断，$\gamma rLe=0$。高斯分部给
\[
 \mathcal E(e)-\gamma V e^2=\gamma eR .
\]
记
\[
 D=H-144+146.88\Pi_0,\quad k=43.27802432937124/144,\quad \ell=1-.632310375-k>0.
\]
因 $e_0=0$，场形式对任意 e 给
$\ell\mathcal E(e)+k\langle e,De\rangle\le\gamma eR$。
取
\[
 \alpha=\ell/k,\qquad D_\alpha=D+\alpha H\,{\bf1}_{\lambda>144,\;1\le n\le8} .
\]
**九阶以上高频行完全不变**，所有低频及常数行也不变。留出九阶及以上的梯度得
\[
 \ell\sum_{|I|\ge9}\lambda_I |r_I|^2+k\langle e,D_\alpha e\rangle
 \le\gamma eR .
\]
这里另丢掉了低频且次数至多 8 的非负误差梯度。先导 [probe.json](probe.json) 列较小 $\alpha$ 时另可保留 $(\ell-k\alpha)\mathcal E(e)$ 来估计全误差。正式验证取 $\alpha=\ell/k$。

用原 7959 个低频约束列 $B$，有 $B^*e=-B^*g$，
$G_\alpha=-B^*D_\alpha^{-1}B\succeq -B^*D^{-1}B\succeq M\succ0$。
记 $v=B^*D_\alpha^{-1}R+2k B^*g$，
$x=e-D_\alpha^{-1}R/(2k)$，则 $B^*x=-v/(2k)$。
其 $D_\alpha$ 负子空间投影为 $D_\alpha^{-1}B G_\alpha^{-1}v/(2k)$，补空间非负，因此
\[
 4k\ell\sum_{|I|\ge9}\lambda_I |r_I|^2
 \le \langle R,D_\alpha^{-1}R\rangle+v^\top M^{-1}v .            \tag{3}
\]
这一步利用了 $B^*g$，不假定有限试探 g 也满足全部 7959 列。若只要其它同刻源的联合上端，亦可将所有正频差行都加 $\alpha H$。因 R 至多八次，直接项及 v 不变。那时不再同时保留 (3) 左边的尾能量。

## 4　有理保护与接口

[integer.c](integer.c) 采用 $Q_i=500q_i$，以 $T$ 为振幅格。全部 $|TG_I|\le T$。每个三阶闭合系数的乘法分母为 12500000，分子是
$(\sum Q_i)(\sum Q_i-22087)-2\sum Q_i^2$。四阶和开边分别以 500、$Q_p$ 整除，均向零截断。lin 取 $10^{-15}$ 格，额外误差每次不超过 .084 个振幅格。六阶最多 15 个二腿拆分各两次整除、10 个三加三无向拆分各三次，七阶最多 35 组各两次，八阶最多 35 组各一次。故 $\widehat R_H$ 以整数 y 为中心，两端各外扩 200 格足够。

每个三次系数绝对值小于 1500，单项计算的 128 位中间数小于 $10^{33}$。七阶闭三腿 $\lambda\le252$ 时，$|\lambda(\lambda-44.174)-2\sum q_i^2|\le\lambda(\lambda+44.174)$，故一组两项总和小于 $1500+336$。六阶和八阶也在 $10^{17}$ 振幅格以内。每个裸频率乘法的 64 位中间数小于 $4\,10^{17}$，更大的分子先转有符号 128 位。平方用无符号 128 位，反复乘 500 除 $Q_i$ 向下取整，单次乘法小于 $5.1\,10^{36}$。因 $500/Q_i<.337$，重叠舍入误差不到 2 个平方格。下端截断到零，上端加 2，再按 (2) 外舍。按阶与动能整数和分箱，逐次检查加法不溢出。低频负分母用平方下端，正分母用上端。

对于原频带矩阵 $X=|D|^{-1/2}B$，记
\[
 y_I=\sqrt{|D_I|}\big(R_I/(D_\alpha)_I+2k g_I\big),\qquad v=X^\top y.
\]
一至五阶和常数行由有理数开方截向零。六至八阶只有第一项。用 $10^{-18}$ 格夹住 $|D_I|/(D_\alpha)_I^2$，乘 $o_I/m_I$ 和带有上段误差的平方。比值乘法先商余分拆，末次开根可用浮点给候选，再以 128 位整数平方向两侧查齐。轨道大小为 48 除以逐动量重数完全相同的稳定子数。$X$ 按上游 $2^{-40}$ 格每元误差至多一格，y 中心为 Y、误差为 w，均用 $T$ 格。每元积误差不超过 $w(|X_{\rm grid}|+1)+|Y|$ 个积格。因此 [fixed.json](fixed.json) 的 rhs 和 radii 以 **$2^{40}10^{12}$ 为分母** 给 v 的有符号中心和逐坐标半宽。高于八阶的行不贡献。程序核对原频带总条目和整数平方和。

[answer.json](answer.json) 为 7959 个 $10^{-18}$ 格的试解 u，解的是 $Mu\simeq v$。由 [density_outer 的整数矩阵作用](../density_outer/signed.py) 与原正定余量 $m_*$，有
\[
 v^\top M^{-1}v\le
   \left(\sqrt{u^\top M u}+\frac{\|v-Mu\|_2}{\sqrt{m_*}}\right)^2 .
\]
[最终回执](bound.json) 给直接项不超过 −15.601619936987092926，线性残差不超过 $3.770560\,10^{-10}$，逆项不超过 16.5327255235388437，合计不超过 .9311055865517507。代入 (3) 得页首上端。若其他同刻源与 R 取交叉，同样保留负号和约束形式。

## 5　复算

在仓库根执行。前两条只需现有上游压缩生成元和原生编译器，第三、四条使用已经生成的频带目录。最后一条可单独从头重建 144 带，耗时和资源需求较大。不要使用跳过断言的优化模式。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_adjoint4/residual.py
python -B -X utf8 goal03_dynamic/density_adjoint4/witness.py
python -B -X utf8 goal03_dynamic/density_adjoint4/certificate.py $band
python -B -X utf8 goal03_dynamic/density_adjoint4/bound.py $band
python -B -X utf8 goal03_dynamic/density_adjoint4/verify.py --full
~~~
