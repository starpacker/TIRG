# 二　从投影流到原五帧的弱驱动乘积定理

## 2.1　精确陈述

沿用第一节模型。每盒固定 $R\in\{3,4,5,6\},r\in\mathbb R,u>0$，原相机各实分量非零增益、逐帧独立非退化高斯读出。$h>0$ 为帧距。记 $p_C,q_C$ 为已知驱动 $(j,\ell)$ 时原五帧正倒密度，$m_C=(p_C+q_C)/2$，$w_C=(p_C-q_C)/(p_C+q_C)$。定义
$$
 H_C=E_{m_C} w_C^2,\quad I_C=D_{\rm KL}(p_C\Vert q_C),\quad
 \mathfrak p=\|E[s_{\rm drive}\mid Y_B]\|_2,\quad J_B=\sqrt{H_B}.
$$
$\mathfrak p$ 用等概率 $(j,\ell),(-j,-\ell)$ 和等概率正倒放四臂。用 $\delta=(j^2+\ell^2)^{1/2}$。以下极限是每个盒内 $\delta\to0$。

**定理。** 存在至多离散的例外集 $\mathcal E\subset(0,\infty)$，在零点附近为空。对任一固定 $h\notin\mathcal E$，有方向一致的双侧界
$$
 \boxed{\quad\mathfrak p\asymp\delta,\qquad J_B\asymp |j|,\qquad
 \sqrt{H_A}\asymp |j|\delta\asymp \mathfrak p J_B.\quad} \tag{3}
$$
此外，令 $\sigma_A=|j|\delta,\ \sigma_B=|j|$，则
$$
 0\le I_C-2H_C\le C\sigma_C^4 . \tag{4}
$$
因而 $j\ne0$ 时 $I_C/(2H_C)=1+O(\sigma_C^2)$，$I_A\asymp\mathfrak p^2 I_B$。$j=0$ 时两臂各自可逆，两个方向信息均为零。实际裸方向 $j=\ell=-g$ 给 $I_A\asymp g^4,I_B\asymp g^2$。所有常数和邻域可依赖盒、质量、相机及帧距。静态 $\mathfrak p$ 的下界对任何帧距均成立。(4) 的上界也不需要排除例外点。

此定理没有判定 $.004\notin\mathcal E$，没有量化弱邻域能否包含实际 $g_R$，也没有交换弱源与大盒极限。例外集是构造的充分检验可能失效的位置，其中的个别点仍可能有其他有效检验。

## 2.2　真实稳态和正帧距的解析性

给出固定盒的技术论证以覆盖非凸的二次部分。在 $L^2(\mu)$ 内将 $-L_0$ 以 $e^{-U/2}$ 共轭到平直空间，加常数后为 $A=-\Delta+W$，其中
$$
 W=|\nabla U|^2/4-\Delta U/2+C\ge 1+c|x|^6 .
$$
来自 $x\cdot\nabla U_4=4U_4\gtrsim|x|^4$。二次型的紧嵌入给紧预解，常数对应的零特征值在未平移的 $-L_0$ 上单且孤立。对紧支光滑 $v$ 有
$$
 \|Av\|^2=\|\Delta v\|^2+\|Wv\|^2+2\int W|\nabla v|^2-\int(\Delta W)|v|^2 .
$$
最后项由 $\varepsilon W^2+C_\varepsilon$ 吸收。径向截断和局部光滑逼近将估计延至图域。共轭后扰动为 $V\cdot(\nabla+\nabla U/2)$，须同时控制 $|x|^2\nabla v$ 和 $|x|^5v$。在闭子扇形 $|\arg z|\le\pi/2-\varepsilon$，$v=e^{-z A}f$ 的能量范数控制 $\nabla v,|x|^3v$ 至 $O(|z|^{-1/2})$，图范数控制 $|x|^3\nabla v,|x|^6v$ 至 $O(|z|^{-1})$。对各对量用权 $1/3,2/3$ 的 Hölder 插值，得
$$
 \|V\cdot\nabla P_z^0\|_{2\to2}\le C\delta |z|^{-5/6},\qquad 0<|z|\le1 .
$$
同样插值和 Young 不等式给相对图界零。Duhamel 逐段插入在任意紧时间上收敛，$n$ 次的积分由 $C_T^{n+1}\delta^n |z|^{n/6}/\Gamma(1+n/6)$ 控制。故半群在正时间和小复参数下解析。

明确稳态这一端。被动零模周围取小圆，其上扰动乘被动预解有界，Neumann 展开给秩一解析投影。圆外且实部大于负半谱隙的区域同理，远端用自伴预解的图界，故其余谱仍与虚轴隔离。常数函数被原扰动消去，故特征值精确为零。解析半群的余部指数衰减，由绕过负谱的扇形积分可得。投影记作 $\Pi_\theta f={\bf1}\,\pi_\theta(f)$，$\theta=(j,\ell)$，用线性泛函避免复共轭。

对实小参数，真实扩散无爆炸并有唯一平稳律。径向四次耗散给紧性，非退化噪声和光滑漂移给正密度及唯一性。真实 $P_t^\theta f$ 对紧支光滑 $f$ 在有界时窗的空间导数至二阶至多多项式增长，因为漂移 Jacobian 对称部有常数上界，二阶变分的源只线性增长。这些函数属于上述图域并解同一后向方程，故与解析半群相同。以被动态为初态对时间取 Cesàro 平均，其弱极限为真实稳态，又等于投影给出的 $\pi_\theta$，从而两者一致。该论证不要求临界族的一致谱隙。

对固定五个有界逐帧函数，将读出噪声平均后作为乘法算子插在半群之间，最后用 $\pi_\theta$。所得期望在参数和正帧距上解析。对平面波 $f$，$L_\theta^2 f$ 为多项式乘平面波且在小复参数闭球上二范有界。两次积分给 $P_h^\theta f=f+hL_\theta f+O_{L^2}(h^2)$。由小复圆上的一致界及 Cauchy 公式，该短时展开在取一、二阶参数系数后仍成立。

## 2.3　怎样把流的秩传给原读数

取两帧读数的平面波乘积，先去掉固定增益。于是无噪频率 $k,l$ 可任取，仪器乘子 $M(k,l)>0$。令 $\mathcal J_C^\theta$ 为完整概率流在可见坐标的向量边际测度。由平稳性及分部积分，
$$
 \left.\partial_h\left(E_\theta e^{i(kY_0+lY_1)}- E_\theta e^{i(lY_0+kY_1)}\right)\right|_{0+}
 =iM(k,l)(l-k)\cdot\widehat{\mathcal J_C^\theta}(k+l) .
 \tag{5}
$$
用正号 Fourier 变换。两帧各自加独立噪声，再令间隔趋零。该式也可直接对系数使用，扩散的对称部分相消。原五帧倒放后前两帧是末两帧的反序，由平稳性正是式中对照。没有新增一次曝光。

和频与差频可独立指定，故这些测试的实部和虚部分离任一有限向量测度。若 A 的二列在所有实测试行中秩不满，则有同一非零列组合使 (5) 对所有频率为零，违背第一节。于是可固定两个原读数有界实测试，使两个二阶系数的 $2\times2$ 矩阵为 $D_A(h)=hU+O(h^2)$，$\det U\ne0$。B 同理有一个实测试，一阶 $j$ 系数为 $d_B(h)=hv+O(h^2),\ v\ne0$。$\det D_A(h)d_B(h)$ 在正帧距实解析且靠近零不消失。取其零点为 $\mathcal E$ 即得离散断言。静态 B 的两列用中央帧两项实 Fourier 测试即可分离，放映标签不改变其分布。

A 的反序差在 $j=0$ 整条线上消失，且对同时反号为偶。B 的反序差也在 $j=0$ 消失。对上述有界测试，先提取解析因子 $j$，再 Taylor 展开，得到
$$
 \Delta_A=jD_A(h)(j,\ell)^\top+O(|j|\delta^3),\qquad
 \Delta_B=j d_B(h)+O(|j|\delta).
$$
静态驱动号差为可逆矩阵乘 $(j,\ell)^\top$ 加 $O(\delta^3)$。误差保留 $j$ 因子至关重要，单用 $O(\delta^3)$ 无法处理趋近纯梯度的方向。由 $|\Delta_f|\le2\|f\|_{2,m}\sqrt H$ 及相同的驱动号公式，得到 (3) 的三条下端。

## 2.4　整片上端及 KL 的四次余项

把电影按噪声白化，逐臂密度统称 $p_\theta(y)$。在实参数小邻域，任意 $\varepsilon>0$ 有
$$
 c_\varepsilon e^{-(1+\varepsilon)|y|^2/2}
 \le p_\theta(y)\le C_\varepsilon e^{-(1-\varepsilon)|y|^2/2}.
$$
下界取无噪读数位于固定球的共同正概率。上界由高斯核及无噪电影任意固定平方指数矩给出。后者可由 $\pi_\theta$ 在 $L^2(\mu)$ 的一致有界性和被动四次势得到，先截断再取极限，各帧用 Hölder 合并。

同样的上界可给任意固定阶参数导数。每个读数核作为乘法算子的范数对 $y$ 一致有界，故 2.2 节的复解析界先给所有有限阶导数的一致常数。对任意单位实参数方向和 $k<N$，取 $N$ 点一维插值，步长 $t$，则第 $k$ 阶导数由
$$
 C_N(t^{-k}\sup_{|z|\le Nt}|p_{\theta+zv}(y)|+t^{N-k}\sup|\partial_v^N p|)
$$
控制。令 $t=t_0 e^{-(1-\varepsilon/2)|y|^2/(2N)}$，参数球稍缩小，取 $N$ 足够大，用极化即得所需混合导数界。由此也覆盖固定非凸质量，免用真稳态的同步收缩。

记 $m=(p+q)/2,D=(p-q)/2$。逐点用 $j=0$ 的消失和 A 的同时反号对称，积分参数导数可得
$$
 |D(y)|\le C_\varepsilon \sigma_C e^{-(1-\varepsilon)|y|^2/2}.
$$
四臂的驱动号半差同理用 $\delta$。代入 $H=\int D^2/m$ 给 (3) 上端。由反序对合 $I=2E_m[w\operatorname{atanh}w]$，$w=D/m$。所以
$$
 0\le I-2H\le 2E_m\frac{w^4}{1-w^2}=2\int\frac{D^4}{mpq}\le C\sigma_C^4,
$$
取 $\varepsilon<1/7$ 即可。此处只在固定盒内取极限，所需指数矩的常数未控制其临界增长。

## 2.5　固定帧距下一项可核验的充分条件

同两项 A 测试在 $nh$ 给矩阵 $D_A(nh)$，$n=1,\ldots,4$。把四个矩阵上下叠放，B 的四个系数同样堆叠。只需 A 堆叠矩阵最小奇异值和 B 向量范数均严格正。若计算中心值分别为 $\widehat D,\widehat d$，且已付算子误差 $\eta_A,\eta_B$，充分条件为
$$
 \sigma_{\min}(\widehat D)>\eta_A,\qquad \|\widehat d\|_2>\eta_B .
$$
这比要求同一间隔两列和 B 同时过关宽松。对参数系数可直接解被动三角系统，$u_{00}=P_t^0 f$，其余 $u_{mn}$ 初值为零，负指标置零，
$$
 \partial_tu_{mn}=L_0u_{mn}+V_J\cdot\nabla u_{m-1,n}+V_\lambda\cdot\nabla u_{m,n-1}.
$$
配对时还须卷积 $\pi_\theta$ 的各阶系数。首个未付数值任务是找到带误差的有界测试行或其他有效见证。协作分支 [7fe9e04](https://github.com/starpacker/TIRG/commit/7fe9e04fd0b92b005552e5e03478642ecd13bdfb) 给出的隐藏谱反例允许特殊点同时失效，故这里保留例外集。即便排除 $.004$ 这个点，仍需在原物理驱动处和临界轨道上另证统一性。
