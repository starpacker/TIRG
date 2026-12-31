# 多个真实时间窗的联合记忆矩阵

原 M1、零场、固定驱动、三维尖球，$\beta=-\tau\in[0,.234]$。**一组折扣窗的隐电流与主动响应，必须同时满足两个半正定矩阵约束。** 有归一化相关曲线通过每个正实单窗的投影检验，但只取两个正实窗就能严格排除两窗同时恢复涨落响应。若只测试两个窗，不需要假设其余频率的极限存在。

记 $f=q-Eq$，$s^2=Ef^2$，$\chi=Vs^2\to\infty$，时间尺度 $T/\chi\to\gamma\in(0,\infty)$。任取有限个 $z_i$ 满足 $\Re z_i>0$。在 $\lambda_i=z_i/T$ 处记
$$
 \psi_i=(\lambda_i-L)^{-1} f,\quad v_i=\partial\psi_i,\quad
 F_i=E\int v_i,\quad A_i=E\int |\nabla X|^2 v_i,\quad
 J_i=E[j_0\psi_i\mid q] .
$$
允许取子列。对每个指定窗假设以下相关量的极限存在，且 $D_i\ne0$，
$$
 H_i=\lim_R\int_0^\infty e^{-z_i t}\rho_R(Tt)dt,\qquad
 D_i=1-z_i H_i,\qquad M_i=H_i/D_i .
$$
$\rho_R$ 为原稳态归一化自协方差。此处 $D_i$ 是通量系数，与 $D=1/V$ 分开。沿同一子列再取极限
$$
 Z_i=\lim_R\frac{F_i}{\chi D_i}
      =1-\lim_R\frac{E J_i}{s^2D_i},\qquad
 a_i=\lim_R\frac{A_i}{\chi D_i}.
$$
第二个等号由[真实通量](DRIFT_SPECTRUM_ZH.md)式 (6) 给出。下文证明这些有限个归一化量有界。

**定理。** $\epsilon=.0865$，取 $B=4.16$（全窗）或 $8.36$（$\beta\le.15625$）。$c=.0105+\omega B_*$ 是[两次平移](../joint_flow/CENTERED_ZH.md)实际所属行的系数，必要时一并取其子列极限。则以下两个 Hermitian 矩阵同时半正定，
$$
 \boxed{
 \begin{aligned}
 K^{(1)}_{ij}
 &=\frac{M_i+\bar M_j-2(1+\epsilon) Z_i\bar Z_j/\gamma}
             {z_i+\bar z_j},\\
 K^{(2)}_{ij}
 &=\frac{M_i+\bar M_j-2B Z_i\bar Z_j/\gamma
       +B(a_i\bar Z_j+Z_i\bar a_j)/(\gamma c)}
              {z_i+\bar z_j}.
 \end{aligned}}                                                  \tag{1}
$$
第一式只涉及真实隐电流和相关曲线。第二式联合约束隐电流与主动响应，后者包含全部跨模贡献。如果各指定窗主动响应均为 $o(\chi)$，则第一式可把 $1+\epsilon$ 提到 B。取 $Z_i=1$ 等价于这一窗的**平均**隐电流为次阶，未要求条件电流本身消失。单点时即
$$
 (1+\epsilon)|Z_i|^2\le\gamma\Re M_i,\qquad
 \Re(a_i\bar Z_i)\ge c\left(|Z_i|^2-\gamma\Re M_i/B\right).
$$
不需要逆向动力学或额外稳态分布模型。

## 1　真实预测的矩阵预算

在每个固定盒记 $H_{i,R}=E[\psi_i f]/(Ts^2)$，$Q_{ij}=E[\psi_i\bar\psi_j]/(T^2s^2)$，$N_{ij}=E\langle v_i,\bar v_j\rangle$，这里最后一个配对按双线性延拓再显式共轭。由 $E L(\psi_i\bar\psi_j)=0$，
$$
 2N_{ij}/(\chi T)=H_{i,R}+\bar H_{j,R}-(z_i+\bar z_j)Q_{ij} .     \tag{2}
$$
把 $\psi_i$ 正交投影到 f，得 $Q\succeq H_R H_R^*$。对角线知 $N_{ii}=O(\chi^2)$，故 $F_i,A_i=O(\chi)$，这里用 $P|\nabla X|^2$ 的一致二矩。矩阵阶下有
$$
 \left[\frac{2 N_{ij}}{\chi T(z_i+\bar z_j)}\right]
 \preceq
 \left[\frac{H_{i,R}+\bar H_{j,R}}{z_i+\bar z_j}
                            -H_{i,R}\bar H_{j,R}\right] .
$$
右侧极限恰为 $[D_i\bar D_j (M_i+\bar M_j)/(z_i+\bar z_j)]$。必须先除以 $z_i+\bar z_j$ 再用预测残差半正定。直接删去 (2) 中的最后一项通常没有此矩阵次序。

## 2　联合响应的矩阵下界

记 $\mathcal A=L+(Db)^*$ 为梯度生成元。对任意固定复系数 $t_i$，令 $v=\sum_i t_i v_i$；对应 F、A 也是这个线性组合。则
$$
 \|v\|_{L^2}=O(\chi),\qquad
 \mathcal A v=\sum_i t_i(\lambda_i v_i-e_0),\qquad
 \|\mathcal A v\|_{L^2}=O(1).
$$
因此[真实涨落间隙](../fixed_bias/CLOCK_GAP_ZH.md)式 (3) 的零模项给
$$
 E\|v\|^2\ge (1+\epsilon)|F|^2-o(\chi^2).
$$
再用[任意梯度的二次型](FORECAST_ZH.md)式 (1)，系数取[两次平移](../joint_flow/CENTERED_ZH.md)第 6 节。对任意梯度 v 的适用性也可直接由该节时域式检验，在所考察的时刻取零输入、$\dot v=\mathcal A v$。源项和储能导数合计至多 $O(\|v\|_{L^2}\|\mathcal A v\|_{L^2})$。以 $\omega\le c/B$ 放宽，得
$$
 E\|v\|^2\ge B|F|^2-(B/c)\Re(A\bar F)-o(\chi^2).
$$
复系数由实虚两组分别应用再相加。重要的是这里让不同折扣解**先相加**，没有把含频率的源估成一个逐点界再猜测交叉项。

沿子列使有限矩阵 $N/\chi^2$ 收敛，因所有固定 t 都适用，上两式即为该极限矩阵的两个半正定下界。对它们逐项乘正核 $1/(z_i+\bar z_j)$ 保序，因为此核是 $e^{-z_i t}$ 在正半轴的 Gram 矩阵，逐项乘积等于张量积向量的 Gram 矩阵。将上节矩阵预算与两个下界合并，再对角共轭缩放以约去 $D_i\bar D_j$，得 (1)。

## 3　只取两个正实窗即可发现的损失

以下例子只说明检验强度，未断言是原模型的缩放律。考虑
$$
 \rho(t)=e^{-|t|}(1+\cos 10t)/2,\qquad
 M(z)=\frac{(z+1)^2+50}{(z+1)^2+50(z+1)+50} .
$$
确为正定函数，因为其谱是三个平移 Cauchy 概率的混合。取 $\eta=1.0865/5=.2173$。对**每个实数** $x>0$ 都有 $M(x)>\eta$，把正分母乘过去，关于 $x+1$ 的二次式判别式严格为负。

先取 $\gamma=5$。若单独检查 $K^{(1)}_{ii}\ge0$，每个正实折扣窗都允许该窗 $Z_i=1$。但取 $(z_1,z_2)=(1,4)$，$v=(1,-5)$，则
$$
 v^\top\left[\frac{M_i+M_j-2\eta}{z_i+z_j}\right]v<-.0761 .
$$
写 $c_i=1-Z_i=\lim_R E J_i/(s^2D_i)$。由于 $[1/(z_i+z_j)]$ 半正定，展开 $K^{(1)}$ 后扣掉的 $c_i c_j$ 二次项非正。因此必须有
$$
 \boxed{\quad (17/4)c_2-c_1>.175,\qquad
              \max(|c_1|,|c_2|)>.0333 .\quad}                  \tag{3}
$$
这里 $2v_i\sum_j v_j/(z_i+z_j)$ 恰为 $-1,17/4$。这条有方向的线性差由两个时间窗共同给出，不要求主动响应消失。

再取 $\gamma=B/\eta$ 且这两个真实窗都满足 $Z_i=1$。单独使用 $K^{(2)}_{ii}$ 允许每个窗 $a_i=0$。对同一 v，第二个矩阵必须满足
$$
 \boxed{\quad (17/4)a_2-a_1>.0761\, c/\eta>.00367 .\quad}        \tag{4}
$$
这给出外场涨落响应恢复时主动响应的有号联合约束。两例均只需要指定两项相关变换趋向例中的值。若不预先取响应极限，式 (3)、(4) 可对所有极限点使用。

## 4　由局部折扣信息延伸到完整的右半平面

若 $\rho_R(Tt)$ 逐点趋于零点连续的非恒定相关曲线，记 $H(z)$ 为其 Laplace 变换，$D(z)=1-zH(z)$。其谱 $\mu$ 给 $D(z)=\int y^2/(z^2+y^2)\,\mu(dy)$。对于实正 z 此值为正。对于非实的右半平面 z，被积函数在 $y\ne0$ 有严格同号的虚部，故 $D(z)\ne0$。

如果 $EJ_{z/T}/s^2\to0$ 在右半平面内的某个有内聚点的集合成立，则 $F(z/T)/\chi\to D(z)$ 对整个开右半平面局部一致成立。确实 $F(z/T)/\chi$ 由 $\int_0^\infty E\|u_t\|^2dt=\chi/2$ 及 Cauchy 在内紧集上一致有界，解析正规族的所有极限都由给定集合唯一确定。若 $A(z/T)/\chi\to0$ 在另一有内聚点的集合成立，则同理在整个区域成立。于是只用相关信息可检验
$$
 \Re\frac{H(z)}{1-zH(z)}\ge\frac{1.0865}{\gamma}
$$
对所有 $\Re z>0$ 的必要性；两种假设同时成立时将右边分子换为 B。例如取第 3 节的曲线，$\Re M(1+10i)<.065$，即便所有实折扣的对角项通过，复频率仍能排除一整族的恢复假设。这里的解析延伸不包含单个孤立窗，也没有跨过边界推到零频静态值。

[check_memory_matrix.py](check_memory_matrix.py) 以有理算术核对两窗联合反例及阈值。没有新增物理积分或访问确认集。
