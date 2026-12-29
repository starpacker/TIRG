# TIRG Phase 03　零外场下能否完全抵消恢复力

**原三维 M1 若在负质量区发生零模涨落的临界发散，非零模就必须返回足够强的正反馈。我们排除了只靠零模自身非高斯涨落实现发散的机制，仍未判定真实反馈能否达到所需强度。**

本轮研究原球形锐截断、零外场、固定物理驱动 $|g_{\rm phys}|=.02$ 的连续主动稳态。只在单个驱动号内中心化。负号由场反号得到。**D-B06 为 PARTIAL，Phase 03 仍为 INCONCLUSIVE，Gate D 未通过。**

## 1　问题的严格拆分

令 $\psi=X_{\rm eng}/\sqrt R,\ V=R^3,\ D=\nabla/R,\ s=9t_{\rm phys}=R^2t_{\rm eng},\ \tau=r_{\rm bare}/9$。正驱动臂的零模 $q=\int\psi$，非零模 $\eta=\psi-q$。定义
$$
 m=Eq,\quad W=q-m,\quad S=EW^2,\quad
 A=\int\eta^2,\quad C=\int\eta^3,\quad G=\int |D\eta|^2 .
$$
记 $\chi=VS$ 为零模静态涨落强度，沿用项目中的磁化率简称。这里没有使用平衡涨落耗散关系将它等同于加外场后的响应。原方程直接给
$$
 dq=\big[H-(\tau+A/6)q-q^3/18\big]\,ds+\sqrt{2/V}\,dB_0,
 \qquad H=.18\sqrt3\,G-C/18.
$$
$B_0$ 在随机微分中为布朗运动，书写为 $\mathcal B_0$ 时指反馈。恢复力与反馈满足
$$
 \boxed{\quad \Lambda-\mathcal B_0=\chi^{-1}=L_s-\mathcal D,\quad
 \Lambda=\tau+(EA+Eq^2)/6 .\quad}
$$
$$
 L_s=\tau+EA/6+\frac{\operatorname{Cov}(q,q^3)}{18 S},\qquad
 \mathcal D=\frac{\operatorname{Cov}(q,H)-\operatorname{Cov}(Wq,A)/6}{S}.
$$
$\mathcal B_0$ 包含了零模本身的偏度和峰度。把这些贡献移到 $L_s$ 一侧，$\mathcal D$ 必须由非零模统计随 $q$ 的变化提供。此处分拆恒等，没假设单峰、对称或高斯。

## 2　联合下界

在下表的质量窗内，均有 $L_s>d$，于是若 $\chi\to\infty$，就有 $\mathcal D\ge d-o(1)$。由同轮交叉复核，前三行不附加零模形状与方差条件。后四行明确要求 $S$ 上端，因而覆盖 $S\to0$ 但 $\chi\to\infty$ 的候选。单位为 $s$ 的逆时间。

| 截断尺寸 $R$ | $\tau$ | $S$ 条件 | $d$ |
|---|---|---|---:|
| 3、4、6、12、24、48、96 | $[-.25,0]$ | 无 | .012 |
| $\ge10^5$ | $[-.25,0]$ | 无 | .018 |
| $\ge10^5$ | $[-.28,0]$ | 无 | .001 |
| $\ge10^5$ | $[-.25,0]$ | $\le .010$ | .025 |
| $\ge10^5$ | $[-.28,0]$ | $\le .010$ | .015 |
| $\ge10^5$ | $[-.29,0]$ | $\le .010$ | .008 |
| $\ge10^5$ | $[-.30,0]$ | $\le .003$ | .002 |

关键改进来自对同一个非零模得分方向作联合投影。将 $\psi^2-\int\psi^2$ 和 $q\eta$ 先加再平方，并用稳态的 $q^2$ 方程代换。二次项 $E[q^2 A]$ 前保留负号，正好可以支付活性梯度回返的交叉代价。有限盒的 $36/V$ 扩散项完整保留。见 root/JOINT_ZH.md 和 moments/SIGNED_ZH.md。两者都成立，重叠窗可取更大的下端。

这些是理论格点和连续参数区间的包围。$R\ge10^5$ 是保守数学阈值。表中有限盒用对应球的精确格点数，不代表已有七个匹配的物理尺度，也不把原正质量小盒当作负质量数据。更负的 $\tau<-.30$ 暂无此表的结论。

## 3　还需要多强的动态反馈

记 $\delta$ 为减去同号稳态均值，
$$
 H_m=H-mA/6,\quad
 \mathcal P(Y)=E\left(\int_0^\infty e^{-t}\delta Y(s-t)\,dt\right)^2
 =\int\frac{d\nu_Y(\omega)}{1+\omega^2}.
$$
这里的 $\nu_Y$ 是实际连续时间的中心谱。上表适用时，常数与盒无关，
$$
 \begin{aligned}
 \chi &\asymp 1+V\mathcal P(H-q\delta A/6),\\
 1+V\mathcal P(H_m)&\lesssim\chi
 \lesssim1+V\mathcal P(H_m)+V\mathcal P(A).
 \end{aligned}
$$
第一行仍有一个 $q$ 因子，第二行两个输入只用非零模及总体均值。若两项谱积分均为 $O(V^{-1})$，则 $\Lambda-\mathcal B_0$ 有统一正下界。若 $\chi$ 发散而 $\mathcal P(H_m)=o(S)$，就必须有
$$
 E[W^2 A]/S\le EA-6d+o(1).
$$
例如 $[-.25,0]$ 大盒对应至少 $.108$ 的非零模功率亏损。若给定零模偏差较大的状态并无此亏损，单个 $H_m$ 的真实时间谱就必须承载同阶信号。在 $[-.115,0]$，由路径下尾已有 $\chi\asymp 1+V\mathcal P(H_m)$，无需额外的功率亏损假设。

对于零模和非零模能量都自平均且满足 root/RETURN_ZH.md 式 (11) 的临界候选，任意趋零的频带 $I_R=[-\Omega_R,\Omega_R]$ 上有
$$
 \nu_{H_m}(I_R)=\Lambda^2\nu_q(I_R)+o(S).
$$
主导慢频振幅必须同相。判据始终是先将 $G,C,A$ 带符号合并，再平方。尚未核定原族的实际谱积分。

## 4　更深负质量区的独立检验

在整个 $[-1,0]$ 内，从末端前一个 $s$ 单位的**全部非零模连续历史**可以显式构造零模估计 $\hat q$。设 $P$ 去零模并保留原球。展开原三次项后，非零模漂移里依赖 $q$ 的部分恰为
$$
 -q P\eta^2/6-q^2\eta/6 .
$$
将 $P\eta^2$ 投到垂直于 $\eta$ 的方向，二次项严格消失。用非零模路径得分和截断乘法算子的迹证明，此方向退化的概率小于任意固定逆幂。经原标量漂移校正后，末端均方误差不超过 $C/V$，而使用无限过去的最优估计也至少有 $c/V$ 误差。

定义 $\hat\chi=V{\rm Var}(\hat q)$，有
$$
 (1+\hat\chi)^{-1}\asymp\Lambda-\mathcal B_0.
$$
若 $\chi\to\infty$，上式两侧之比趋于一。令 $\chi_e=V E|\widehat\psi_e|^2$ 取首壳。对于 $0<b<\infty$，
$$
 \left(\chi\to\infty,\ \xi_{\rm 2nd}/L_{\rm box}\to b\right)
 \quad\Longleftrightarrow\quad
 \left(\chi_e\to\infty,\ \hat\chi/\chi_e\to1+(2\pi b)^2\right).
$$
这给了一个无需直接相减两个大反馈的独立静态检验，且不依赖 $\Lambda$ 为正。详见 root/OBSERVER_ZH.md 与 conditional/CONDITIONAL_ZH.md。它用到非零模下尾、投影三次力和局部估计，适用对象是完整隐藏历史。**原五帧相机不能免费获得这些模态，也不能据此认领时间方向 KL。**

上一轮已经说明，锐截断可使 $\xi_{\rm 2nd}$ 在系统快速弛豫时随 $\sqrt R$ 增长。因此，原路线图要求的临界尺度还必须匹配首壳时钟，并排除 UV 造成的表观增长。上述等价检验没有证明存在实现它的调谐，更没有排除所有其他形式的慢化。

## 5　复算、提交与边界

上一轮已推送到工作分支，回读核验了两个分支头及对应新增文件数，GitHub 创建的文件树与本地相同。

| 分支 | 远端提交 | 新增文件数 |
|---|---|---:|
| research/tirg-bounty-D-B04-worker | [dc057f6](https://github.com/starpacker/TIRG/commit/dc057f6f987d95a9ef60f6a4f0bbab1b53bb0df0) | 14 |
| research/tirg-bounty-D-B06-worker | [082b81b](https://github.com/starpacker/TIRG/commit/082b81ba566886b5daee9e1b5816a83697e78449) | 19 |

本轮负质量证明在上述推送之后完成，收在附包内。PUSH_R3.json 记录上轮远端树与父提交。prior 内含上一轮证明和复算依赖。不同篇章有局部记号，尤其 SIGNED 中的 $F$ 是这里的 $H$，RETURN 中的 $F$ 是中心化的 $H-q\delta A/6$。

在解压目录以 Python 3.12 和 SymPy 1.14 复算。默认只检查本轮，增加以下参数同时核对前轮。

~~~sh
python3 -B verify.py --prior
~~~

- 本轮检查覆盖有理数谱和、连续参数包围、非零模功率下尾的常数、有限 Fourier 卷积、联合范数公式及滤波代数。数学论证中的光滑性、极限和随机积分仍须按证明审阅，脚本不替代证明。
- **抽样**使用零新增轨迹。没有生成或打开确认样本，也没有据此缩窄原开发数据的抽样误差。
- **截断**保留原硬球。有限盒格点数、谱分母和区间余量单独包围，未得到跨 UV 实现的物理误差证书。
- **初态**使用连续真稳态。没有把原启动样本偏差置零。
- **时间步**没有离散化真过程。原 MH、时间步和电影似然误差仍需单列。

以上结果属于原三维模型的解析推导，不以高斯校准或近四维一圈预测替代临界验证。下一项直接的理论目标是在原真实族上控制 $\mathcal P(H_m)$ 与 $\mathcal P(A)$，尤其是隐藏功率亏损与有符号三次反馈能否同时出现。尚缺足以区分预注册差异的同一开发配置五帧 KL 双侧界。Phase 03 保持原定案，确认集封存。
