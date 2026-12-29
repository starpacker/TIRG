# 真实多项式漂移的流速测试

即使只有全场生成元而无稳态密度，仍可给原 M1 零模流构造一组精确的带符号见证。这里只证明隐藏流的存在。上游合作者已研究了零模流正性，这里给出独立的短证和可扩展的测试函数。

用 $s$ 单位，$L=\mathbf b\cdot\nabla+\Delta/V$。$\nabla$ 是实 Fourier 坐标梯度。对第 $i$ 个坐标写 $b=b_i$，$J_i=b_i-\partial_i\log p/V$，$D_i=\nabla b_i-\partial_i\mathbf b$。对任何满足 $u'(x)=x g(x)$ 的多项式 $u$ 及其多项式因子 $g$ 构造
$$
 F_u=V L u(b)+g(b) D_i\cdot\nabla b .
$$
则
$$
 E[J_i F_u]=\frac1V E\partial_i [g(b)D_i\cdot\nabla b]. \tag{1}
$$
证明用 $E[J_i U]=E[bU]+E[\partial_i U]/V$。取 $h'(x)=xu'(x)$，$E Lh(b)=0$ 给 $V E[bLu(b)]=-E[u'(b)|\nabla b|^2]$。又 $E\partial_i Lu(b)=E[(\partial_i\mathbf b)\cdot\nabla u(b)]$，抵消后得 (1)。所有矩来自真稳态，有限维径向耗散允许截断后分部积分。

取 $i=0$，$b=b_q$。只有主动项贡献 $D_0=a\nabla G$，且 $D_0$ 与 $q$ 无关，$\nabla_\eta\partial_q b=-\eta/3$。取 $u(x)=x^2/2$，$g=1$，
$$
 \boxed{\quad E[J_q F_u]=-\frac{2a}{3V}EG .\quad}
$$
因 $\eta\cdot\nabla_\eta G=2G$。球内含非零模时，非退化噪声使 $EG>0$。对任一可积平方测试 $h(q)$，$E[J_q h(q)]=0$，由原函数稳态测试再逼近可得。因此
$$
 E J_q^2\ge\frac{4a^2(EG)^2}{9V^2 E\operatorname{Var}(F_u\mid q)}>0.
$$
若不便计算条件方差，可换成更大的全方差。多个 $u$ 可取交叉矩向量 $c$ 和条件残差的 Gram 矩阵 $M$，下端为 $c^\top M^\dagger c$，这里 $c$ 按 (1) 求，奇异情形由正交投影得到。流严格不为零并不决定其投影的尺度，也没有证明奇异耗散方向。
