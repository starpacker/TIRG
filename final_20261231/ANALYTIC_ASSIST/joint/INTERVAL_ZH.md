# 有限矩输入的精确联合符号检查

为[生成元证书](MOMENTS_ZH.md)式 (4) 加入同一组试探对响应方向的投影扣减。给定实多项式列 $p$、漂移方向 $B_i$、目标 $f=q-Eq$，定义
$$
 Q=E[(Lp)(Lp)^t],\quad v=E[(Lp)f],\quad c=E f^2,\quad
 U_{ij}=E[B_i\cdot\partial p_j],\quad D_{ij}=V P_* E[B_i\cdot B_j].
$$
本篇 D 是矩阵。$P_*$ 可以换为真实 Poincaré 常数的任意认证上界。记 $R_i=E[B_i\cdot\partial(-L)^{-1}f]$，对任意列 $\gamma$ 有
$$
 \boxed{\quad |\gamma^t R+\gamma^t U Q^+v|^2
 \le (c-v^tQ^+v)\,\gamma^t(D-UQ^+U^t)\gamma .\quad}
$$
如果只给上述 Gram 信息，这是尖锐的双侧区间。对 $B_a,\ B_F,\ -X$ 同时输入只需改变 $\gamma$ 就能测试 $R_a-\lambda R_F+\sigma R_\tau$。

确实，[生成元证书](MOMENTS_ZH.md)中有号泛函的范数界及 $Y_i[Lp]=-E[B_i\cdot\partial p]$ 给
$$
 \begin{pmatrix}Q&v&-U^t\\ v^t&c&R^t\\ -U&R&D\end{pmatrix}\succeq0 .
$$
可把 $Y_i$ 用其 Hilbert 空间代表元表示，D 与代表元 Gram 之间的半正定差补到额外正交方向。消去 Q 后，右下块为 $C=D-UQ^+U^t$，左上为 $b=c-v^tQ^+v$，非对角为 $R+UQ^+v$。这相当于全部条件
$R=-UQ^+v+\sqrt b\, C^{1/2}y,\ \|y\|\le1$，投影到 $\gamma$ 即得所示区间。用原式 (4) 的最优试探也能得到相同中心，但第二因子只能取 $\gamma^tD\gamma$，当前扣减非负。补全 Gram 可达不代表原 M1 必可取端点。

使用 [moment_interval.py](moment_interval.py) 的 bounds(Q,v,c,U,D,weights)，返回中心和半径平方。sign 对整个区间作严格符号判断，含零返回 UNRESOLVED。只接收整数、有理字符串及 Fraction。消元允许重复列及零枢轴，同时拒绝不兼容的右端和非半正定数据。无需计算特征值或实际伪逆。

目前接口针对精确输入。区间矩应直接保留上面整个半正定矩阵做联合外包，不能用区间中点代入本函数再宣称严格。脚本 [check_interval.py](check_interval.py) 用二维有旋转的高斯过程核对方向、单列投影扣减、重复列及错误拒绝，未把算例当成三维原场输入。
