# 018 条件算子与拒绝原子

采用定案 src/direction_bridge_split_control.py 的 p,h 与 SPLIT_CONTROL.json 五档 eps，另加零对照和三元对称相机 L(y|i)（非对角 noise，非原物理相机）。M(i,y)=p_i L(y|i)，标签条件均值 t=eps h_i。独立提议 p_j，接受 min(1,L_j/L_i)，拒绝加回自身。非对角流 p_i p_j min(L_i,L_j) 对称，故 K 保持给定 y 的后验。迭代 t_n=K^n t 后条件均值仍是 x。对偶数 k，Jensen 给 E[t_n^k|y] 上界，g 取各 t_n(i) 与零中的最佳切点，k g^(k−1)x−(k−1)g^k 给下界。精确枚举可取最大值，带噪估计不能直接取最大。check.py 用有理数逐项比对直接正反边缘、细致平衡与上下界。widths.txt 列为 noise,eps,n,二至八阶偶矩区间宽。运行 python research018/check.py。

## 迁移限制

一次随机转移后的 t(X_n) 边缘分布不变，直接取幂无法收窄。需要算子平均，或给定同根独立分支乘积。三态枚举的收缩速度不能迁移到高维电影。所有结果限于离散校准，不改变 016 四项误差。
