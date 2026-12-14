# 300 偶二阶源的二次门相关
沿299，正向线性向量 u。D 的二次 Hermite 矩阵为 E Hess D。中心
 ggᵀ−uuᵀ+rH+H²+6T·g−2·10⁻⁷ s² N，
 N=(DFbar)ᵀDFbar+Σ Fbar_i Hess F_i+diag(d₁)。
N 来自298归一化的半 Hessian。逐项与门二次矩阵内积除2。
余项按二次投影的函数二范数给出。b_i 与 b_{i+2} 乘积代价≤√((i+1)(i+2)/2) ‖b_i‖₂‖b_{i+2}‖₂；b_i²/2 代价≤i ‖b_i‖₂²/√2。均由乘积公式配对至余两根指标给出。主 T 自乘项单列为对角阵，频率 k 元为18 Σ_{i+j=−k} T_{ijk}²，使用精确 Frobenius 范数除√2。再乘293门二阶范数。OPENBLAS_NUM_THREADS=1，python -B research300/second.py、price.py。
512点中心RMS 2.998e−7，余项代价RMS 5.437e−7。此项未分辨符号，合并时两者均计。
