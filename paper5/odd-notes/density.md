# 逐口辅助密度上界

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

$$
d=Ks,\quad t=KS,\quad x_{Xz}=KW_{X,z},\quad x_X=KW_X,\quad
 p=\sqrt{(x_A^2+x_B^2)/2},\quad
 A_*=\tfrac12\sum_{X,z}x_{Xz}^2,\quad
 C_*=\sum_X x_{X+}x_{X-}=p^2-A_* .
$$

## 2　改进辅助密度及其误差估计

对每口定义

$$
r_i^A=d_i-a_i|c_i|-b_i v_i\ge0,\qquad
 R_A=K\sum_i r_i^A,\quad R=2-x_A-x_B+d\ge R_A+R_B .
$$

此处 $R$ 是标量余量，$d_i$ 是失败记录的逐口平均计数。使用

$$
\gamma_i\le Kd_i+2K\delta\,a_i . \tag{3}
$$

为证明它，沿用[双计数相消稿](counts.md)式 (3) 的 $R_A^{ij}$，即有序双计数效应在第一侧取半偏迹后去迹，记其 Bloch 系数为 $\mathbf b_{ij}$。写 $h_i=\gamma_i+b_i$。对每个 $j$ 沿 $\mathbf r_j$ 取投影，原式展开得

$$
\sum_j\mathbf r_j\cdot\mathbf b_{ij}
 = h_i+a_i\,\mathbf r_i\cdot\sum_j h_j\mathbf r_j .
$$

直接项分别来自 $a_j h_i$ 和 $a_i h_j\mathbf r_i\cdot\mathbf r_j$，交换项按 $j$ 求和为零，因为 $(\Gamma+BB^\dagger/2)A=0$。左侧至多 $\sum_j f_{ij}=K d_i$。又 $\sum a_j\mathbf r_j=0,\ \sum|h_j-Ka_j|\le2K\delta$ 由双计数相消稿式 (6) 得到，故式 (3) 成立。
