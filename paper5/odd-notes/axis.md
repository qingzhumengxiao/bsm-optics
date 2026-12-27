# 共同坐标轴与角度损失

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

## 2　先取得共同的 Pauli 轴

回顾基本量。两侧的信号列记为 $A,B$，第 $i$ 行的模平方之和分别为 $2a_i,2b_i$，归一化行向量所定义的纯态投影的 Bloch 向量记作 $\mathbf r_i,\mathbf s_i$。零行方向任取。记 $w_i=(a_i+b_i)/2,\ m_i=\min(a_i,b_i)$。每个完整记录 $T$ 的四态平均概率为 $\bar p_T$，令 $d_i=\sum_{\mathcal F}n_i\bar p_T$。由双计数相消稿式 (2)、(6)、(8) 及第 6 节第一段，

$$
\begin{aligned}
& d_i\ge\max(a_i,b_i),\quad \sum_i d_i=1+\delta,\quad
\sum_i(w_i-m_i)\le\delta,\\
&\sum_i (\gamma_i+b_i-Ka_i)_+\le K\delta,\qquad
\sum_i (\gamma_i+a_i-Kb_i)_+\le K\delta,\\
& T=\sum_i w_i\mathbf r_i\mathbf s_i^{\mathsf T},\quad
 \|T\|_F^2\ge1-C\delta-6\delta^2,\qquad C=4+12K/k .
\end{aligned}\tag{2}
$$

这里 $\gamma_i=\Gamma_{ii}$ 是辅助态单独输出的平均计数。矩阵 $T$ 与充当求和下标的记录按上下文区分。下文所有 Pauli 轴均用四个标准 Bell 态定义的 $X,Y,Z$ 轴。

对 Pauli 指标集 $J$，取两侧 Bloch 向量分别沿 $-\mathbf r_{i,J}$ 和 $-\mathbf s_{i,J^c}$，非零时归一，零时用完全混合态。两向量的非零坐标不相交，故此乘积输入对四个标准 Bell 投影的概率各为 $1/4$，对每条成功记录的概率都与均匀混合输入相同。比较一阶计数，用该乘积输入的失败计数非负，得到

$$
d_i\ge a_i\|\mathbf r_{i,J}\|+b_i\|\mathbf s_{i,J^c}\|.
$$

定义 $\theta_i,\phi_i$ 为两向量到最近带符号坐标轴的夹角，$h(t)=\sin t+\cos t-1$。若最近坐标分别为 $j,l$，将 $J=\{j\}$ 与 $J=\{l\}^c$ 两式相加，得

$$
H_A+H_B:=\sum_i a_i h(\theta_i)+\sum_i b_i h(\phi_i)\le2\delta . \tag{3}
$$

必要时交换两侧，使 $H_A\le\delta$。

用 $\operatorname{off}$ 表示去对角元。对每一行单独令 $j$ 为 $\mathbf r_i$ 最大绝对分量的坐标，
$x=|r_{ij}|,\ u=\sqrt{1-x^2},\ v=\sqrt{1-s_{ij}^2}$。则
$\|\operatorname{off}(\mathbf r_i\mathbf s_i^{\mathsf T})\|_F\le\sqrt{u^2+x^2v^2}$。
由 $b_i v\le d_i-a_i x$ 与三角不等式，

$$
m_i\sqrt{u^2+x^2v^2}
 \le a_i\sqrt{u^2+x^2(1-x)^2}+x(d_i-a_i)
 \le \tfrac{11}5 a_i h(\theta_i)+(d_i-a_i).
$$

最后一步用 $x\ge1/\sqrt3$。若 $u>0$，有

$$
\frac{1-x}{u}\le \sqrt{2-\sqrt3}<13/25,\qquad
\frac{x^2(1-x)^2}{u^2}=\frac{x^2(1-x)}{1+x}\le\frac{8}{81}<1/10,\qquad
\tfrac{25}{12}\sqrt{11/10}<11/5 .
$$

若 $u=0$ 则直接成立。由式 (2) 得

$$
\|\operatorname{off}T\|_F\le(1+1+11/5)\delta,\quad
2\sum_j T_{jj}^2-1\ge 1-2C\delta-48\delta^2=:R(\delta). \tag{4}
$$

对角元绝对值之和至多 1，这是逐行柯西不等式。若 $R>0$，最大绝对对角元 $\lambda$ 大于 $1/2$，并且 $\sum T_{jj}^2\le\lambda^2+(1-\lambda)^2$，故 $2\lambda\ge1+\sqrt R$。

选此最大项的共同坐标轴，必要时翻转 $B$ 侧的正负标记。记两侧对应坐标为 $c_i,t_i$。取组标 $z_i$ 为 $a_i c_i+b_i t_i$ 的符号，零时任选正负。每条信号列可分为正确组分量与错误组分量。两侧错组权分别为 $s_A=\sum a_i(1-z_i c_i)$、$s_B=\sum b_i(1-z_i t_i)$，合计

$$
s=s_A+s_B=2-\sum_i|a_i c_i+b_i t_i|\le2(1-\lambda)\le 1-\sqrt R . \tag{5}
$$

这里使用了 $|ac+bt|\ge(a+b)ct$。若 $ct\le0$ 自动成立，其余由两项同号可得。

## 3　控制错组分量与辅助态的实际重叠

对于任意单位 Bloch 向量，若 $\theta$ 为到最近带符号 Pauli 轴的夹角，$p$ 为任一坐标的绝对值，则

$$
p+\sqrt{1-p^2}-1\le h(\theta).
$$

证明如下。最大坐标模为 $x$。若取的并非最大者，则 $p\le\min(x,\sqrt{1-x^2})\le1/\sqrt2$，而左边在这一区间单调递增。令 $b=\sqrt{1-p}\in[0,1]$。函数 $\sqrt{2-b^2}$ 的凹性给出
$\sqrt{2-b^2}\ge\sqrt2-(\sqrt2-1)b$。乘以 $b$ 并移项，得到
$\sqrt{1-p}-(1-p)\le (p+\sqrt{1-p^2}-1)/\sqrt2$。若坐标与组标相反，根号下大于等于 1，对应差值非正。故

$$
W_A=\sum_i a_i\sqrt{1-z_i c_i}\le s_A+H_A/\sqrt2,\qquad
W_B\le s_B+H_B/\sqrt2. \tag{6}
$$

记第一侧两条信号列的错误组投影为 $r_{A+},r_{A-}$。每口只可能落入其中一条，其振幅模为
$\ell_i=\sqrt{a_i(1-z_i c_i)}$。由式 (2) 得

$$
\sum_i (\gamma_i-k a_i)_+
\le \sum_i(\gamma_i+b_i-Ka_i)_++\sum_i(a_i-b_i)_+\le N\delta .
$$

利用 $\Gamma$ 半正定，故 $|\Gamma_{ij}|\le\sqrt{\gamma_i\gamma_j}$，再用柯西不等式，

$$
\begin{aligned}
\sum_{\pm}\langle r_{A\pm},\Gamma r_{A\pm}\rangle
 &\le \left(\sum_i\ell_i\sqrt{\gamma_i}\right)^2\\
 &\le \left(\sqrt k\,W_A+\sqrt{N\delta s_A}\right)^2 .
\end{aligned}
$$

把两侧结果相加，用二维向量三角不等式与 $W_A+W_B\le s+\sqrt2\delta$，即得

$$
\boxed{\displaystyle
L_\Gamma:=\sum_{X=A,B;\,\pm}\langle r_{X\pm},\Gamma r_{X\pm}\rangle
\le [\sqrt k(s+\sqrt2\delta)+\sqrt{N\delta s}]^2 .}\tag{7}
$$

此式不需要辅助态的最大单模占据数保持常数，也不假设辅助态的一体密度矩阵为对角阵。

## 4　奇数条件的作用

取 $n$ 为正组计数，$g(n)=\lfloor n/2\rfloor$，比较 $++$ 和 $--$ 两个乘积输入，记期望差为 $D_g$。成功记录的效应与一个 Bell 投影成正比，它给两个对角输入的概率相同。于是两输入的总失败率相等且各不超过 $2Q$。由 $N$ 奇，$0\le g\le K/2$，故 $D_g\le KQ$。

如果两颗信号都进正确组，则正组计数平移 2 或 0，两种 $g$ 恰好相差 1。加入一个原先空的信号模式时，双计数相消稿第 6 节的产生算符恒等式说明，实际与理想平移的期望误差不超过 $\|r\|^2+\langle r,\Gamma_{\rm before} r\rangle$。先加 $A$，再加 $B$，第二次一体密度矩阵多了一项 $A_\pm A_\pm^\dagger$。对应的额外误差为

$$
\sum_\pm|\langle A_\pm,r_{B\pm}\rangle|^2
=\sum_\pm|\langle r_{A\pm},r_{B\pm}\rangle|^2\le s_A s_B\le s^2/4 .
$$

对平移后的 $g$ 同样成立。两种输入的误差合并给出

$$
\frac{1-K\delta}{N}=1-KQ\le 1-D_g
 \le s+\frac{s^2}{4}+[\sqrt k(s+\sqrt2\delta)+\sqrt{N\delta s}]^2 . \tag{8}
$$
