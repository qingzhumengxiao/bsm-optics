# 两种奇偶端点及逐记录正性

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

## 1　保留两个错误奇偶端点的概率

设 $N=K+1,\ Q=P_{\rm fail}\le1/K,\ \delta=NQ-1$。取初稿第 2 节保证的共同轴与分组。设 $n$ 为正组计数，$m=N-n,\ \varepsilon=\mathbf1_{n\text{ 奇}}$，则

$$
n=Kw+\varepsilon,\qquad m=Ku+1-\varepsilon,\qquad
w=2\lfloor n/2\rfloor/K,\quad u=1-w .
$$

令 $S=KQ-D_g$，$s$ 为两侧错组权之和。仍记

$$
d=Ks,\quad t=KS,\quad E=s+S,\quad x_{Xz}=KW_{X,z},\quad x_X=KW_X,\quad
p^2=(x_A^2+x_B^2)/2,\quad C_*=\sum_X x_{X+}x_{X-}.
$$

反设 $E>0$。记单条效应对角元 $e_0,e_1,e_2,e_3$ 依次对应 $--,+-,-+,++$。下文涉及这些量的记录和限于失败集。令 $C_-^A=(E_T)_{+-,--}$，$C_+^A=(E_T)_{++,-+}$，另一侧交换比特。

[渐近稿](asymptotic.md)式 (5) 的第一条等式和初稿式 (3) 给出

$$
\begin{aligned}
\delta+s/2
&=\sum\left[\frac{m e_3+n e_0}{2}+\frac N4(e_1+e_2)\right]\\
&=S+\frac14\sum(e_1+e_2)+\frac12\sum[(1-\varepsilon)e_3+\varepsilon e_0].
\end{aligned}
\tag{1}
$$

第一行也可直接将两个边缘 Bloch 向量纵向分量的均值写成 $(e_3-e_0)/\operatorname{Tr}E_T$ 核对。因此

$$
g=1-t+d/2\ge0,\qquad
\sum[(1-\varepsilon)e_3+\varepsilon e_0]\le 2g/K,\quad
\sum(e_1+e_2)\le4t/K^2 .
\tag{2}
$$

定义误差

$$
e=K\sum_{X,i}|V_{Xi}-\overline{X_{i+}}X_{i-}|
$$

其中 $V_{Xi}$ 如[渐近稿](asymptotic.md)式 (12)，使用原奇偶权 $w$。对每个比特，按渐近稿式 (13) 展开，第二项的误差乘 $K$ 后至多 $3W_X+\sqrt{2s_X}$。第三项中，写

$$
\varepsilon(C_-^X-C_+^X)=\varepsilon C_-^X+(1-\varepsilon)C_+^X-C_+^X.
$$

最后一个 $C_+^X$ 在 $n_i$ 加权后求和给 $\overline{X_{i+}}X_{i-}$。其余两项按式 (2) 用柯西不等式，得

$$
e\le4(x_A+x_B)/K+2\sqrt{d/K}+2(N/K)\sqrt{8gt/K}.
\tag{3}
$$

全程只消耗了错误奇偶端点的质量。特别地，若未使用式 (1)，最后一项不能保留 $g$ 这个因子。

## 2　改进辅助一体密度的逐口估计

记

$$
R=2-x_A-x_B+d,\qquad
r_i^A=d_i-a_i|c_i|-b_i v_i,\qquad R_A=K\sum_i r_i^A.
$$

这里 $R$ 始终是上界，$R_A+R_B\le R$，且 $r_i^A\ge0$。令 $\theta_i=1-z_i c_i,\ d_A=Ks_A$，另一侧相同。压缩稿式 (3) 只用了逐口双计数正性，因此仍有

$$
\gamma_i\le Kd_i+2K\delta a_i
\le K[(1+2\delta)a_i+b_i v_i+r_i^A].
$$

由 $d_i\ge b_i$，$b_i(1-v_i)\le a_i+r_i^A$。对 $X\ge b_i(1-v_i)$，平方根增量随 $X$ 单调下降，故

$$
\sqrt{X+b_i v_i}-\sqrt X
\le \sqrt{b_i}(1-\sqrt{1-v_i})
\le\sqrt{b_i(1-|t_i|)} .
$$

最后一步用 $\sqrt{1+v_i}+\sqrt{1-v_i}\le2$，其中 $|t_i|=\sqrt{1-v_i^2}$。于是

$$
\sqrt{\gamma_i/K}\le(1+1/K)\sqrt{a_i}+\sqrt{r_i^A}+\sqrt{b_i(1-|t_i|)} .
\tag{4}
$$

对式 (4) 乘 $K\sqrt{2a_i\theta_i}$，在每个组内求和。主项用 $\sqrt{2\theta_i}\le u_i+\theta_i$，后两项的两组合计分别至多 $\sqrt{2d_A R_A}$ 和 $\sqrt{2d_A d_B}$。因此对四个局部错误投影的二次型 $L_{X,z}$ 有

$$
\sqrt{2K L_{X,z}}\le x_{Xz}+\eta_{Xz},\quad
\sum_{X,z}\eta_{Xz}\le\eta:=2.415d+3/K+\sqrt{2dR}.
\tag{5}
$$

这里 $\eta_{Xz}\ge0$。两个交叉根号项的和至多 $\sqrt2 d$，两个 $R_X$ 项的和至多 $\sqrt{2dR}$。保留 $S\le s+s^2/4+L_\Gamma$，得

$$
t\le d+d^2/(4K)+p^2-C_*+(1+d)\eta+\eta^2/2 .
\tag{6}
$$

## 3　两个标量的递推

使用初稿第 5 节的非负余量

$$
b=K B_*=K\sum_{X,i}\left(\sum_T n_i U_X-|V_{Xi}|\right)
\le2(N/K)t-2+R-d+e .
\tag{7}
$$

其中 $U_A=[w(e_0+e_1)+u(e_3+e_2)]/2$，交换 $e_1,e_2$ 得 $U_B$。式 (7) 给出

$$
g\le(R+e)/2+t/K .
\tag{8}
$$

**逐记录不等式。** 记 $D_X=U_X-w|C_-^X|-u|C_+^X|\ge0$。有

$$
wu |C_+^A|\le\frac32 u U_A+\frac23(D_A+D_B).
\tag{15}
$$

证明时设 $v_i=\sqrt{e_i}$。用 $|C_+^A|\le v_2v_3$ 和

$$
2(D_A+D_B)\ge
G=w[(v_0-v_1)^2+(v_0-v_2)^2]+u[(v_3-v_2)^2+(v_3-v_1)^2].
$$

将式 (15) 两边乘 12，只需证

$$
9u[w(v_0^2+v_1^2)+u(v_2^2+v_3^2)]+4G-12wu v_2v_3\ge0 .
$$

当 $u=0,1$ 显然。$0<u<1$ 时，按 $v_0,\dots,v_3$ 的顺序，实对称二次型矩阵的顺序主子式为

$$
\begin{aligned}
&w(9u+8),\\
&w(16+124u+9u^2-81u^3),\\
&uw(9u+8)(52+81u^2-81u^3),\\
&3u^2w(64-592u+6960u^2+3300u^3-5049u^4-1215u^5).
\end{aligned}
$$

最后一项括号内至少 $64-592u+3996u^2>0$。其余项直接为正，故式 (15) 成立。

令 $J_A=\sum_{i\in+}|\sum_T n_i m C_+^A|$。由

$$
nm=K^2wu+Kw(1-\varepsilon)+Ku\varepsilon
$$

将式 (15) 求和。第一项用 $K u\le m,\ K\sum m U_A\le b+x_{A-}+e$ 及 $N\sum(D_A+D_B)\le B_*$。其余两项分别由式 (2) 和 $\sum u e_3\le 2S/K$ 控制。得

$$
\begin{aligned}
J_A
&\le \tfrac32(b+x_{A-}+e)+\tfrac23 b+
\sqrt{8gt/K}+\sqrt8 S\\
&\le \tfrac{13}{6} b+\tfrac32(x_{A-}+e)+\sqrt{8gt/K}+\sqrt8 S .
\end{aligned}
\tag{16}
$$
