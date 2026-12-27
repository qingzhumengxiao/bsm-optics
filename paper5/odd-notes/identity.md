# 奇偶余量及有序双计数的四项

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

使用[同阶稿](axis.md)式 (2)–(5) 的共同 Pauli 轴。两侧行 Bloch 向量在该轴上的分量为 $c_i,t_i$，横向长度为 $u_i,v_i$，组标 $z_i$ 为 $a_i c_i+b_i t_i$ 的符号。记

$$
s_A=\sum_i a_i(1-z_ic_i),\quad W_A=\sum_i a_i u_i=\sum_i|A_{i+}A_{i-}|,
\quad s=s_A+s_B,\qquad d=Ks,\quad x_X=KW_X .
$$

另一侧 $B$ 同理，$X$ 代指任一侧。$s_X$ 正是两列投到错误组的模方之和。由上述共同轴引理和[渐近稿](asymptotic.md)式 (3)、(4)，

$$
d\le20,\quad x_A\le1+Ks_B,\quad x_B\le1+Ks_A,\qquad
\sum(a_i-b_i)_+\le1/K,\quad
\sum(\gamma_i+b_i-Ka_i)_+\le1.
\tag{1}
$$

其中 $d\le20$ 直接由 $s\le1-\sqrt{1-2(4+12K/k)\delta-48\delta^2}$ 平方比较。强度界也可交换两侧使用。

## 2　奇偶余量和横向重叠

设 $n$ 为正组计数，$g(n)=\lfloor n/2\rfloor$，$D_g=\langle g\rangle_{++}-\langle g\rangle_{--}$。令

$$
S=KQ-D_g,\quad E=s+S,\quad t=KS,\qquad w=2g(n)/K,\quad u=1-w.
$$

对每条记录写信号效应 $E_T$，其对角元 $e_0,e_1,e_2,e_3$ 依次对应 $--,+-,-+,++$。设 $C_-^A=(E_T)_{+-,--}$，$C_+^A=(E_T)_{++,-+}$，另一侧交换比特。所有成功记录有 $e_0=e_3,\ e_1=e_2$，四个 $C_\pm^X$ 都为零。以下对记录的求和只保留失败记录。由定义及纵向一阶计数，

$$
\begin{aligned}
4S/K&=\sum[2w e_0+2u e_3+e_1+e_2],\\
\delta+s/2&=\sum\left[\tfrac12((N-n)e_3+n e_0)+\tfrac N4(e_1+e_2)\right]\ge S .
\end{aligned}\tag{2}
$$

第二式中用 $\sum n(e_3-e_0)=2-s$ 及 $\sum(e_3-e_0)=0$。故 $S\ge0,\ t\le1+d/2\le11$。反设 $E>0$。

现在设置背景 $\Psi=a_{B_+}^\dagger\psi$，其一体密度为 $\Lambda$。继续使用 $a=A_+,b=A_-,P=P_+$，令 $R=I-P,\ r=Pb,\ v=Ra,\ y=RB_+$。

令 $F$ 在正组的对角元为 $\overline{\overline{a(i)}b(i)}/|a(i)b(i)|$，分母为零时任选单位相位，负组取零。记 $\chi=F^\dagger a,\ H=\sum_i F_{ii}n_i,\ Z=(-1)^n$。

**普通双计数。** 对正组口 $i$ 有

$$
\sum n_i m C_+^A
=\operatorname{Tr}(R\Lambda)\overline{a(i)}b(i)
+\Lambda_{ii}\langle a,R b\rangle
-\overline{a(i)}(\Lambda r)_i
+\overline{(\Lambda v)_i}b(i).
$$
