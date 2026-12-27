# 空模式添加和双变量差分

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

## 4　加一颗信号光子的双变量公式

以辅助加上一颗 $B_\sigma$ 光子作为背景 $\psi_\sigma$，$\sigma\in\{-,+\}$，其一体密度 $\Lambda_\sigma=\Gamma+B_\sigma B_\sigma^\dagger$。对混合辅助可以纯化，以下算符在纯化参考上取恒等。令 $a=A_+,\ b=A_-$，则 $a_a\psi_\sigma=a_b\psi_\sigma=0$，其中 $a_x$ 表示模式 $x$ 的湮灭算符，关于下标反线性。

考虑正组内子投影 $M\le P$ 及其计数 $m$，二者由输出口投影组成，允许先用真空分束器细分输出。对计数函数 $F(m,n)$ 定义

$$
D_P F=F(m,n+1)-F(m,n),\quad
D_M F=F(m+1,n+1)-F(m,n+1).
\tag{7}
$$

第二个差分是先将 $n$ 平移一次再取 $m$ 差分。二者可交换，且 $D_P+D_M$ 等于同时平移两计数后的前向差。对于 $X=P,M$，以下的 $Xa$ 均指单粒子投影。由

$$
[a_a,F]=\sum_{X=P,M}(D_X F)a_{Xa},\qquad
[F,a_b^\dagger]=\sum_{Y=P,M}a_{Yb}^\dagger D_Y F
$$

得到

$$
\begin{aligned}
\sum_T F(m,n) C_\sigma(T)
&=\langle a_a^\dagger\psi_\sigma|F|a_b^\dagger\psi_\sigma\rangle\\
&=\sum_X \langle a,X b\rangle\,\langle D_X F\rangle_{\psi_\sigma}
+\sum_{X,Y}\langle a_{Yb}\psi_\sigma|D_YD_XF|a_{Xa}\psi_\sigma\rangle .
\end{aligned}
\tag{8}
$$

推导时先将左边的 $a_a$ 移过 $F$，由于两信号模式正交且为空，零阶项为零。再将 $a_{Xa}$ 移过 $a_b^\dagger$，由对易子产生第一项。将剩下的 $D_XF$ 移过 $a_b^\dagger$ 即得第二项。式 (8) 只取 $n$ 时相应地保留 $X=Y=P$ 即可。若两边都是同一单位模式 $a=b$，还需恢复零阶项 $\langle F\rangle_{\psi_\sigma}$。

## 6　对横向分量作随机细分

在正组选择任一组 $0\le\omega_i\le u_i$，负组取零。在每个口接透射率 $\omega_i$ 的真空分束器，$M$ 计透射臂，$P$ 仍计正组两臂之和。给定原记录，每条细分记录的效应是原效应的非负倍数，故原记录上的判决不变。若 $V$ 表示细分的单粒子等距映射，则 $V^\dagger M V=\Omega=\operatorname{diag}(\omega_i)$。加入细分器后的信号列和背景态仍用原名称书写，以下带 $i$ 的行分量指细分前的列。

两个背景下的透射计数均值满足

$$
\mu_\sigma=\langle m\rangle_{\psi_\sigma}
=\sum_i\omega_i(\gamma_i+|B_{i\sigma}|^2)
\le kW_A+N\delta+1=O(1)
$$

因为 $\sum(\gamma_i-k a_i)_+\le N\delta$。更重要的是，对两条信号列 $x=a,b$，

$$
\begin{aligned}
\|a_{M x}\psi_\sigma\|
&=\sqrt{\langle\Omega x,\Lambda_\sigma\Omega x\rangle}
\le\sum_i\omega_i |x_i|\sqrt{\gamma_i+|B_{i\sigma}|^2}\\
&\le\sqrt{2k}\sum_i\omega_i a_i+
\sqrt{2\sum_i a_i\omega_i^2}\sqrt{N\delta+1}
\le C(\sqrt k W+\sqrt s).
\end{aligned}
\tag{12}
$$

第一行右边使用细分前的 $\Lambda_\sigma,x$，因细分后的背景一体密度正是 $V\Lambda_\sigma V^\dagger$。第二行用了 $|x_i|^2\le2a_i$，$\sum a_i\omega_i^2\le\sum a_i u_i^2\le2s_A$。这一步与只估 $\mu_\sigma$ 不同，关键是两个投影都给出一个 $\Omega$。
