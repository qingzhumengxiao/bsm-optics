# 奇偶扇区对错组损失的精确分解

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

本文研究两颗信号光子、标准双轨 Bell 态、任意 $k$ 光子辅助态以及静态无损被动网络。记 $K=k+1,\ N=k+2$，任取共同 Pauli 轴，允许在任一侧交换正负名称。将所有输出端口任意分成两组。分组可为空。若按完整计数无歧义判决四个等先验 Bell 态，记失败率为 $Q$。文中的算符恒等式本身不需要成功率假设。

## 1　结果概述

令 $n_z$ 为组 $z\in\{+,-\}$ 的计数，$g(n)=\lfloor n/2\rfloor$，$D_g=\langle g(n_+)\rangle_{++}-\langle g(n_+)\rangle_{--}$。因 $N$ 和 $k$ 都是奇数，初始辅助以及加入两颗信号之后分别满足

$$
g(n_+)+g(n_-)=\frac{k-1}2,\qquad
g(n_+)+g(n_-)=\frac{k+1}2.
$$

因此

$$
1-D_g=\sum_{z=\pm} D_z,\qquad
D_z=\langle g(n_z)\rangle_{-z,-z}-\langle g(n_z)\rangle_{\rm aux}.
\tag{1}
$$

按[奇数上界](odd.md)第 2 节中式 (2) 前的失败记录恒等式，$S=KQ-D_g\ge0$。所以

$$
1-KQ=\sum_z D_z-S.
$$

原先估计会把辅助的整个一体密度矩阵都用于放大错组效应。下面的分解表明，当进入某一组的错误信号权 $u_z\le1/K$ 时，辅助在这一组中**已有奇数颗光子**的部分能增加相应的一体项。偶数部分的一体与二体项合并后的贡献非正。

## 2　固定一组，定义四个小矩阵和两个标量

以下暂时省略 $z$。记 $P$ 为该组的单粒子投影，$a=A_{-z}, b=B_{-z}$ 为两条错误方向信号的完整输出列。置 $r=Pa,\ y=Pb$ 及

$$
G=\begin{pmatrix}\|r\|^2&\langle r,y\rangle\\
\langle y,r\rangle&\|y\|^2\end{pmatrix},\quad
u=\operatorname{Tr}G,\quad
w=\operatorname{per}G=\|r\|^2\|y\|^2+|\langle r,y\rangle|^2,\qquad
M=\begin{pmatrix}0&1\\1&0\end{pmatrix}(I-2G)
\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$

这里 $0\le G\le I$，$0\le w\le u^2/2$。设辅助输出态为 $\psi$，混合态可纯化。令 $Z=(-1)^{n_z}$，$\psi_o=(I-Z)\psi/2,\ \psi_e=(I+Z)\psi/2$，**不再次归一化**。记

$$
p_o=\|\psi_o\|^2,\quad
C_\nu=\operatorname{Gram}(a_r\psi_\nu,a_y\psi_\nu),\quad
L_\nu=\operatorname{Tr}C_\nu,\quad Q_\nu=\|a_r a_y\psi_\nu\|^2,\qquad \nu=o,e .
$$

其中 $a_v$ 是湮灭模式 $v$ 的算符，按 $a_v=\sum\overline v_i a_i$ 定义。Gram 的第 $i,j$ 项为 $\langle v_i,v_j\rangle$。$Q_\nu$ 是二次湮灭后的模方，与外部的失败率 $Q$ 分开。因两个组的辅助计数奇偶相反，$p_{o,+}+p_{o,-}=1$。

**精确式和上界**

$$
\boxed{
D_z=u p_o+w(1-2p_o)+\operatorname{Tr}[M(C_o-C_e)]+4(Q_e-Q_o).
}
\tag{2}
$$

$$
\boxed{
D_z\le u p_o+w(1-2p_o)+L_o-(1-Ku)L_e-4Q_o .
}
\tag{3}
$$

式 (2)、(3) 对任意混轨程度都成立。仅在舍弃 $L_e$ 前需要 $Ku\le1$。

## 3　从光子产生与湮灭的交换关系证明

有 $g(n)=n/2-1/4+(-1)^n/4$。加入两条互相正交的信号列使 $n_z$ 的期望增加 $u$。令 $J=I-2P$，则 $Z a_x^\dagger=a_{Jx}^\dagger Z$。辅助中信号模式为空，即 $a_a\psi=a_b\psi=0$。故添加信号后的奇偶期望为

$$
\langle\psi|a_b a_a a^\dagger_{Ja}a^\dagger_{Jb} Z|\psi\rangle.
$$

把两个湮灭算符逐个交换到右侧。记 $d=I-2G$，则 $d_{ij}$ 正是两个湮灭模式与两个反射后产生模式的内积矩阵。

1. 两次收缩产生 $(d_{11}d_{22}+d_{12}d_{21})\langle Z\rangle=(1-2u+4w)(1-2p_o)$。
2. 一次收缩留下四项。以 $d_{11}$ 项为例，剩下 $\langle\psi|a^\dagger_{Jb} a_b Z|\psi\rangle=4\langle a_y\psi|Z|a_y\psi\rangle$，因为 $a_bZ=Za_{Jb}$ 且 $a_{Jb}\psi=-2a_y\psi$。在本组内湮灭一次翻转奇偶，所以这个期望为 $4(C_o-C_e)_{22}$。四项中 $d_{11},d_{22},d_{12},d_{21}$ 依次乘 $C_o-C_e$ 的 $22,11,12,21$ 元。总和是 $4\operatorname{Tr}[M(C_o-C_e)]$。该指标顺序也适用于复数网络。
3. 没有收缩的项为 $16\langle a_r a_y\psi|Z|a_r a_y\psi\rangle=16(Q_e-Q_o)$。同一组内湮灭两次维持奇偶性。

合计后减去初始奇偶期望，除以 4，再加 $u/2$，即式 (2)。

因为 $G\ge0,\ \|G\|\le u$，有 $(1-2u)I\le M\le I$。令 $q_r=\|r\|^2,\ q_y=\|y\|^2$，$L_{r,e}=\|a_r\psi_e\|^2,\ L_{y,e}=\|a_y\psi_e\|^2$。湮灭算符在 $k-1$ 光子空间的范数给

$$
4Q_e\le4(k-1)\min(q_r L_{y,e},q_y L_{r,e})
\le(k-1)u L_e .
$$

最后一步由 $\min(x,y)\le\sqrt{xy}$ 并分别用 $2\sqrt{q_rq_y}\le u,\ 2\sqrt{L_{r,e}L_{y,e}}\le L_e$。将两条估计代入式 (2)，即得式 (3)。

## 4　可以直接使用的推论

若只有一侧有错误投影，例如 $y=0$，则这一组精确满足

$$
D_z=u p_o+L_o-L_e .
\tag{4}
$$

若 $k=1$，则 $Q_o=Q_e=L_e=0$，因而 $D_z=u p_o+w(1-2p_o)+\operatorname{Tr}(M C_o)$。若某组完全没有端口，$G=0$，该组的全部项都为零。若两组都满足 $Ku_z\le1$，令 $s=u_++u_-,\ L_\Gamma=\sum_z(L_{z,o}+L_{z,e})$，则

$$
\begin{aligned}
1-KQ+S
&\le s+L_\Gamma\\
&\quad-\sum_z\big[(2-Ku_z)L_{z,e}+4Q_{z,o}
+(u_z-2w_z)(1-p_{z,o})+w_z\big].
\end{aligned}
\tag{5}
$$

此式中括号每一项非负。$u_z-2w_z\ge u_z(1-u_z)$ 保证第三项非负。当 $1-KQ\ge0$ 时，所有这些余量之和至多 $s+L_\Gamma-S$。

还有一个直接审查候选辅助态的方法。若某组 $p_o=0,\ Ku\le1$，该组的 $D_z\le w\le u^2/2$。同组有大量偶数辅助光子时，原先以 $L_\Gamma$ 为主的估计仍可能很大。式 (3) 把这一组对错组收益的贡献压到至多 $u^2/2$。相反，若试图在接近极限处利用很大的错组刺激项，则需集中在该组辅助数为奇数的部分。
