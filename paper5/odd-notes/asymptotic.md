# 信号横向投影与两背景相消

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

本节的渐近估计假设 $Q\le1/K$。

## 2　最初的方向集中

沿用[同阶改进稿](axis.md)式 (2)–(5) 的符号。第 $i$ 口的两比特信号行模平方为 $2a_i,2b_i$，归一化后的 Bloch 向量为 $\mathbf r_i,\mathbf s_i$。该稿给出一条共同的 Pauli 轴，允许交换任一方的正负标记。取它为局域 $z$ 轴。两方在这条轴上的分量为 $c_i,t_i$，横向长度为
$u_i=\sqrt{1-c_i^2}, v_i=\sqrt{1-t_i^2}$。
组标 $z_i=\operatorname{sgn}(a_i c_i+b_i t_i)$，零任选。两侧错组权与夹在中间的振幅总量定义为

$$
\begin{array}{ll}
s_A=\sum_i a_i(1-z_i c_i),& W_A=\sum_i a_i u_i=\sum_i |A_{i+}A_{i-}|,\\
s_B=\sum_i b_i(1-z_i t_i),& W_B=\sum_i b_i v_i=\sum_i |B_{i+}B_{i-}| .
\end{array}
$$

本文 $W_A,W_B$ 与同阶稿中的根号加权量不同。由同阶稿式 (5) 及 $C\le 20$（$k\ge3$）知

$$
s=s_A+s_B=\sum_i(a_i+b_i-|a_i c_i+b_i t_i|)=O(K^{-1}).\tag{2}
$$

对足够大 $K$，该式中的根号恒为实数。令 $E_T$ 为记录效应，$p_T=\operatorname{Tr}E_T/4$，$d_i=\sum_{T\in\mathcal F}p_T n_i$。同阶稿中的逐口乘积测试，取一侧横向、另一侧纵向，给出

$$
\begin{split}
d_i&\ge a_i u_i+b_i|t_i|,\quad d_i\ge b_i v_i+a_i|c_i|,\\
W_A&\le\delta+s_B,\qquad W_B\le\delta+s_A . 
\end{split}\tag{3}
$$

还会用到

$$
\sum|a_i-b_i|\le2\delta,\quad d_i\ge\max(a_i,b_i),\quad
\sum(d_i-a_i)=\delta,\quad
\sum(\gamma_i-k a_i)_+\le N\delta ,\tag{4}
$$

以及交换 $A,B$ 的版本。辅助单体密度为 $\Gamma$，对角线为 $\gamma$。

写 $x_T,y_T$ 为 $E_T/\operatorname{Tr}E_T$ 的两个单边 Bloch 向量，零概率记录略去。成功记录满足 $x_T=y_T=0$。设正组计数为 $n$，写 $X_T=(x_{T,z}+y_{T,z})/2$。由单计数恒等式，

$$
\sum_{T\in\mathcal F}p_T(2n-N)X_T=1-s/2,\qquad
\sum_{T\in\mathcal F}p_T(1-|X_T|)\le\frac{\delta+s/2}{N}=O(K^{-2}).\tag{5}
$$

因此 $\sum_{\mathcal F}p_T\|x_{T,\perp}\|^2$ 和 $\sum_{\mathcal F}p_T\|y_{T,\perp}\|^2$ 都是 $O(K^{-2})$，因为 $1-x_{T,z}^2\le4(1-|X_T|)$，另一边同理。另有 $|x_{T,z}-y_{T,z}|\le2(1-|X_T|)$。

## 3　截断少量端口的计数，证明 $s=O(K^{-4/3})$

本节的目的在于排除少数含有大角度信号的端口贡献一阶错组权。只用角度平均还不足以排除这点。

任取 $0\le\omega_i\le1$，满足 $\sum_i \omega_i(a_i+b_i)=O(K^{-1})$。想象每个输出端口再接一个透射率 $\omega_i$ 的分束器，另一输入接真空。令 $m$ 为所有透射臂总计数，$P$ 是这些模式的单粒子投影。这只把每个末端光子按端口概率随机细分。给定原计数，每条细记录的效应与原记录成正比，成功与失败标记、$x_T,y_T$ 不变。以下用 $T$ 也表示细记录。在应用式 (5) 时，正组计数仍按原端口两臂合计。

令 $L=\lceil K^{1/3}\rceil$，取离散函数 $f(0)=0,\ f(m+1)-f(m)=(1-m/L)_+$。有 $0\le f(m)\le\min(m,L)$，二阶前向差模长至多 $1/L$。由式 (4)，

$$
\sum_{\mathcal F}p_T f(m)\le\sum_i\omega_i d_i=O(K^{-1}),\qquad
\sum_{\mathcal F}p_T f(m)^2=O(L/K).
$$

对 $x_{T,\perp}$ 用柯西不等式，对纵向差用 $f\le L$。式 (5) 给出

$$
\left\|\sum_T p_T f(m)x_{T,\perp}\right\|=O(\sqrt L K^{-3/2}),\quad
\left|\sum_T p_T f(m)(x_{T,z}-y_{T,z})\right|=O(L K^{-2}).\tag{6}
$$

现在从输入信号一侧计算同样的期望。将 $B$ 取完全混合，与辅助一起作为背景态 $\psi$，其一体密度矩阵为 $\Lambda=\Gamma+BB^\dagger/2$。这里的列和一体矩阵均已包含上述真空分束器。背景透射臂均值为

$$
\mu=\operatorname{Tr}(P\Lambda)=\sum_i\omega_i(\gamma_i+b_i)=O(1)
$$

因为式 (4) 和所选权重的总量。若加入 $A$ 的单位输入 $\alpha$，输出信号列为 $w=A\alpha$。其投影 $r=Pw$ 满足 $\|r\|^2\le2\sum\omega_i a_i=O(K^{-1})$。由空模式加光子的交换恒等式，

$$
\langle f(m)\rangle_{\rm after}-\langle f(m)\rangle_{\rm before}
=\|r\|^2\langle\Delta f(m)\rangle_\psi+
\langle a_r\psi|\Delta^2 f(m)|a_r\psi\rangle .\tag{7}
$$

混合背景按分量使用。第一项与 $\|r\|^2$ 的差至多 $\|r\|^2\mu/L$。第二项绝对值至多 $\langle r,\Lambda r\rangle/L\le\|r\|^2\mu/L$。这些估计对每个 $\alpha$ 一致。故对 $\frac12\operatorname{Tr}_B\sum_T f(m)E_T$ 的非标量部分，其 Bloch 系数向量为

$$
\sum_T p_T f(m)x_T=\sum_i\omega_i a_i\mathbf r_i+O(1/(KL)).
$$

此处 $\frac12\operatorname{Tr}_B E_T=p_T(I+x_T\cdot\sigma)$。同式对 $B$ 成立。结合 (6) 与 $L=\lceil K^{1/3}\rceil$，得到

$$
\begin{split}
\left\|\sum_i\omega_i a_i\mathbf r_{i,\perp}\right\|,\quad
\left\|\sum_i\omega_i b_i\mathbf s_{i,\perp}\right\|&=O(K^{-4/3}),\\
\left|\sum_i\omega_i(a_i c_i-b_i t_i)\right|&=O(K^{-4/3}). 
\end{split}\tag{8}
$$

依次取 $\omega_i=(r_{i,x})_+,(-r_{i,x})_+,(r_{i,y})_+,(-r_{i,y})_+$。各自的权重总量满足条件，因为 $\sum\omega_i a_i\le W_A$，另一侧只多至多 $2\delta$。取对应坐标再相减，得 $\sum a_i u_i^2=O(K^{-4/3})$。对 $B$ 相同。于是

$$
\ell=\sum_i[a_i(1-|c_i|)+b_i(1-|t_i|)]=O(K^{-4/3}).
$$

对符号相反的端口 $M=\{i:c_i t_i<0\}$，有
$a_i+b_i\le 2s_i+|a_i-b_i|$，其中 $s_i=a_i+b_i-|a_i c_i+b_i t_i|$。确实，在 $M$ 上 $|a_ic_i+b_it_i|\le|a_i-b_i|+a_i(1-|c_i|)+b_i(1-|t_i|)$，且最后两项之和不超过 $s_i$。故 $M$ 的两侧总权重为 $O(K^{-1})$。选其内 $c_i>0$ 和 $c_i<0$ 两个子集的指示函数，应用 (8) 纵向差，得到 $\sum_{i\in M}(a_i|c_i|+b_i|t_i|)=O(K^{-4/3})$。这覆盖了全部额外的符号错配代价，终得

$$
\boxed{s=O(K^{-4/3}),\qquad W_A,W_B\le\delta+O(K^{-4/3}).}\tag{9}
$$

## 4　奇偶见证损失的精确主项上界

以 $g(n)=\lfloor n/2\rfloor$，令
$D_g=\langle g\rangle_{++}-\langle g\rangle_{--}$，
$S=KQ-D_g\ge0$。同阶稿第 4 节给出

$$
1-D_g\le s+s^2/4+L_\Gamma,\qquad
L_\Gamma=\sum_{X=A,B;\pm}\langle r_{X\pm},\Gamma r_{X\pm}\rangle ,
$$

其中 $r_{X\pm}$ 为四条信号列的错误组投影。由 $\sqrt2\le\sqrt{1+q}+\sqrt{1-q}$，有

$$
\sum a_i\sqrt{1-z_i c_i}\le (W_A+s_A)/\sqrt2 .
$$

如同阶稿式 (7) 前的逐侧估计，分开保留两侧平方，

$$
L_\Gamma\le\sum_{X=A,B}
  [\sqrt{k/2}(W_X+s_X)+\sqrt{N\delta s_X}]^2
\le \frac k2(W_A^2+W_B^2)+O(K^{-7/6}).\tag{10}
$$

此处第一项的平方根量为 $O(K^{-1/2})$，第二项为 $O(K^{-2/3})$，所以两者乘积是 $O(K^{-7/6})$。由 $KQ\le1$，已经有 $0\le S\le1-D_g=O(K^{-1})$。

## 5　两条互补分支抵消辅助干涉项

定义 $w(T)=2g(n)/K=(n-[n\ {\rm odd}])/K$。令 $e_j(T)$ 为 $E_T$ 在乘积基态 $j$ 上的对角元。由 $S$ 的定义以及成功记录对两个相对角贡献相同，得到

$$
4S/K=\sum_{T\in\mathcal F}\big[2w e_{--}+2(1-w)e_{++}+e_{+-}+e_{-+}\big].\tag{11}
$$

用 $C^A_-=(E_T)_{+-,--}, C^A_+=(E_T)_{++,-+}$ 表示翻转 $A$ 而保持 $B$ 为负、正的两个矩阵元。用 $C^B_-=(E_T)_{-+,--}, C^B_+=(E_T)_{++,+-}$ 表示另一侧的版本。由于两侧采用同一 Pauli 轴，每个标准 Bell 向量都在乘积奇偶性确定的二维子空间内。上述四个矩阵元在每条成功记录处均为零。

令 $V_{Xi}=\sum_T n_i[w C^X_-+(1-w)C^X_+]$。对正矩阵用 $2|E_{ij}|\le e_i+e_j$，求两侧之和，再用 $\sum_i n_i=N$，得到

$$
\sum_{X,i}|V_{Xi}|\le 2NS/K .\tag{12}
$$

另一方面，一阶计数给出 $\sum_T n_i C^A_-=\sum_T n_i C^A_+=\overline{A_{i+}}A_{i-}$。于是

$$
V_{Ai}=\overline{A_{i+}}A_{i-}
 +\frac1K\sum_T n_i n(C^A_--C^A_+)
 -\frac1K\sum_T n_i\mathbf 1_{\{n\ {\rm odd}\}}(C^A_--C^A_+).\tag{13}
$$

**第二项。** 以 $P$ 表示正组单粒子投影，$a=A_+, b=A_-$，
$\Lambda=B_-B_-^\dagger-B_+B_+^\dagger$。展开有序双计数可得

$$
\begin{split}
\sum_T n_i n(C^A_--C^A_+)
={}&\operatorname{Tr}(P\Lambda)\bar a_i b_i
 +\Lambda_{ii}\langle a,Pb\rangle\\
&+\bar a_i(\Lambda P b)_i+\overline{(\Lambda P a)_i} b_i .
\end{split}\tag{14}
$$

说明如下。正常序化 $n_i n$ 产生的单计数项在两分支相减后为零。其余项中，非对角的 $A$ 矩阵元要求一对 $A$ 的产生与湮灭算符。另一对在背景中取一体密度矩阵，分别为 $\Gamma+B_-B_-^\dagger$ 和 $\Gamma+B_+B_+^\dagger$。直接项、交换项各有两种摆法，减去后只剩式 (14) 的四项。辅助矩阵完全消失。

有 $|\operatorname{Tr}P\Lambda|\le1$，$\sum|\Lambda_{ii}|\le2$，$|\langle a,Pb\rangle|\le W_A$，且 $\|\Lambda\|\le1,\ \Lambda a=0$。故式 (14) 逐口绝对值之和至多 $3W_A+\|P b\|+\|(I-P)a\|\le3W_A+\sqrt{2s_A}$。对 $B$ 也是如此。

**第三项。** 对每一侧用 $|C_{jl}|\le\sqrt{e_j e_l}$，再用式 (11)，有

$$
\sum_{\mathcal F}(|C^X_-|+|C^X_+|)
\le \sqrt{\sum_{\mathcal F}(e_{--}+e_{++})\sum_{\mathcal F}(e_{+-}+e_{-+})}
\le 4\sqrt{QS/K}.
$$

因此两侧的第三项逐口绝对值合计至多 $8N\sqrt{QS/K}/K=O(K^{-3/2})$。综合式 (12)–(14)，

$$
W_A+W_B\le \frac{2N}{K}S
+\frac{3(W_A+W_B)+2\sqrt s}{K}+\frac{8N}{K}\sqrt{QS/K},
\qquad
\boxed{S\ge (W_A+W_B)/2-O(K^{-3/2}).}\tag{15}
$$
