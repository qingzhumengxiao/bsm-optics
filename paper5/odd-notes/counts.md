# 二阶计数与强度约束

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

两个双轨光子处于四个标准 Bell 态之一，等先验。辅助光子与信号独立，固定为 $k$ 颗，内部可任意纠缠，允许任意有限个真空模式。使用静态被动无损幺正网络，末端分辨光子数。只把唯一支持一个标准 Bell 标签的结果计为成功。定义

$$
N=k+2,\quad K=k+1,\quad Q=P_{\rm fail},\quad \delta=NQ-1.
$$

对任意奇数 $k\ge1$，令

$$
C_k=4+\frac{12K}{k},\qquad
H_k(t)=1-2C_k t-12t^2-
 \left(1-\frac1{NK}+\frac{t}{N}\right)^2 .
\tag{1}
$$

以下证明 $\delta\ge0$ 且 $H_k(\delta)\le0$。设正根为 $t_k$，则

$$
\boxed{1-\frac1K\ \le\ P_k^\star\ \le\ 1-\frac{1+t_k}{N}.}
$$

## 2. 一阶计数和失败余量

四条信号列分为等距矩阵 $A,B$，满足 $A^\dagger B=0$。在第 $i$ 行写成 $\sqrt{2a_i}u_i,\sqrt{2b_i}v_i$。单位行向量给出投影 $P_i=u_i^\dagger u_i=(I+\mathbf r_i\cdot\sigma)/2,\ Q_i=v_i^\dagger v_i=(I+\mathbf s_i\cdot\sigma)/2$。零行方向任取。两组权重的和各为一，加权方向的和各为零。设 $\Gamma_{ij}=\langle c_j^\dagger c_i\rangle_{\rm aux}$，$\gamma_i=\Gamma_{ii}$。

记录 $T$ 的四维效应为 $E_T$，平均概率 $\bar p_T=\operatorname{Tr}E_T/4$。成功记录必为一个 Bell 投影的非负倍数。因此任意成功记录的单边约化阵都是标量阵。记失败集为 $\mathcal F$。在固定输入占据 $(1,1,k)$ 上展开计数算符得到

$$
\sum_T n_i E_T=\gamma_i I+2a_i P_i\otimes I+2b_i I\otimes Q_i .
$$

对 $B$ 取半偏迹并减去标量部分，得到 $a_i\mathbf r_i\cdot\sigma$，全部来自失败。由正性

$$
d_i=\sum_{\mathcal F} n_i\bar p_T\ge\max(a_i,b_i),\quad
\sum_i d_i=1+\delta,\qquad
\sum_i|a_i-b_i|\le2\delta.
\tag{2}
$$

本页以下不需要辅助纯态，只有第 7 节的一光子加强单独归约到纯态。

## 3. 二阶计数的精确分解

取有序光子对 $w_{ij}=n_i(n_j-\mathbf1_{i=j})$，同口也计。记 $f_{ij}=\sum_{\mathcal F}w_{ij}\bar p_T$。用

$$
x=u_i u_j^\dagger,\quad y=v_i v_j^\dagger,\quad X=|x|^2,\quad Y=|y|^2,\quad d=1-X,\quad e=1-Y.
$$

无下标的 $d$ 在此代表方向差。下文所有双重求和均为有序对。写 $h_i^A=b_i+\gamma_i,\ h_i^B=a_i+\gamma_i$，各自的和为 $K$。令 $\operatorname{tl}M=M-\operatorname{Tr}(M)I/2$，记

$$
L_u(z)=\operatorname{tl}(zu_i^\dagger u_j+\bar z u_j^\dagger u_i),\quad
R_A=\operatorname{tl}\left(\tfrac12\operatorname{Tr}_B\sum_Tw_{ij}E_T\right).
$$

直接展开两个湮灭算符。取走两颗 $A$ 光子的项为零，未取走 $A$ 的项为标量，其余项含一对 $A$ 的产生与湮灭。代入
$\operatorname{tl}(P_i+P_j)=L_u(x)$，得到

$$
\begin{split}
R_A&=(a_i h_j^A-a_j h_i^A)(P_i-P_j)+L_u(Z_A),\\
Z_A&=(a_i h_j^A+a_j h_i^A)x+
 2\sqrt{a_i a_j}\left(\sqrt{b_i b_j}y+\Gamma_{ij}\right).
\end{split}\tag{3}
$$

交换 $A,B$、$a,b$、$u,v$、$x,y$ 得 $R_B,Z_B$。特别注意两式中的 $\Gamma_{ij}$ 方向相同。

定义 $p_A=\operatorname{Re}(\bar x Z_A)$。直接相乘知它是 $\operatorname{Tr}[(P_i+P_j)R_A]/2$。两项在无迹厄米矩阵空间中正交，且

$$
\|L_u(z)\|_{\rm op}^2=|z|^2-(\operatorname{Im}\bar x z)^2
=(\operatorname{Re}\bar x z)^2+d|z|^2.
$$

成功部分消失，失败部分去迹前为迹 $2f_{ij}$ 的正矩阵，故

$$
f_{ij}^2\ge\|R_A\|_{\rm op}^2
 =p_A^2+d\left[|Z_A|^2+(a_i h_j^A-a_j h_i^A)^2\right].
\tag{4}
$$

又因 $\sum_j w_{ij}=K n_i$，有 $\sum_{ij}p_A=K$ 及 $\sum f_{ij}=K(1+\delta)$。

由 $|p_A|\le\sqrt X f_{ij}$ 知 $d f_{ij}\le 2(f_{ij}-p_A)$。若 $f_{ij}>0$，用 $df_{ij}^2\le f_{ij}^2-p_A^2$ 得 $d|Z_A|\le(f_{ij}^2-p_A^2)/f_{ij}\le2(f_{ij}-p_A)$。零值时直接由 (4) 判断。故

$$
\sum d f_{ij}\le2K\delta,\qquad
\sum d|Z_A|\le2K\delta,\qquad
\sum e f_{ij},\ \sum e|Z_B|\le2K\delta .
\tag{5}
$$

## 4. 强度与方向的辅助估计

把去迹前的失败二阶矩分别在 $I-P_i,I-P_j$ 上取期望。这两项非负，和为 $2(f_{ij}-p_A)$，差的绝对值为 $2d|a_i h_j^A-a_j h_i^A|$。因此
$\sum d|a_i h_j^A-a_j h_i^A|\le K\delta$。
又 $2d=1-\mathbf r_i\cdot\mathbf r_j$。对 $a_i>0$ 写 $z_i=h_i^A/a_i$，则

$$
\sum_{ij}(\mathbf r_i\cdot\mathbf r_j)|a_i h_j^A-a_j h_i^A|
=-2\int_0^\infty\left\|\sum_{z_i>t}a_i\mathbf r_i\right\|^2dt\le0 .
$$

这是对 $|z_i-z_j|$ 作阈值积分，利用了加权方向为零。零权行的贡献对另一个指标求和为零。因此

$$
\|\Delta^A\|_1\le2K\delta,\qquad \Delta_i^A=h_i^A-Ka_i .
\tag{6}
$$

对 $B$ 同理。两组 $\Delta$ 各自的正部、负部总量均至多 $K\delta$。

## 5. 新步骤，先把辅助干涉项消去

令 $m_i=\min(a_i,b_i)$，则 $\sum(a_i-m_i)=\sum(b_i-m_i)\le\delta$。用 $m=m_i m_j,\ a=a_i a_j,\ b=b_i b_j$ 作为本节缩写。把 (3) 中 $Z_A,Z_B$ 分别乘 $\sqrt{m/a}/2,\sqrt{m/b}/2$，结果记作 $U,V$。遇零分母相应乘子定义为零。两项的 $\sqrt m\Gamma_{ij}$ 正好抵消，给出

$$
\begin{split}
U-V&=k\sqrt{ma}\,x-k\sqrt{mb}\,y+E_A x-E_B y,\\
E_A&=\tfrac12\sqrt{m/a}\,(a_i\Delta_j^A+a_j\Delta_i^A),\\
E_B&=\tfrac12\sqrt{m/b}\,(b_i\Delta_j^B+b_j\Delta_i^B).
\end{split}\tag{7}
$$

以下给出每一步的方向和常数。

1. 由 (5)、$|\operatorname{Re}\bar x Z_A|\le f_{ij}$，有
$\sum e\,\operatorname{Re}[\bar x(U-V)]\le2K\delta$。
2. 定义 $U_{AB}=4\sum a X e$。由于 $\sqrt{ma}\ge m$，且 $\sum_i a_i X=1/2$，有
$\sum\sqrt{ma}\,Xe\ge U_{AB}/4-\delta$。这里用 $a-m=(a_i-m_i)a_j+m_i(a_j-m_j)$。
3. 令 $l_i=\sqrt{m_i b_i},\ t_i=\sqrt{a_i b_i}$。因 $\sum t_i u_i^\dagger v_i=0$，且 $0\le t_i-l_i\le(a_i-b_i)_+/2$，

$$
\sum l_i l_j e\,\operatorname{Re}(\bar x y)
\le \left\|\sum l_i u_i^\dagger v_i\right\|_F^2\le\delta^2/4 .
$$

第一步去掉的部分非负，因为 $Y$ 是投影 $Q_i$ 的 Gram 矩阵，$\bar x y$ 也是 Gram 核或其共轭，逐项乘积仍为半正定。
4. 由 (6) 的负部估计、$\sum_i a_i X=1/2$，有
$\sum e X E_A\ge-K\delta/2$。对 $E_B$ 按 $i,j$ 对称展开，得到

$$
\sum e\,\operatorname{Re}(\bar x y) E_B
 =\sum_j \sqrt{m_j/b_j}\,\Delta_j^B\sum_i l_i(1-Y)\operatorname{Re}(\bar x y).
$$

固定 $j$，由信号列正交得 $\sum_i t_i\bar x y=0$。故内和等于
$\sum_i l_i(3/4-Y)\operatorname{Re}(\bar x y)-\frac14\sum_i (t_i-l_i)\operatorname{Re}(\bar x y)$。
因 $\max_{0\le Y\le1}\sqrt Y\,|3/4-Y|=1/4$，其绝对值至多 $\sum_i t_i/4\le1/4$。于是整个 $E_B$ 误差不超过 $K\delta/2$。

合并后

$$
\frac{k U_{AB}}4\le
 2K\delta+k\delta+k\delta^2/4+K\delta/2+K\delta/2,
\quad
\boxed{U_{AB},U_{BA}\le C_k\delta+\delta^2.}
\tag{8}
$$

特别地，式 (7) 并未假定强度相同或要求单体占据数有额外上界。

## 6. 由相关性转为奇数界

定义 $T_A=\sum a_i\mathbf r_i\mathbf s_i^{\mathsf T}$，另一个矩阵 $T_B$ 改用 $b_i$，令 $T=(T_A+T_B)/2$。展开 $U_{AB}$ 得
$U_{AB}=1-\|\sum a_i\mathbf s_i\|^2-\|T_A\|_F^2$。
由 (2) 有 $\|T_A-T_B\|_F\le2\delta,\ \|\sum a_i\mathbf s_i\|\le2\delta$，故

$$
2\|T\|_F^2-1\ge R=1-2C_k\delta-12\delta^2 .
$$

若 $R>0$，最大奇异值 $\lambda$ 满足 $2\lambda\ge1+\sqrt R$。因为核范数至多一，故 $\lambda\ge\|T\|_F^2>1/2$，而 $\|T\|_F^2\le\lambda^2+(1-\lambda)^2$。

用左右奇异向量 $\mathbf u,\mathbf v$ 作为两边的局域亮方向，反向为暗方向。取 $c_i=\mathbf u\cdot\mathbf r_i,\ t_i=\mathbf v\cdot\mathbf s_i$。把 $a_i c_i+b_i t_i\ge0$ 的口归入亮组，其余归暗组。四条信号列在错误组内的单光子概率之和为

$$
s=2-\sum_i|a_i c_i+b_i t_i|\le2(1-\lambda)\le1-\sqrt R .
$$

这用到 $|ac+bt|\ge(a+b)ct$ 对 $a,b\ge0,\ |c|,|t|\le1$ 成立。

用 $n$ 表示亮组计数，取 $g(n)=\lfloor n/2\rfloor$。从相同辅助出发，分别加两颗亮和两颗暗信号。添加一个未占据的单位模式 $w$ 时，理想计数增量 $j$ 为 1 或 0，错误组分量为 $r$。设 $\Delta(n)=g(n+1-j)-g(n+j)$。产生湮灭交换关系给出

$$
\langle g(n)\rangle_{a_w^\dagger\psi}-\langle g(n+j)\rangle_\psi
=\|r\|^2\langle\Delta(n)\rangle_\psi+
\langle a_r\psi|[\Delta(n+1-j)-\Delta(n+j)]|a_r\psi\rangle.
$$

推导时先用 $g(n)a_w^\dagger=a_w^\dagger g(n+j)+a_r^\dagger\Delta(n)$，再用 $a_w\psi=0$。两函数模长均至多一，添加前的一体密度矩阵算符范数至多 $k$，因为先加的信号与辅助正交。式子对平移后的 $g$ 也成立。因此 $D=\langle g\rangle_{++}-\langle g\rangle_{--}\ge1-Ks$。

任一 Bell 向量在任意两套局域基下的系数矩阵是幺正阵除以 $\sqrt2$，两个对角元模长相等。成功记录对 $D$ 无贡献，两个输入的总失败概率相同且至多为 $2Q$。总光子数为奇数时 $0\le g\le K/2$，所以 $1-Ks\le D\le KQ$。代回可得

$$
R\le\left(1-\frac1{NK}+\frac\delta N\right)^2 .
$$

若 $R\le0$ 则自动成立。这证明了 (1)。当 $k\to\infty$ 时 $C_k\to16$，由二次方程知 $t_k\sim1/(16\,k^2)$。
