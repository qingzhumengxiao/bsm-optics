# 为什么错组会让另外两种输入付出失败概率

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)

2026 年 12 月 19 日。本稿沿用四个等先验标准双轨 Bell 态、与信号独立的固定光子数辅助、任意有限真空模式、静态无损被动网络、末端完整光子数分辨、无歧义判决的模型。辅助内部允许任意纠缠。成功率以输入态已制备成功为条件，包含全部未判决记录。

## 1　结论及读法

设 $k\ge3$ 为奇数，$K=k+1,N=K+1$。记平均失败率为 $Q$，$\delta=NQ-1$。得到

$$
\boxed{\quad P_{\rm succ}\le 1-\frac1N-\frac1{27KN}.\quad}
$$

对各自的 $K$ 单独计算更强。下表为向上取整的百分数。

|辅助光子|旁路构造|解析估计|
|---:|---:|---:|
|3|75%|79.80912897%|
|5|83.333…%|85.60818377%|
|7|87.5%|88.82216566%|

[核验程序](check_order.py)只用标准库，运行 python -B check_order.py。程序不生成网络，也不计算单个干涉图样。它用整数平方比较和有理数不等式，将下文适用于任意网络的符号界代成具体值。[逐项分数](order.csv)保留更多位。对已有更强定理的区间仍取较强结果。

粗略解释如下。把一个输出口指定给 $+$ 或 $-$ 组后，如果两颗信号应该分别落在正确组，则一对同号信号会使相应组的计数增加二。取计数除以二向下取整，正好增加一。这给出奇数情形所需的失败率。允许信号进错组时，这个增加量会打折。下面证明同一次错组也会迫使另外两种输入留下失败概率。把这一部分重新计入下界，限制就更紧。这里的 $+,-$ 指单比特某条共同 Pauli 轴上的两个基态，和 Bell 态上标的正负号是两种不同标记。

## 2　只用单口矩的新不等式

选定一条共同 Pauli 轴，允许给其中一侧交换正负名字。四个乘积输入按 $--,+-,-+,++$ 编号 $0,1,2,3$。输出端口 $i$ 两侧信号行各自的模平方为 $2a_i,2b_i$，归一化投影对应的 Bloch 向量为 $\mathbf r_i,\mathbf s_i$，纵向分量为 $c_i,t_i$。设 $w_i=(a_i+b_i)/2,\ m_i=\min(a_i,b_i)$，另把辅助单独输出的一体密度记为 $\Gamma$，$\gamma_i=\Gamma_{ii}$。无信号的行方向可任选。四列正交归一，故 $\sum w_i=\sum a_i=\sum b_i=1$。

记录 $T$ 的四维正效应记为 $E_T$，其四个对角元为 $e_0,e_1,e_2,e_3$。成功记录的效应必为单个 Bell 投影的非负倍数，四个下述单比特翻转矩阵元全部为零，且 $e_0=e_3,e_1=e_2$。用 $\mathcal F$ 记失败集。定义

$$
F_i=\sum_{T\in\mathcal F}n_i(T)E_T,\qquad d_i=\operatorname{Tr} F_i/4.
$$

全记录单口矩为 $(\gamma_i+a_i+b_i)I+a_i\mathbf r_i\cdot\sigma\otimes I+I\otimes b_i\mathbf s_i\cdot\sigma$，由单光子数算符在两信号输入各有一颗的空间上直接展开。对一侧取半偏迹后，成功部分只给标量项，故 $d_i\ge\max(a_i,b_i)$，$\epsilon_i=d_i-w_i\ge0,\ \sum\epsilon_i=\delta$。

短暂省略口标。写

$$
L=ac+bt,\ M=ac-bt,\quad U=a\sqrt{1-c^2},\quad V=b\sqrt{1-t^2}.
$$

$F_i$ 的四个对角元依次可写为

$$
D-L,\quad R+M,\quad R-M,\quad D+L,\qquad D+R=2d .
$$

四个单比特翻转矩阵元的模由全记录矩直接给定。应用二阶主子式非负，

$$
\begin{aligned}
U^2&\le\min\{(D-L)(R+M),(D+L)(R-M)\},\\
V^2&\le\min\{(D-L)(R-M),(D+L)(R+M)\}.
\end{aligned}
$$

将右边的两个最小值相加，得到 $U^2+V^2\le 2DR-2\max(D|M|,R|L|)$。

取组标 $z_i=\operatorname{sgn}L$，零值任选。错组权为

$$
s_i=a_i(1-z_i c_i)+b_i(1-z_i t_i)=2w_i-|L|,\qquad s=\sum_i s_i.
$$

由 $(a+b)^2\le2(a^2+b^2)$，

$$
s_i^2+2s_i|L|\le 4DR-4\max(D|M|,R|L|)+M^2 .
$$

当 $R\le s_i/2$ 时，有 $D\ge R\ge|M|$，且 $2s_i|L|\ge4R|L|$。把这两条代入，可得
$s_i^2\le4R(D-|L|)=4R(s_i+2\epsilon_i-R)$。当 $R>s_i/2$ 时把 $R$ 换成 $s_i/2$，最后的不等式自动成立。令 $R'_i=\min(R_i,s_i/2)$，对各口求和再用柯西不等式，

$$
s^2\le4\left(\sum_i R'_i\right)\left(s+2\delta-\sum_i R'_i\right).
$$

取较小的根并恢复实际的 $R_i$，得到

$$
\boxed{\quad
 \frac N2\sum_{\mathcal F}(e_1+e_2)=\sum_i R_i
 \ge\frac12\big(\sqrt{s+\delta}-\sqrt\delta\big)^2 .\quad} \tag{1}
$$

这个式子本身还没有用到 $k$ 的奇偶性。

令 $n$ 为正组计数，$g(n)=\lfloor n/2\rfloor$，$D_g=\langle g\rangle_{++}-\langle g\rangle_{--}$，$S=KQ-D_g$。因为 $N$ 为奇数，$0\le v=2g(n)/K\le1$。用成功记录的 $e_0=e_3$ 以及两种输入的总概率归一化，

$$
4S/K=\sum_{\mathcal F}\big[2v e_0+2(1-v)e_3+e_1+e_2\big].
$$

故

$$
\boxed{\quad S\ge\frac K{4N}\big(\sqrt{s+\delta}-\sqrt\delta\big)^2.\quad}\tag{2}
$$

## 3　按两侧信号的较小强度取共同坐标轴

本节沿用两个已经推导的代数估计，说明相对旧稿的改动。细节可对照[二阶计数稿](counts.md)式 (2)–(7) 及[同阶改进稿](axis.md)式 (3)、(4)。这里只用它们的中间推导，不使用其门槛结论。

对有序口对 $i,j$，任取对应两侧的归一化行 $u_i,v_i$，令 $X=|u_i u_j^\dagger|^2=(1+\mathbf r_i\cdot\mathbf r_j)/2,\ Y=|v_i v_j^\dagger|^2$。二阶计数稿式 (7) 后第 1、3、4 步给出

$$
k\sum_{ij}\sqrt{m_i a_i m_j a_j}\,X(1-Y)\le3K\delta+k\delta^2/4 .
$$

其中三项一次误差分别为 $2K\delta,K\delta/2,K\delta/2$，交叉内积只需 $k\delta^2/4$。交换两侧同样成立。旧稿第 2 步改用更大的 $a_i a_j$，在这里保留较小的下界 $m_i m_j$，直接对两式相加。

记 $M_0=\sum m_i\ge1-\delta,\ T_m=\sum m_i\mathbf r_i\mathbf s_i^{\mathsf T}$。由
$X(1-Y)+Y(1-X)=[1-(\mathbf r_i\cdot\mathbf r_j)(\mathbf s_i\cdot\mathbf s_j)]/2$，

$$
M_0^2-\|T_m\|_F^2\le 12 K\delta/k+\delta^2.
$$

若 $H_A,H_B$ 为同阶改进稿式 (3) 的角度损失，则 $H_A+H_B\le2\delta$。交换两侧取 $H_A\le\delta$，该稿式 (4) 之前逐行估计直接给
$\|\operatorname{off} T_m\|_F\le(11/5)H_A+\delta\le3.2\delta$。这次没有把 $m_i$ 扩大到 $w_i$。记

$$
R_0=(1-\delta)^2-24K\delta/k-2(1+3.2^2)\delta^2 .
$$

以下只在 $\delta<1,R_0>0$ 时使用。三个对角元的模之和至多 $M_0$。它们的平方和超过 $M_0^2/2$，所以最大模 $\lambda$ 超过 $M_0/2$。其平方加上 $(M_0-\lambda)^2$ 是平方和上界。因此

$$
2\lambda\ge M_0+\sqrt{M_0^2-24K\delta/k-2(1+3.2^2)\delta^2}
\ge1-\delta+\sqrt{R_0}.
$$

沿该坐标轴，按需交换第二侧正负名字，使 $\lambda=\sum m_i c_i t_i$。因 $|a_i c_i+b_i t_i|\ge 2m_i c_i t_i$，

$$
s\le 2(1-\lambda)\le 1+\delta-\sqrt{R_0}. \tag{3}
$$

### 3.1　用四条信号列正交压低交叉项

保留刚才选定的共同坐标轴。记 $s_A=\sum_i a_i(1-z_i c_i),\ s_B=\sum_i b_i(1-z_i t_i)$，所以 $s_A+s_B=s$。二阶计数稿式 (7) 第 4 步中，$E_B$ 项为

$$
\sum_j\sqrt{m_j/b_j}\,\Delta^B_j
 \sum_i l_i(1-Y)\Re(\bar x y),
\quad
 l_i=\sqrt{m_i b_i},\quad
 \Delta^B_j=\gamma_j+a_j-Kb_j ,
$$

其中 $x=u_i u_j^\dagger,\ y=v_i v_j^\dagger$。零分母的乘子定义为零。令 $\tau_i=\sqrt{a_i b_i}$，有
$\sum_i\tau_i u_i^\dagger v_i=0,\ 0\le\tau_i-l_i\le(a_i-b_i)_+/2,\ \sum_i(\tau_i-l_i)\le\delta/2$。

在第二侧所选坐标基下，记 $D_j$ 为 $v_j^\dagger v_j$ 的对角部分。用上面的零矩阵恒等式，内和未取实部时可写为

$$
\sum_i l_i u_j u_i^\dagger v_i (D_j-YI)v_j^\dagger
 -\sum_i(\tau_i-l_i)u_j u_i^\dagger v_i(I-D_j)v_j^\dagger .
$$

若 $v_j$ 的两个模平方为 $p,1-p$，则 $\|(I-D_j)v_j^\dagger\|=\sqrt{p(1-p)}\le1/2$。再令 $d_{ij}=v_iD_jv_i^\dagger=(1+t_i t_j)/2$，则

$$
\begin{aligned}
 \|v_i(D_j-YI)\|^2
 &= (Y-d_{ij})^2+t_j^2(1-t_i^2)/4\\
 &\le (1-t_i^2)(1-t_j^2)/4+t_j^2(1-t_i^2)/4
 =(1-t_i^2)/4 .
 \end{aligned}
$$

其中 $Y-d_{ij}$ 为两个 Bloch 向量横向分量内积的一半，使用的是轴分量，未取绝对值。

与下节逐口估计相同，利用第一侧沿纵轴、第二侧在横向平面上的乘积输入，有 $b_i\sqrt{1-t_i^2}\le d_i-a_i|c_i|$。因此

$$
\left|\sum_i l_i(1-Y)\bar x y\right|
 \le \tfrac12\sum_i b_i\sqrt{1-t_i^2}+\tfrac14\delta
 \le \tfrac12 s_A+\tfrac34\delta .
$$

由 $\sum_j|\Delta_j^B|\le2K\delta$，原来 $E_B$ 项的 $K\delta/2$ 现在可替换为 $K\delta(s_A+1.5\delta)$。交换两侧后的对应项用 $s_B$。其余项不变，重新相加可得

$$
M_0^2-\|T_m\|_F^2
 \le\frac Kk(10+2s+6\delta)\delta+\delta^2 .
$$

设 $q=2(1-\lambda)$。只要 $R_0>0,\ \delta<1$，之前已得 $2\lambda>M_0\ge1-\delta$。仍使用同一对角平方和上界以及 $s\le q$，由此

$$
(1+\delta-q)^2=(2\lambda-1+\delta)^2\ge(2\lambda-M_0)^2
 \ge (1-\delta)^2-\frac Kk(20+4q+12\delta)\delta-22.48\delta^2 .
 \tag{3a}
$$

## 4　直接利用辅助强度约束

设 $P_z$ 为分组投影，$X_\pm$ 为 $X=A,B$ 任一侧的两条信号列。令 $L_\Gamma=\sum_{X,z}\langle P_z X_{-z},\Gamma P_z X_{-z}\rangle$。因 $\Gamma$ 半正定，逐口作向量三角不等式即得 $\sqrt{L_\Gamma}\le\sum_i\sqrt{\gamma_i s_i}$。

[门槛压缩稿](density.md)式 (3) 的证明在最后一步之前给出 $\gamma_i+b_i\le Kd_i+2K\delta a_i$。交换两侧并取平均，得

$$
\gamma_i/K\le\alpha w_i+\epsilon_i,\qquad \alpha=1-K^{-1}+2\delta .
$$

可以把两项放在同一根号内估计。下式同时控制辅助强度及错组权。

$$
\boxed{\quad
\sqrt{(\alpha w_i+\epsilon_i)s_i}
\le\sqrt\alpha\,\big[\sqrt2(w_i-m_i c_i t_i)+\epsilon_i\big].\quad}\tag{4}
$$

当 $w_i=0$ 时 $s_i=0$，结论成立。其余情形将 $a_i,b_i,d_i,\epsilon_i,m_i,s_i$ 全部除以 $w_i$，省略下标，令 $a+b=2$，$\epsilon=d-1$，错组权暂记为 $s'$。由于 $\alpha\ge3/4>1/\sqrt2$，

$$
\sqrt{(1+\epsilon/\alpha)s'}\le (1+\epsilon/\sqrt2)\sqrt{s'} .
$$

若 $ct\le0$，用 $s'\le2$ 已足够。否则把 $c,t$ 改为绝对值，并按需交换两侧，使 $0<c\le t\le1$。令 $a=1+e,\ b=1-e,\ m=1-|e|$，且 $u=\sqrt{1-c}$。此时

$$
s'=a(1-c)+b(1-t)=2u^2-(1-e)(t-c).
$$

若 $u=0$ 则 $s'=0$。若 $u>0$，从平方根在 $2u^2$ 处的切线上界得到

$$
(1+\epsilon/\sqrt2)\sqrt{s'}
 \le \sqrt2 u-\frac{(1-e)(t-c)}{2\sqrt2\,u}+u\epsilon.
$$

用第一侧沿横截面、第二侧沿纵轴的乘积输入，分别取与行向量投影相反的方向。两个 Bloch 向量的坐标支撑互不相交，四个 Bell 投影的概率均为 $1/4$，因此成功记录的计数贡献与四态平均相等。从该乘积输入的失败计数非负得
$\epsilon\ge(1-e)t+(1+e)\sqrt{1-c^2}-1$。横向投影为零时可任选横向单位向量。

因 $1-u\ge0$，证明式 (4) 只需验证

$$
\sqrt2[1-(1-|e|)ct-u]
 +(1-u)\big[(1-e)t+(1+e)\sqrt{1-c^2}-1\big]
 +\frac{(1-e)(t-c)}{2\sqrt2\,u}\ge0 .
$$

此式对 $e$ 在 $[-1,0]$ 和 $[0,1]$ 上分别为仿射式。在 $e=\pm1$ 时左边至少为 $(\sqrt2-1)(1-u)$。在 $e=0$ 时左边对 $t$ 的斜率为

$$
1-u-\sqrt2 c+\frac1{2\sqrt2 u}
 \ \ge\ 1-\frac3{\sqrt2}+u+\frac1{2\sqrt2 u}
 \ \ge\ 1-\frac3{\sqrt2}+\sqrt[4]2>0 .
$$

首步用到 $\sqrt2 u^2\ge2u-1/\sqrt2$。故只需检查 $t=c$。由凹函数的弦下界 $\sqrt{2-u^2}\ge\sqrt2-(\sqrt2-1)u$，有 $c+\sqrt{1-c^2}-1\ge\sqrt2 u(1-u)$。代入后左边至少为 $\sqrt2 u^3(1-u)\ge0$，式 (4) 成立。恢复原始权重并对所有端口求和即得

$$
\boxed{\quad \sqrt{K L_\Gamma}\le K\sqrt\alpha\,\big[\sqrt2(1-\lambda)+\delta\big].\quad}\tag{5}
$$

## 5　有理代入

[奇偶扇区分解](sectors.md)式 (5) 给出当 $Ks\le1$ 时 $1-KQ+S\le s+L_\Gamma$。将式 (2) 一起使用。反设 $K\delta\le z$，取 $h=1/K$，定义

$$
B=(2+24/(1-h))z+21.48hz^2,\qquad
L_0=z+\frac B{1+\sqrt{1-hB}} .
$$

由式 (3) 有 $Ks\le Kq\le L_0$。只测试 $0<z\le1/2,\ hB<1,\ L_0\le1$，此时 $q\le h$。将式 (3a) 展开，利用 $\delta\le hz$ 与 $q\ge0$，有

$$
q^2-2Aq+hC\ge0,\quad
 A=1-\frac{hz(1+h)}{1-h},\qquad
 C=\left(4+\frac{20}{1-h}\right)z+\left(22.48+\frac{12}{1-h}\right)hz^2 .
$$

只在 $A>h,\ A^2>hC$ 时使用，故 $q$ 不超过较小的根。得到

$$
Ks\le Kq\le L=\frac{C}{A+\sqrt{A^2-hC}} .
$$

程序另行检查 $L\le1$。写 $\bar\alpha=1-h(1-2z)$，由式 (5) 得

$$
J=\bar\alpha(L/\sqrt2+z)^2\ge K L_\Gamma .
$$

函数 $u\mapsto u-(\sqrt{u+z}-\sqrt z)^2/[4(1+h)]$ 单调增加。根差项的平方在 $z$ 变大时减小。因此反设要求

$$
\frac{1-z}{1+h}\le L+J-\frac{(\sqrt{L+z}-\sqrt z)^2}{4(1+h)} .\tag{6}
$$

程序严格验证相反方向。对于统一界 $z=1/27$，先取 $h=1/4$ 单独检查 $k=3$。对 $k\ge5$ 用 $h\le1/6$，上式中的 $\bar\alpha$ 统一放宽到 1，其他各项取 $h=1/6$ 恰好是最宽松方向。两个情形左减右的裕量分别超过 0.033 和 0.160。对于表格的每一个 $K$ 则独立选 $z$ 并重验 (6)。取根用精度 $10^{-14}$ 的有理上下包围，取整后验证相邻整数的平方，二分仅用于找到可检验的 $z$。故上界与浮点优化无关。
