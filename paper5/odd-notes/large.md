# 复相位抽取和双背景消去，将一般奇数充分门槛降至 $K=4096$

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)

2026 年 12 月 19 日。证明以[一万稿](distance.md)所列的光子计数恒等式为基础，重新推导新的不等式和全部数值参数。对应的[独立有理检查器](verify_large.py)只用 Python 标准库，支持 3.7 及以后版本。

**拟证命题。** 两颗信号光子分别编码两个普通双轨比特，四个标准 Bell 态等先验。辅助独立于信号，内部允许任意纠缠，光子总数固定为奇数 $k$。允许任意有限个真空模式、静态无损被动幺正、末端完整光子数分辨，判决不得报错。令 $K=k+1,\ N=K+1$。则

$$
\boxed{\quad K\ge4096\quad\Longrightarrow\quad
P_k^\star=P_{k-1}^\star=1-\frac1K .\quad}
$$

并且每个达到这个值的网络都必须存在一条共同 Pauli 轴，使四条信号列按轴上正负标记精确分组。这里 $K=4096$ 对应 $k=4095$ 颗辅助，总数为 4097。这是一个充分门槛，未由本推导判断更小奇数。

**证明思路。** 假想一个超过或追平前一偶数的网络。一阶和二阶计数矩将四条信号列限制到接近共同分组的状态。接下来在检测记录里给少数点击加复相位标记，按记录计算一个有界复数。这是对已有记录的数学加权。给两个背景用互补权重后，大部分由辅助产生的项彼此抵消。于是错组总量只占允许余量的很小部分。另一方面，若仍有任何错组，刺激干涉必须很强。用普通双计数和奇偶加权分别估计同一个相干量，两种估计互相矛盾。

## 1　起点与记号

以下只假设平均失败率 $Q\le1/K$。设失败集为 $\mathcal F$，记录 $T$ 的信号效应为 $E_T$。四个乘积输入依次为 $--,+-,-+,++$，记录对角元为 $e_0,e_1,e_2,e_3$。成功效应为 Bell 投影的非负倍数，故 $e_0=e_3,\ e_1=e_2$，单比特翻转矩阵元均为零。记 $C_-^A=(E_T)_{+-,--},C_+^A=(E_T)_{++,-+}$，交换比特得 $C_\pm^B$。辅助纯化为 $\psi$，一体密度为 $\Gamma$，$\gamma_i=\Gamma_{ii}$。一切算符在纯化系统上取恒等。

第 $i$ 口的两侧信号行模平方为 $2a_i,2b_i$，Bloch 方向在选定共同轴上的坐标为 $c_i,t_i$，横向长度为 $u_i,v_i$。失败计数的平均记 $d_i=\sum_{\mathcal F}n_i\operatorname{Tr}(E_T)/4$。用[一般奇数稿](odd.md)第 2、3 节的共同坐标轴与式 (3)，组标 $z_i=\operatorname{sgn}(a_i c_i+b_i t_i)$，零值任选。正组计数 $n$，各组投影 $P_z$。写

$$
\begin{aligned}
&s_A=\sum_i a_i(1-z_i c_i),\ s_B=\sum_i b_i(1-z_i t_i),\
 s=s_A+s_B,\quad d_X=Ks_X,\quad d=Ks,\\
&x_{Xz}=K\sum_{i\in z}|X_{i+}X_{i-}|,\qquad
 x_X=\sum_z x_{Xz},\quad X=A,B,\\
&x=\max(x_A,x_B),\quad y=\min(x_A,x_B),\quad
 P=x+y,\quad p=\sqrt{(x^2+y^2)/2},\\
&g_0(n)=\lfloor n/2\rfloor,\quad D_g=\langle g_0\rangle_{++}-\langle g_0\rangle_{--},\\
&S=KQ-D_g,\quad E=s+S,\quad t=KS,\quad g=1-t+d/2,\quad h=1/4096.
\end{aligned}
$$

这里的下标 $i$ 只表示输出口，$d_i$ 与 $d_X$ 用途不同。$P$ 是标量，两区投影用下标。若 $E=0$，恰有精确分组且 $KQ=D_g=1$。以下反设 $E>0$。

由 $0\le\delta=NQ-1\le1/K$，一般奇数稿式 (3) 直接给 $d\le14.1$。验证时取 $B=2+24/(1-h)+21.48h$，有 $1+B/(1+\sqrt{1-hB})<14.1$。只用式 (3)，无须该稿其余改进。用 $d_i\ge a_i u_i+b_i|t_i|$ 及交换两侧的版本得

$$
x_X\le1+d_Y,\quad P\le2+d,\quad
\sum(a_i-b_i)_+\le h,\quad \sum(\gamma_i+b_i-Ka_i)_+\le1 .\tag{1}
$$

最后一式来自[二阶计数稿](counts.md)式 (6)。以 $w=2g_0(n)/K,\ \bar w=1-w$，由[手算稿](identity.md)式 (2) 有

$$
4S/K=\sum_{\mathcal F}(2w e_0+2\bar w e_3+e_1+e_2),\qquad 0\le t\le1+d/2 .
$$

若得到 $s/E\le C/K$ 且 $3Ch<2$，就有

$$
d\le\alpha t,\quad \alpha=\frac{Ch}{1-Ch},\quad d\le\frac{Ch}{1-3Ch/2}.\tag{2}
$$

## 2　一次抽取同时读出两个横向坐标

对 $A$ 侧作一次测试，另一侧同理。只选一个组和其中一层口，临时同时翻转两比特正负名字及组名使受测组为正组。令 $a=A_+,\ b=A_-$，这一节带下标的 $a_i$ 仍表示半行强度。令 $P_+$ 为所测组的投影。对所选口以概率 $\omega_i=u_i$ 随机标记每颗光子，其余口取零。这正是抽取率 $\omega_i$ 的真空分束器加计数，两个子口均留在原组。记第 $i$ 个抽取臂投影为 $M_i\le P_+$，所有抽取臂正交。给每颗被标记的光子附上单位复数

$$
\eta_i=\frac{\overline{\bar a(i)b(i)}}{|a(i)b(i)|}.
$$

乘积为零时任选相位。这里给数据乘相位，不改变网络。对本次测试标到的 $m$ 颗光子，令 $Z_m$ 为这些相位的和。

### 2.1　一个有界复函数

取整数 $L\ge2,\ J=\lfloor3L/2\rfloor$，令

$$
c_L=\frac{3(J-L)}{4JL(J-1)(J-2)},\qquad
 A(L)=\frac{(J+1)(3L-J)}{4L}.
$$

定义 $f(0)=0,\ f=Z_m g_m$，其中

$$
g_m=\begin{cases}
1-(m-1)/(2L)+c_L(m-1)(m-2)(m-3)/3,&1\le m\le J,\\
 A(L)/m,&m\ge J .
\end{cases}
$$

两支在 $J$ 一致。写 $\partial_i f$ 为加一颗相位 $\eta_i$ 所得差分。则

$$
|f|\le\min(m,A(L)),\quad |\partial_i f|\le1,\quad
|\partial_i f-\eta_i|\le m/L,\quad |\partial_i\partial_j f|\le1/L.\tag{3}
$$

对 $m\ge1$ 令 $v_m=g_m-g_{m+1}$。在 $m\le J$ 是 $1/(2L)-c_L(m-1)(m-2)$，在 $m\ge J$ 是 $A(L)/(m(m+1))$。两式匹配，$0\le v_m\le1/(2L)$ 且非增。前段 $g_m-(m+1)v_m=1-m/L+4c_L m(m-1)(m-2)/3$，其相邻差递增，最后一次差为 $(2J-3L)/(JL)\le0$，终值为零。故 $m g_m$ 非减至 $A(L)$。因 $\partial_i f=\eta_i g_{m+1}-v_m Z_m$，有 $|\partial_i f|\le g_{m+1}+m v_m\le1$，这里 $1-g_{m+1}=\sum_{j=1}^m v_j$。同理第二个误差至多 $m/L$。二阶差分模至多 $2v_{m+1}+m(v_m-v_{m+1})$。前段等于 $1/L$，尾段为 $4A(L)/((m+1)(m+2))\le1/L$，在 $m=0$ 直接代入。式 (3) 得证。

### 2.2　计数权和交换恒等式

用

$$
q(n)=\frac{n(n-1)(3N-2n-2)}{N(N-1)(N-2)},\quad q_-=q,\quad q_+=1-q,\qquad
 q_1=1.501,\quad q_2=2.123 .
$$

有 $q(N-n)=1-q(n),\ q\le1.126w,\ 1-q\le1.126\bar w,\ |\Delta q|\le q_1/K,\ |\Delta^2 q|\le6/K^2$。由[分层稿](cubic.md)式 (C)

$$
\sum_{T,X}|q C_-^X+(1-q)C_+^X|\le q_2 S/K .
$$

每一侧、每一层只需要两个组的两次测试。取两次的条件期望，即使组别重命名使矩阵元取复共轭，绝对值仍相同。设 $f_*=\sum_{\rm 层} A(L)$，则所有测试的失败记录端合计至多 $2q_2 f_* S/K$。

对函数 $F(n,\text{标记列表})$ 定义 $\Delta_P F=F(n+1,\cdot)-F$，$\Delta_i F=\partial_i F(n+1,\cdot)$。它们可交换，加在 $M_i$ 上的光子造成的总差分正是 $\Delta_P+\Delta_i$。设 $v,w'$ 是状态 $\Phi$ 中的空模式。记 $Q_P=P_+,\ Q_i=M_i$，有

$$
\langle a_v^\dagger\Phi|F|a_{w'}^\dagger\Phi\rangle
=\langle v,w'\rangle\langle F\rangle_\Phi
+\sum_j\langle v,Q_jw'\rangle\langle\Delta_j F\rangle_\Phi
+\sum_{j,l}\langle a_{Q_l w'}\Phi|\Delta_j\Delta_l F|a_{Q_j v}\Phi\rangle .\tag{4}
$$

这是把产生、湮灭算符各穿过一次对角计数函数的等式，也可从[二次权稿](addition.md)式 (8) 对每个标记臂单独保留而得。指标顺序由 $a_v F=F a_v+\sum_j (\Delta_j F)a_{Q_j v}$ 及其产生算符版本固定。

取 $\Phi=\psi_\sigma=a_{B_\sigma}^\dagger\psi,\ v=a,\ w'=b,\ F=fq_\sigma$，对两背景求和。常数项为零。按 (4) 分为 $P,M,PP,PM,MP,MM$ 六类。单个 $M$ 的主项取实部，因 $\bar a(i)b(i)\eta_i=|\bar a(i)b(i)|$，给出每口的目标 $a_i u_i^2$。其余项的显式常数如下。

## 3　抽取臂估计与两个背景之差

### 3.1　整组量与选择常数

记 $D,\sigma_0$ 为已证的 $d,s/E$ 上界，以下各轮用 $\sigma_0=\min(1,D)$。在第一轮只考虑 $1\le d\le14.1$。按[十万稿](joint.md)式 (4) 之前的推导、分层稿式 (D)，可取

$$
\begin{aligned}
 Y_0&=\tfrac92\sqrt h,\qquad
 Y=Y_0+\sqrt{2(1+h)(2+D)/(1-3h)+Y_0^2},\\
 p_r&=\sqrt{[(Y+\sqrt{D\sigma_0})/\sqrt2+\sqrt{(1+h)\sigma_0}]^2+\sigma_0},\\
 d_*&=\big[q_1(1+h)/2+22p_r^2h\big]/(1-84h).
\end{aligned}
$$

这里 $P/\sqrt{d+t}\le Y$，第一轮还可用 $Y\leftarrow\min(Y,\max(3,(2+D)/\sqrt D))$，由 $(2+d)/\sqrt d$ 的两个区间端点给出。于是 $\|a_{P_+a}\psi_\sigma\|,\|a_{P_+b}\psi_\sigma\|\le p_r\sqrt E$，去掉 $B_\sigma$ 仍成立，且 $|\langle a,P_+ b\rangle|\le d_* E$。这些结论只用分层稿中的整组测试，没有改动它的计数权。检查器 basic 中重核 $q$ 的比值与差分常数。

两个背景共同用

$$
\sqrt{\gamma_i+|B_\sigma(i)|^2}\le\sqrt K c\sqrt{a_i}+\xi_i,\quad
 \|\xi\|_2\le\rho .
$$

开始取 $c=\rho=\sqrt{1+h}$，后面可用第 5 节的改进。$M_*$ 为每个测试的两背景计数均值半和的上界再跨测试相加，可取 $2(1+h)(2+D)$。实际上每侧的标记率逐口合计就是 $u_i$，故两侧所有测试的 $\mu=\sum_i\omega_i\gamma_i$ 合计至多 $4+D$，$\nu=\sum_i\omega_i b_i$ 合计至多 $(4+D)h$，又由 $\sum(\gamma_i+b_i-Ka_i)_+\le1$ 直接得 $\sum(\mu+\nu)\le4+D$。单次有 $\mu\le2+D,\ \nu\le(2+D)h$。

一侧各测试按 $j$ 编号，置 $r_i=\sqrt{1-z_i c_i}$，测试内部的 $i$ 为具体口。令

$$
A_j=\sum_i a_i\omega_i,\ B_j=\sum_i a_i\omega_i r_i,\quad
 U_j^2=\sum_i a_i\omega_i^2,\quad V_j^2=\sum_i a_i\omega_i^2r_i^2 .
$$

测试选定一组，强列行模为 $\sqrt{a_i(2-r_i^2)}$，弱列行模为 $\sqrt{a_i}r_i$。任一背景中，$\sum_i\|a_{M_i a}\psi_\sigma\|$ 及弱列对应量可分别用

$$
h_j=\sqrt{2K}c A_j+\sqrt2\rho U_j,\qquad
 l_j=\sqrt K c B_j+\rho V_j
$$

控制。细分后每个标记臂的两个振幅各带 $\sqrt{\omega_i}$，相乘得到 $\omega_i$。即使先逐臂取绝对值，这组上界仍然有效。每侧最多四次测试，两侧一共最多八次，故

$$
\sum_j(h_j+l_j)\le G(c,\rho)\sqrt E,\qquad
 G(c,\rho)=\sqrt2 c(Y+\sqrt{D\sigma_0})+8.5\rho\sqrt{\sigma_0}.
$$

这里求和含两侧，用了 $\sum B_j\le\sqrt2 s,\ \sum U_j^2\le2s,\ \sum V_j^2\le s,\ 4\sqrt2+\sqrt8<8.5$。以下 $G=G(c,\rho),\ G_1=G(1,1)$。

### 3.2　单独的 $P,PP$ 项

以下所有误差系数都已除以 $E/K$。$PP$ 用 $|\Delta^2 q|\le6/K^2$ 和两背景、两侧、两组，得 $8\cdot6 f_*p_r^2 h$。单独的 $P$ 项用 $|f|\le m$ 直接估计至多 $2q_1 d_* M_*$。还可利用 $\Delta q_-=-\Delta q_+$。

具体地，对 $B=B_\sigma$，若 $\phi,\chi$ 中该模式为空，则

$$
\left|\langle a_B^\dagger\phi|H|a_B^\dagger\chi\rangle-\langle\phi|H|\chi\rangle\right|
\le \|\chi\|\sum_l\|\Delta_l H\|_\infty\,\|a_{Q_l B}a_B^\dagger\phi\| .\tag{5}
$$

由 $H a_B^\dagger=a_B^\dagger H+\sum_l a_{Q_lB}^\dagger\Delta_l H$ 得到。这里用 $\phi=\chi=\psi,\ H=f\Delta q$。由于 $B$ 是空模式，投影 $P_+ B$ 作用湮灭时等价于正负号调整后的错误投影，范数至多 $\sqrt{d}$；故 (5) 中整组因子至多 $1+\sqrt D$。抽取臂的因子总和至多

$$
\sum_i\|a_{M_i B}\psi\|+\sum_i\|M_i B\|^2\le\sqrt{2\nu\mu}+2\nu.
$$

第一项对每臂用 $\omega_i |B(i)|\sqrt{\gamma_i}$，再用柯西不等式。减去共同背景后，整组差分至多 $6A(L)/K^2$，抽取臂差分至多 $q_1/K$。合并两种估计得到

$$
T_P=\min\{2q_1d_* M_*,\
 2q_1d_*(4+D)(\sqrt{2h}+2h)+48 d_*h(1+\sqrt D)f_*\} .\tag{6}
$$

### 3.3　混合项 $PM,MP$

逐项用 $p_r,G$ 可取 $2q_1p_r G$。更精细的估计对每次测试的每个臂 $i$ 令 $H_i=\Delta_P\Delta_i(fq)=\Delta q(n+1)\partial_i f$。两个背景的符号相反。把整组侧放在左边，必要时取复共轭，写 $\phi=a_{P_+ a}\psi,\ \chi=a_{M_i b}\psi$，或互换两列。两个向量仍都以 $B_\sigma$ 为空模式。有

$$
a_{P_+ a}\psi_\sigma=a_{B_\sigma}^\dagger\phi+\langle P_+a,B_\sigma\rangle\psi,
\quad a_{M_i b}\psi_\sigma=a_{B_\sigma}^\dagger\chi+\langle M_i b,B_\sigma\rangle\psi .
$$

先去掉左边收缩，再去掉右边收缩。对左收缩，$\sum_\sigma|\langle P_+a,B_\sigma\rangle|\le\sqrt{2s}$ 由两列正交和错误投影得到。右收缩对各臂合计至多 $2\sum_i\omega_i|b(i)|\sqrt{b_i}$。利用 $\sqrt{b_i}\le\sqrt{a_i}+\sqrt{(b_i-a_i)_+}$，按上面强弱两列的同样估计，跨两种次序、两侧全部测试的右收缩总和至多 $2\sqrt h G_1\sqrt E$。因此收缩代价至多 $q_1(\sqrt{2\sigma_0}G+2\sqrt h\,G_1p_r)$。

剩下的两项在减去共同背景后用 (5)。整组湮灭因子至多 $(1+\sqrt D)\|\phi\|$。抽取臂因子之和至多 $2\nu\|\phi\|+\sqrt{K s}\sqrt{2\nu\mu}$。这是因为可把 $a_{P_+ a}$ 换成错误投影湮灭，先作用 $a_{M_j B_\sigma}$ 后再让它作用，后一操作的范数至多 $\sqrt{K s}$。此外 $B_\sigma$ 在湮灭过的向量中仍为空，故重新加回时不增加范数。由式 (3)，$H_i$ 的整组和标记差分分别至多 $6/K^2,\ q_1/(KL)$。记 $L_{\min}$ 为所用横向截断参数中的最小值。两种估计合并，取

$$
\begin{aligned}
 T_{PM}=\min\Big\{\,2q_1 p_rG,\quad&
 q_1(\sqrt{2\sigma_0}G+2\sqrt h\,G_1 p_r)+12G h(1+\sqrt D)p_r\\
 &+\frac{2Gq_1}{L_{\min}}
 [2(2+D)hp_r+\sqrt{2\sigma_0}(2+D)]\,\Big\}.
\end{aligned}\tag{7}
$$

式 (7) 已含两种次序。消去共同背景时只对 $q$ 的差分使用互补关系。若直接把含两个信号的输入当成独立概率之和，这些式子并不成立。

## 4　主项和双标记项

### 4.1　两背景的联合估计

第 2 节单个 $M$ 的主项按 $\mu\le m_*$ 取系数下界

$$
\lambda(m_*,L)=1-16h-\frac{(\sqrt{(1+16h)m_*}+\sqrt{(4+2D)h})^2}{L} .\tag{8}
$$

这正是[两万五千稿](weighted.md)式 (2)、(3)。具体地，添加一颗空模式光子对 $q$ 期望的改变至多 $8/K$，两背景主权之和至少 $1-16h$。由 (3)，只需把 $\sum_\sigma\langle m q_\sigma(n+1)\rangle_{\psi_\sigma}$ 除以 $L$ 扣去。逐臂展开该和，把两个背景放在直和空间用三角不等式，第一项平方根至多 $\sqrt{(1+16h)\mu}$，收缩的平方根至多 $\sqrt{2\nu}$。

$MM$ 项用 $|\partial_i\partial_j f|\le1/L$，对每对臂分别作带 $q_\sigma(n+2)$ 的两背景联合柯西估计，再把臂的范数相加。两万五千稿式 (2)、(4) 可逐臂使用，故前述 $h_j,l_j$ 改成

$$
c'=c\sqrt{1+16h}+2\sqrt h,\qquad
 \rho'=\rho\sqrt{1+16h}+2\sqrt h .\tag{9}
$$

确切地说，每个臂的联合范数至多 $\sqrt{1+16h}\|a_{M_i a}\psi\|+(\sum_\sigma|\langle M_i a,B_\sigma\rangle|^2)^{1/2}$。右端第二项逐臂求和用 $\sum_i\omega_i|a(i)|\sqrt{2b_i}$，和第 3 节相同。这说明把两个实横向坐标换成复标记后，二阶差分仍允许同一组标量估计。

### 4.2　一次启动与两层抽取

第一轮仅考虑 $1\le d\le D=14.1$，不分层。用一万稿第 1.1 节的四项乘积估计，得到 $MM$ 总误差至多 $R_f s/L$，其中

$$
R_f=(c')^2[2+D+2\sqrt{2D}+1.54+\sqrt{2(4+D)}].
$$

这里 $c'=\rho'$。证明只用 $\omega_i\le u_i,\ \sum_j\omega_{ji}^2=u_i^2,\ x_X\le1+d_Y$ 及 $d\ge1$。具体地，按 $h_j l_j$ 相乘，四项分别是
$\sqrt2 K(c')^2 A_jB_j,\ \sqrt{2K}c'\rho' U_jB_j,\ \sqrt2(\rho')^2 U_jV_j,\ \sqrt{2K}c'\rho'A_j V_j$。第一项用 $2\sum_X x_X s_X\le(2+d)s$，第二项用 $\|U\|\le\sqrt{2s_X},\|B\|\le\sqrt2 s_X$，第三项用下述 $1.54$ 界，末项系数至多 $\sqrt{2[(1+d_A)^2+(1+d_B)^2]/d}\le\sqrt{2(4+D)}$。

后面各轮 $D\le1$。每侧固定低层 $r_i^2\le d_X$，高层 $r_i^2>d_X$，仍分两个组各自测试。标记的辅助均值上界分别取

$$
m_\ell=1+D+\sqrt{2D},\qquad m_h=1+\sqrt{2D}.
$$

低层用 $\omega_i\le\sqrt{2d_X}$，高层用 $K\sum a_i\omega_i\le\sqrt{2d_X}$，再用 (1)。记

$$
\begin{aligned}
 R_\ell&=2(c')^2(1+D)+2\sqrt{2D}\rho'(c'+\rho'),\qquad
 B_\ell=2c'\rho'(1+D),\\
 R_h&=2\sqrt{2D}c'(c'+\rho')+1.54(\rho')^2+2c'\rho' j(D),\\
 j(D)&=\min\left\{1,\sqrt{\frac{4(1+2D)^3}{27(1-\sqrt{2D})}}\right\}
 \quad(D<0.4),\qquad j(D)=1\quad(D\ge0.4).
\end{aligned}\tag{10}
$$

若低层承担 $s_X$ 的比例 $r^2$，两层 $MM$ 总代价至多
$(R_\ell r^2+B_\ell r)s_X/L_\ell+R_h(1-r^2)s_X/L_h$。
这是两万五千稿式 (5) 的四项展开，新系数是 $j(D)$。为便于复核，任一层错组量 $s_h'$ 的权 $a_i r_i^2/s_h'$ 下，若 $z$ 为 $r_i^2$ 的均值，则 $\|U\|^2=(2-z)s_h',\ \|V\|^2\le z(2-z)s_h'$。于是 $\sqrt2\|U\|\|V\|/s_h'\le8/(3\sqrt3)<1.54$。低层的末项使用 $\|V\|\le\sqrt{2K}s_X r$。高层的第一项使用 $\|A\|\le \sqrt{2/(K s_X)}s_h'$，第二项直接用上段的估计。零错组量时相应项为零。

下面复核高层末项的改进。设 $v=\|V\|^2/s_h'$，$z_i'=r_i^2\in(d_X,2]$。高层的 $A$ 元素总和正好是

$$
\sqrt{\frac{2}{K s_X}}s_h'\,{\mathbb E}
 \left[\sqrt{\frac{d_X}{z_i'}}\sqrt{1-z_i'/2}\right].
$$

括号中的量不超过 $1+2D-(1-\sqrt{2D})z_i'(2-z_i')$。若 $z_i'\le D$，右侧至少为一。若 $D\le z_i'\le1/2$，对凸函数 $\sqrt{D/z}+2(1-\sqrt{2D})z$ 检查两个端点。若 $z_i'\ge1/2$，第一项至多 $\sqrt{2D}$，而 $z_i'(2-z_i')\le1$。乘 $\sqrt v$ 后，对 $(1+2D-(1-\sqrt{2D})v)\sqrt v$ 用非负半轴的最大值得到 $j(D)$ 的第二个候选。直接用括号内至多一给另一个候选。

### 4.3　汇总与启动参数

纵向反号集合 $c_i t_i<0$ 用[分层稿](cubic.md)第 4 节实截断权，其余口不测试。令
$\ell=\sum_i[a_i(1-|c_i|)+b_i(1-|t_i|)]$。
背景均值上界 $\mu_0=2+D$，截断参数 $L'$，有

$$
\beta s\le\ell+(L'+1)E/K,\qquad \beta=1-2\mu_0/L'.
$$

第一轮 $\lambda_h=\lambda(2+D,L_h)$，无低层。后面各轮用式 (8) 取 $\lambda_\ell,\lambda_h$。记

$$
\begin{aligned}
 T&=(2q_2+48hp_r^2)f_*+T_P+T_{PM},\\
 A&=(2-D)\lambda_\ell-\lambda_h-R_\ell/L_\ell+R_h/L_h,\\
 D_*&=\lambda_h\beta-R_h/L_h-(B_\ell/L_\ell)^2/(4A).
\end{aligned}
$$

第一轮 $D_*=\lambda_h\beta-R_f/L_h$。其余轮次低层有 $r_i^2\le D\le1$，主系数前的 $u_i^2=r_i^2(2-r_i^2)\ge(2-D)r_i^2$，高层则用 $u_i^2\ge1-|c_i|$。先固定各层指定的主系数下界和二阶项上界，再组装 $A,D_*$。对 $Ar^2-(B_\ell/L_\ell)r$ 配方，再对两侧相加，得到

$$
s/E\le C/K,\qquad C=\frac{T+\lambda_h(L'+1)}{D_*}.\tag{11}
$$

检查器逐一检验所有分母、主系数和配方系数为正。

|当前 $d$ 上界|低层 $L_\ell$|高层 $L_h$|纵向 $L'$|$C$ 上界|下一轮 $D$|
|---:|---:|---:|---:|---:|---:|
|14.1|无|153|202|1310|1|
|1|51|41|59|600|0.2|
|0.2|12|28|34|261|0.08|
|0.08|9|22|30|228|0.0608|

第一行仅在 $d\ge1$ 反设下使用，式 (2) 给 $d<1$ 的矛盾。余行无条件启动。每一轮取得的 $D$ 也控制 $s/E$，因为 $s/E\le Ch\le Ch/(1-3Ch/2)$。

## 5　逐口信息的两次利用

### 5.1　收紧式 (11) 的背景系数

写 $H_{BA}=K\sum_i(\sqrt{b_i}-\sqrt{a_i})_+^2,\ G_A^2=K\sum_i(\sqrt{d_i}-\sqrt{a_i})^2$。两个方向分别用一万稿第 2 节的纵向权和两次实测试，截断参数改成 74，有

$$
H_{BA}\le d+75(1+d/2)h+\frac{1.25}{74}(1+H_{BA})\le d+0.04=:H.
$$

最后一步用 $d\le0.0608$。交换两侧同理。令

$$
f(v)=\min\{1,\sqrt{1+d-v}+\sqrt d,\sqrt{1+1.5d-v+\sqrt{2dH}}\}.
$$

一万稿式 (3) 给出 $G_A,G_B\le\min(f(y),f(x)+\sqrt H)$。现在加入第三项上界

$$
\rho_0=\min\left\{f(y),f(x)+\sqrt H,\
 \sqrt{1+d-x+(\sqrt H+\sqrt{d/2})^2}\right\} .\tag{12}
$$

证明第三项时，不妨设 $x=x_A$。写 $r_{iB}=d_i-b_i z_i t_i-a_i u_i\ge0$。有 $K\sum_i r_{iB}\le1+d_B-x$。故 $d_i\le\max(a_i,b_i)+a_i u_i+r_{iB}$。函数 $(\sqrt v-\sqrt c)_+^2$ 在非负轴上单调且 Lipschitz 常数为 1。对 $c=a_i$ 或 $b_i$，先去掉末项，平方量至多损失 $r_{iB}$。余下平方根差至多

$$
(\sqrt{\max(a_i,b_i)}-\sqrt c)+\sqrt{a_i}\,u_i/2 .
$$

对所有口取二范数，第一项平方和乘 $K$ 至多 $H$，第二项至多 $d_A/2$，式 (12) 得证。

按一万稿式 (4)、(5)，$\sqrt{\gamma_i/K}\le \sqrt{d_i}+h\sqrt{a_i}$，故可取 $c=1+h+\sqrt{2h},\ \rho=\rho_0+\sqrt{2h}$。由两万五千稿第 4 节相同的均值估计更新

$$
\begin{aligned}
 M_*&\leftarrow\min\{M_*,2(c\sqrt{1+D}+\rho)^2\},\\
 \mu_0&\leftarrow\min\{2+D,[c\sqrt{(D+81(1+D/2)h)/0.92}+\rho]^2\},\\
 m_h&\leftarrow\min\{m_h,[c(2D)^{1/4}+\rho]^2\}.
\end{aligned}
$$

第二式先用截断 80 得反号口总权重，$1-2(2+D)/80>0.92$，第三式使用高层的 $K\sum_i a_i\omega_i\le\sqrt{2D}$。这些量先在 (8) 及 (6) 中使用，再在 (9) 中更新 $c',\rho'$。

### 5.2　直接把偏振方向代入辅助刺激项

对每口缩写

$$
A=\sqrt{a_i(1+z_i c_i)},\quad X=\sqrt{a_i(1-z_i c_i)},\quad
 B=\sqrt{b_i(1+z_i t_i)},\quad Y=\sqrt{b_i(1-z_i t_i)}.
$$

令 $r_{iA}=d_i-a_i z_i c_i-b_i v_i\ge0$，另一侧 $r_{iB}$ 如上。置 $D_i=\sqrt{2d_i}$，有

$$
D_i^2=A^2-X^2+2BY+2r_{iA}=B^2-Y^2+2AX+2r_{iB}.
$$

本节只需下列乘积估计

$$
XD_i\le AX+\frac{X^2+Y^2}{2}+X\sqrt{2r_{iA}} .\tag{13}
$$

为证明它，注意 $B^2+Y^2=2b_i\le D_i^2$，故

$$
(\sqrt{D_i^2-Y^2}-Y)^2\le D_i^2-2BY=A^2-X^2+2r_{iA}.
$$

右端非负，记其平方根为 $U$。在二维实向量上用三角不等式，

$$
D_i-A-\sqrt{2r_{iA}}\le \|(U+Y,Y)\|_2-\|(U,X)\|_2 .
$$

若 $X\ge Y$，右端至多 $\|(U+Y,Y)\|_2-\|(U,Y)\|_2\le Y$，乘 $X$ 即可。若 $X<Y$，范数差至多 $\sqrt{Y^2+(Y-X)^2}$。由
$(X^2+Y^2)^2-4X^2[Y^2+(Y-X)^2]=(Y-X)^3(Y+3X)\ge0$ 得证。这里没有要求 $D_i\le A+Y+\sqrt{2r_{iA}}$，后者一般不成立。

令 $R_A=K\sum r_{iA}\le1+d_A-x_B,\ R_B\le1+d_B-x_A,\ R=2+d-P$。令

$$
l_{Xz}=\sqrt{2K}\|a_{P_z X_{-z}}\psi\|,\qquad
 A_0=\tfrac12\sum_{X,z}l_{Xz}^2,\quad
 C_*=\sum_X x_{X+}x_{X-},\quad T_*=\sum_X l_{X+}l_{X-}.
$$

式 (13) 右侧首项为 $a_i u_i$，并利用 $\sqrt{\gamma_i/K}\le(1+h)\sqrt{d_i}$。由三角及柯西不等式可取非负 $\eta_{Xz}$ 满足

$$
l_{Xz}\le x_{Xz}+\eta_{Xz},\qquad
 \eta_X=\sum_z\eta_{Xz}\le h x_X+(1+h)(d/2+\sqrt{2d_XR_X}) .
$$

于是

$$
\begin{aligned}
 \sqrt{(\eta_A^2+\eta_B^2)/2}&\le E_0=hp+(1+h)\left(d/2+\sqrt{d\min(R,1+d-y)}\right),\\
 x_A\eta_A+x_B\eta_B&\le F_0=2hp^2+(1+h)(Pd/2+x\sqrt{2dR}),\\
 A_0+\max(C_*,T_*)&\le p^2+\min(F_0,2pE_0)+E_0^2.
\end{aligned}\tag{14}
$$

末式分别展开四个分量的平方和与两个组内和的平方即可。

## 6　用奇偶权检验同一个干涉量

这里列出对一万稿第 3–5 节的修改。该稿式 (8) 之前的计数定义继续使用。记

$$
\begin{aligned}
 V_{Xi}&=\sum_{\mathcal F} n_i(w C_-^X+\bar w C_+^X),\\
 U_A&=[w(e_0+e_1)+\bar w(e_3+e_2)]/2,\qquad
 U_B=[w(e_0+e_2)+\bar w(e_3+e_1)]/2,\\
 b_X&=K\sum_i\big(\sum_{\mathcal F}n_iU_X-|V_{Xi}|\big),\qquad b=b_A+b_B.
\end{aligned}
$$

由效应正性 $b_X\ge0$。令 $e$ 为 $\sum_X K\sum_i|V_{Xi}-\overline{X_{i+}}X_{i-}|$ 及其两侧均方根的两倍的共同上界。两万五千稿式 (7) 给

$$
e=8ph+2\sqrt{dh}+4(1+h)\sqrt{gth},\qquad p\le(1+h)t+e/2.
$$

精确地，在最后一式中可用 $1+1/K$ 代替 $1+h$，而 $b+K\sum_{X,i}|V_{Xi}|=2(1+1/K)t$。因此多得一个下界 $b\ge b_{\min}=\max(0,2p-P-2e)$。由[奇偶扇区分解](sectors.md)式 (5)，记 $L_e$ 为所有组内错误投影对该组辅助光子数为偶的扇区的湮灭范数平方和乘 $K$，则

$$
\begin{aligned}
 &t\le d+A_0-(2-d)L_e,\quad b\le 2(1+h)t-P+e,\\
 &b+2\max(C_*,T_*)+(4-2d)L_e\\
 &\qquad\le B=x^2-x+y^2-y+2\min(F_0,2pE_0)+2E_0^2+2d+2th+e .
\end{aligned}\tag{15}
$$

每一侧各自将较大的 $x_{Xz}$ 所在组临时记为主组 $+$，必要时同时翻转两个比特和两个组。把两侧按 $x,y$ 降序排列，用权 $\lambda_X=1,\tau$，$0\le\tau\le1$。记 $Z_\tau=\sum_X\lambda_X x_{X-}$。对任意 $v=x,y$，其主组值至少为

$$
v_0=\tfrac12[v+\sqrt{\max(0,v^2-2(B-b_{\min}))}].
$$

故 $Z_\tau\le C_*\max(1/x_0,\tau/y_0)$，仅在 $x_0,y_0>0$ 时调用。

### 6.1　普通双计数

令 $q_0=1/2+dh+4h,\ \ell_0=(1+d)/\sqrt2+E_0$。固定一侧，以 $a,b'$ 表示该侧的主组和另一组信号列，另一侧的主组列为 $B'$。取 $F$ 在主组对角元为第 2 节的 $\eta_i$，另一组为零，令 $\chi=F^\dagger a,\ r=P_+ b',\ v=P_-a,\ \Lambda=\Gamma+B'B'^\dagger,\ C_X=\chi^\dagger\Gamma r$。对普通双计数

$$
J_X=\sum_{i\in+}|\sum_T n_i(N-n) C_+^X|
 \le\tfrac32(b_X+x_{X-}+e_X)+\tfrac23b+\sqrt{8gth}+\sqrt8\,th
$$

使用十万稿式 (7)，其中 $e_X=K\sum_i|V_{Xi}-\bar X_{i+}X_{i-}|$。[手算稿](identity.md)式 (12) 前的有序双计数逐口乘 $F_{ii}$ 后相加，四项分别为

$$
\operatorname{Tr}(P_-\Lambda)x_{X+}/K,\quad
 \operatorname{Tr}(F\Lambda)\langle a,P_- b'\rangle,\quad
 -\chi^\dagger\Lambda r,\quad v^\dagger\Lambda F b' .
$$

第二项模至多 $q_0 x_{X-}$，因为 $|\operatorname{Tr}(F\Lambda)|\le\operatorname{Tr}(P_+\Lambda)\le K q_0$。最后一项至多 $K\|v\|\|r\|\le d_X/2$，第三项去掉 $B'$ 后误差至多 $\sqrt{s_X}$。因此

$$
\begin{aligned}
 (1-q_0)(x+\tau y)&\le \sum_X\lambda_X|C_X|+c_\tau b+2.5Z_\tau+E_1,\\
 c_\tau&=13/6+2\tau/3,\qquad
 E_1=1.5e+2\sqrt{8gth}+2\sqrt8\,th+d/2+\sqrt{2dh}.
\end{aligned}\tag{16}
$$

这里 $1.5\sum\lambda_X b_X\le1.5b$，并把主组值换成两组总和，所以 $Z_\tau$ 的系数是 $1-q_0+1.5+q_0$。

### 6.2　奇偶双计数

沿用一万稿式 (10) 以及其中援引的两万五千稿式 (11)–(16)，所有被上界的非负误差项可乘权后再去掉权，弱组 $x_{X-}$ 项保留权。仅在把偶扇区补回时保留两侧的柯西系数 $\sqrt{1+\tau^2}$。得到

$$
\begin{aligned}
 \sum_X\lambda_X|C_X|
 &\le\frac{(q_0+\sqrt{2d})Z_\tau+T_*+E_2}{1-2dh}
 +2\sqrt{q_0(1+\tau^2)L_e},\\
 E_2&=(1+h)\sqrt{8th}+hP/2+2\sqrt d E_0
 +4\sqrt h\,d(\ell_0+\sqrt d)\\
 &\quad+\sqrt{dh}(P+\sqrt2 E_0+2d\sqrt h)
 +(1+2\ell_0\sqrt{q_0})\sqrt{2dh}+4h\ell_0^2+4d\ell_0\sqrt{q_0}.
\end{aligned}\tag{17}
$$

例如其中含 $l_{X-}$ 的误差逐侧用
$\sum\lambda_X\sqrt{2d_X}\,l_{X-}\le\sqrt{2d}Z_\tau+2\sqrt d E_0$。式 (17) 对 $\eta$ 的要求只是 (14) 第一式以及逐组 $l_{Xz}\le x_{Xz}+\eta_{Xz}$。

把式 (16)、(17) 合并。因 $d\le0.0608$，$Z_\tau$ 总系数不超过 $3.01+\sqrt{2d}$，$T_*$ 系数不超过 $1.001$。取

$$
\kappa=\max\left(c_\tau,\tfrac12[(3.01+\sqrt{2d})\max(1/x_0,\tau/y_0)+1.001]\right).
$$

先从 $b$ 中扣掉 $b_{\min}$，用 (15)，对 $\sqrt{L_e}$ 配方，得必要条件

$$
\boxed{
 (1-q_0)(x+\tau y)\le
 \kappa(B-b_{\min})+c_\tau b_{\min}
 +\frac{(1+\tau^2)q_0}{\kappa(4-2d)}+E_1+\frac{E_2}{1-2dh}.
}\tag{18}
$$

当使用区间估计时，先取统一的 $\kappa$ 上界再做配方，分母、分子中的 $\kappa$ 用同一值。

## 7　区间证书

以式 (2) 的 $C=228,D=0.0608$ 开始。在 $[0,1.12]^2$ 上验证，不把网络参数离散化。对于矩形 $[x_l,x_h]\times[y_l,y_h]$，只看 $x\ge y$ 的部分，用上端点给 $p_{\rm hi},P_{\rm hi}$，下端点给 $p_{\rm lo},P_{\rm lo}$。每一步都可以放宽成整个矩形上的不等式。

1. 若违反 $x\le1+D$ 或 $P\le2+D$，直接排除。令 $\rho_0$ 为式 (12) 取 $x_l,y_l,D$ 后向上舍入到 $1/500$ 的值，$D$ 向上舍入到 $1/5000$，用下表第一个适用的截断参数重新计算 (11)，$C$ 向上舍入到 0.01。只在 $C$ 下降时更新 $C,D$，并将 (2) 给出的 $D$ 向上舍入至 $10^{-5}$，至多八轮。此时始终有 $s/E\le D$。
2. 用 (14)、(15) 更新 $t_{\rm hi}\leftarrow\min\{t_{\rm hi}, D+(p_{\rm hi}+E_0)^2\}$，初值为 $1+D/2$。随之取 $D\leftarrow\min(D,\alpha t_{\rm hi})$，保留 (2) 的 $\alpha$，上舍入到 $10^{-5}$。共做三轮，不再把这个更小的 $D$ 当作 $s/E$ 的上界。
3. 初取 $e\le0.09$，用 $g\le(2+D-P_{\rm lo}+e)/2+t_{\rm hi} h$ 再代回第 6 节的误差式，重复两次。由 $t>0,\ d\le\alpha t$，有

$$
\frac p{\sqrt t}\ge\zeta=
 \frac{\sqrt{1-\alpha}-(1+h)[\sqrt{\alpha D}/2+
 \min(\sqrt{\alpha(1+D-y_l)},\sqrt\alpha\,\rho_0+\sqrt{\alpha D})]}{1+h}.
$$

第一个候选由 (14) 得。第二个候选可用一万稿式 (6) 的 $hp+(1+h)d/\sqrt2+\sqrt d\,\rho_0$ 得到，这里对第二项适当放宽。由 $p\le(1+h)t+e/2$，进一步有

$$
p\ge\frac{\zeta}{1+h}\big[(1-4h)\zeta-\sqrt{\alpha h}-2(1+h)\sqrt{g h}\big].
$$

与 $p_{\rm hi}$ 比较。
4. 式 (15) 中 $x^2-x,y^2-y$ 分别取端点最大值。其余正项向上放宽，$b_{\min}$ 用 $2p_{\rm lo}-P_{\rm hi}-2e$ 与零中较大者。若预算不足则排除。否则先用 $\tau=1$ 检查 (18)，再依次试 $0.9,0.8,\ldots,0$。因必要条件必须对全部权重成立，其中一个矛盾已足够。仍不能排除时把父矩形均分为四个闭矩形继续，深度 13 尚未排除即报错。

| $\rho_0$ 上限 | $L_\ell$ | $L_h$ | $L'$ |
|---:|---:|---:|---:|
|0.30|5|8|7|
|0.41|6|11|10|
|0.51|6|13|13|
|0.62|6|15|16|
|0.71|7|17|19|
|0.81|7|18|22|
|0.90|8|20|25|
|1|8|22|30|

以 python -B verify_large.py --csv 复算。所有根号都用有理数上下包围，间隔 $10^{-12}$，用整数平方比较确认。检查器不读取前轮结果或任何数值优化数据。最终 412 个闭矩形中 59 个违反基础范围、113 个违反 $p$ 下界、174 个在两侧等权时违反式 (18)、66 个在不等权时违反式 (18)。最深层为 8，面积和 $784/625=1.12^2$。详见[完整矩形](boxes.csv)。

不存在满足反设 $E>0$ 的点。于是精确分组成立，$S=0,\ D_g=1,\ Q=1/K$。前一偶数辅助构造外加一颗独立旁路光子达到等号。这里的有理程序只证明了给定解析估计可以闭合，光学模型和算符恒等式仍需独立审阅。
