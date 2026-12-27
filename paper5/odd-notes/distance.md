# 逐口振幅距离及奇偶加权必要条件

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

沿用两万五千稿的全部符号，另令 $h=1/10000$，因此 $1/K\le h$。假定失败率 $Q\le1/K$ 且 $E=s+S>0$。这里 $s_X$ 是一侧信号两列的错组模方，$s=s_A+s_B$，$S=KQ-D_g\ge0$，$D_g$ 是 $++$ 与 $--$ 输入对 $\lfloor n/2\rfloor$ 的期望差。置

$$
\begin{aligned}
d_X&=Ks_X,\quad d=Ks,\quad t=KS,\qquad g=1-t+d/2,\\
x_{Xz}&=K\sum_{i\in z}|X_{i+}X_{i-}|,\qquad x_X=x_{X+}+x_{X-},\\
x&=\max(x_A,x_B),\quad y=\min(x_A,x_B),\quad P=x+y,\quad
p=\sqrt{(x^2+y^2)/2}.
\end{aligned}
$$

本稿把 $P$ 用作标量，投影一律写作 $P_z$。有 $d\le16.2,\ t\le1+d/2,\ x_X\le1+d_Y$，其中 $Y$ 为另一侧。第一式由[同阶稿](axis.md)式 (5) 平方比较得出。若已证 $s/E\le C/K$，且 $3Ch<2$，就有

$$
d\le\alpha t,\qquad \alpha=\frac{Ch}{1-Ch},\qquad
d\le\frac{Ch}{1-3Ch/2}.
\tag{1}
$$

### 1.1　单层测试的四项估计

仅在这里反设 $1\le d\le D=16.2$。使用两万五千稿式 (2)–(4) 对两个背景联合估计，暂时去掉高低分层。此时每侧有 8 个测试。取 $c=\rho=\sqrt{1+h},\ c'=c\sqrt{1+16h}+2\sqrt h=\rho'$。两侧 $MM$ 项的合计模至多 $R_f s/L$，其中

$$
R_f=(c')^2\left[2+D+2\sqrt{2D}+1.54+\sqrt{2(4+D)}\right].
$$

原因是[分层稿](cubic.md)四个数组的 $A B$ 项使用
$\sum_X 2x_Xs_X\le(2+d)s$，其中 $4d_A d_B\le d^2$。
另外 $U B,\ U V$ 两项按十万稿第 2 节处理。最后的 $A V$ 项对两侧合计，扣除 $(c')^2 s$ 后，系数至多

$$
\sqrt{2\big[(1+d_A)^2+(1+d_B)^2\big]/d}
\le\sqrt{2(2/d+2+d)}\le\sqrt{2(4+D)}.
$$

## 2　新的逐口振幅距离估计

对一侧 $A$，第 $i$ 口两条信号行的模方各为 $2a_i,2b_i$，纵向坐标分别为 $c_i,t_i$，另一侧横向长度为 $v_i=\sqrt{1-t_i^2}$。记 $d_i$ 为该口的平均失败计数，$\gamma_i$ 为辅助的该口平均计数。给定 $d\le D\le0.0355$，定义

$$
H_{BA}=K\sum_i(\sqrt{b_i}-\sqrt{a_i})_+^2,\qquad
G_A=\left[K\sum_i(\sqrt{d_i}-\sqrt{a_i})^2\right]^{1/2}.
$$

同样定义 $H_{AB},G_B$。有

$$
H_{BA},H_{AB}\le D+0.024=:H_0 .
\tag{2}
$$

取

$$
\omega_i=\frac{(\sqrt{b_i}-\sqrt{a_i})_+}{\sqrt{b_i}+\sqrt{a_i}}
$$

并在分母为零时取 0。第一阶计数界给 $K\sum_i(b_i-a_i)_+\le1$。因此

$$
K\sum_i\omega_i a_i\le\tfrac14,\quad
K\sum_i\omega_i(a_i+b_i)
=\frac K2\sum_{b_i>a_i}(b_i-a_i)(1+\omega_i^2)
\le\frac{1+H_{BA}}2.
$$

权支撑上 $\gamma_i+a_i\le\gamma_i+b_i$，故两个纵向测试背景均值都不超过 $1.25$，这里使用 $\sum(\gamma_i+b_i-Ka_i)_+\le1$。按 $a_i c_i-b_i t_i$ 的正负分作两个测试，在每口用真空分束器以概率 $\omega_i$ 细分，再按分层稿第 4 节相减，取 $L'=115$。该纵向估计只用两个测试的条件计数均值与同一记录上两个截断权之差，允许非整数抽取率。由
$K\sum\omega_i|a_i c_i-b_i t_i|\ge H_{BA}-d$，得

$$
H_{BA}\le D+116(1+D/2)h+\frac{1.25}{115}(1+H_{BA}).
$$

移项得式 (2)，交换两侧同理。

### 2.1　以横向总振幅限制 $G_A,G_B$

设

$$
f_D(v)=\min\{1,\ \sqrt{1+D-v}+\sqrt D,\ 
\sqrt{1+1.5D-v+\sqrt{2DH_0}}\}.
$$

则

$$
G_A,G_B\le G_0=\min\{f_D(y),\ f_D(x)+\sqrt{H_0}\}.
\tag{3}
$$

先证明 $G_A\le f_D(x_B)$。由 $d_i\ge a_i,\ \sum(d_i-a_i)\le1/K$ 得 $G_A\le1$。置 $r_i=d_i-a_i|c_i|-b_i v_i\ge0$，有 $K\sum r_i\le1+D-x_B$。按[百万稿](slack.md)式 (4) 的平方根差估计，直接取 $d_i$ 本身，得

$$
\sqrt{d_i}-\sqrt{a_i}\le\sqrt{r_i}+\sqrt{b_i(1-|t_i|)}.
$$

得到 $f_D$ 中的第二项。对第三项，函数 $(\sqrt v-\sqrt{a_i})_+^2$ 在 $v\ge0$ 单调且 Lipschitz 常数为 1。先从 $d_i\le a_i+r_i+b_i v_i$ 去掉 $r_i$，再把 $b_i v_i$ 换为 $\sqrt{a_i b_i}\,v_i$，增量至多
$(\sqrt{b_i}-\sqrt{a_i})_+\sqrt{b_i}v_i$。
剩余平方根之差的平方至多 $b_i v_i^2/4$，这由有理化分母得到，$a_i=0$ 时左边直接为零。求和并利用 $\sum b_i v_i^2\le2s_B$ 得到第三项。交换两侧后有 $G_B\le f_D(x_A)$。由 $d_i\ge\max(a_i,b_i)$，$G_A\le G_B+\sqrt{H_{BA}}$，同理反向也成立。因 $f_D$ 单调下降，式 (3) 得证。

### 2.2　对两类抽取臂的应用

按[压缩稿](density.md)式 (3)，$\gamma_i\le Kd_i+2a_i$。因 $d_i\ge a_i$，

$$
\sqrt{\gamma_i/K}\le\sqrt{d_i}+h\sqrt{a_i}.
\tag{4}
$$

故两万五千稿的共用背景误差可取

$$
c=1+h+\sqrt{2h},\qquad \rho=G_0+\sqrt{2h}.
\tag{5}
$$

## 3　共享一体密度误差

设 $L_{Xz}=\langle P_zX_{-z},\Gamma P_z X_{-z}\rangle,\ l_{Xz}=\sqrt{2K L_{Xz}}$。由式 (4) 乘以 $K\sqrt{2a_i(1-z_i c_i)}$ 后逐组求和，存在非负 $\eta_{Xz}$ 使

$$
l_{Xz}\le x_{Xz}+\eta_{Xz},\qquad
\sum_z\eta_{Xz}\le h x_X+(1+h)d_X+\sqrt{2d_X}\,G_X .
$$

用二维三角不等式得

$$
\frac1{\sqrt2}\left[\sum_X\left(\sum_z\eta_{Xz}\right)^2\right]^{1/2}
\le E_0=hp+(1+h)d/\sqrt2+\sqrt d\,G_0.
\tag{6}
$$

这里 $E_0$ 可直接用对应的上界替换。记

$$
A_0=K L_\Gamma=\tfrac12\sum_{X,z} l_{Xz}^2,\quad
C_*=\sum_X x_{X+}x_{X-},\quad T_*=\sum_X l_{X+}l_{X-}.
$$

由式 (6) 分别对四个分量及两侧的组内和展开平方，

$$
A_0+C_*\le(p+E_0)^2,\qquad A_0+T_*\le(p+E_0)^2 .
\tag{7}
$$

第一式在原来的 $\sum x_{Xz}^2/2=p^2-C_*$ 上加至多 $2pE_0+E_0^2$。第二式直接使用 $A_0+T_*=\sum_X(l_{X+}+l_{X-})^2/2$。

按两万五千稿第 5 节记 $L_e$ 为每个错组投影在本组偶数辅助扇区的二次型之和乘 $K$，$b\ge0$ 为归一化计数余量。设 $e_0$ 是该稿式 (7) 的 $2e_{\rm rms}$ 上界，故也控制该稿的 $e$。由[奇偶分解稿](sectors.md)式 (5)，

$$
\begin{aligned}
t&\le d+A_0-(2-d)L_e,\qquad b\le2(1+h)t-P+e_0,\\
b+2\max(C_*,T_*)+(4-2d)L_e
&\le B=x^2-x+y^2-y+4pE_0+2E_0^2+2d+2th+e_0 .
\end{aligned}
\tag{8}
$$

这一式把此前分开估计的两个乘积放到了同一上界之下。

## 4　奇偶加权计数的必要条件

两侧分别以较大的 $x_{Xz}$ 所在组为主组，当前主组重新命名为 $+$，记 $Z_0=\sum_X x_{X-}$。设 $B\ge0$。由 $C_*\le B/2$ 得

$$
x_{X+}\ge y_0=\tfrac12\left(y+\sqrt{\max(0,y^2-2B)}\right).
$$

若 $y_0=0$ 则暂不使用下方判据。其余各量记作

$$
q_0=\tfrac12+dh+4h,\quad l_0=(1+d)/\sqrt2+E_0,\quad
\kappa=\max\left\{\frac{17}6,\
\frac12\left(\frac{3.51+\sqrt{2d}}{y_0}+1.001\right)\right\}.
$$

采用两万五千稿第 5、6 节同样的相干重叠 $C_X$。将第 5 节普通双计数的弱组横向振幅保留到最后，直接得到

$$
(1-q_0)P
\le\sum_X|C_X|+\frac{17}6 b+
(1-q_0+5/2)Z_0+E_1 ,
\quad E_1=\tfrac32 e_0+2\sqrt{8gth}+2\sqrt8\,th+d+\sqrt{2dh}.
\tag{9}
$$

对第 6 节奇偶加权的反向上界，保留 $T_*$，有

$$
\begin{aligned}
\sum_X|C_X|
&\le\frac{(q_0+\sqrt{2d})Z_0+T_*+E_2}{1-2dh}
+2\sqrt{2q_0L_e},\\
E_2&=(1+h)\sqrt{8th}+hP/2+2\sqrt d E_0
+4\sqrt h\,d(l_0+\sqrt d)\\
&\quad+\sqrt{dh}\left(P+\sqrt2 E_0+2d\sqrt h\right)\\
&\quad+(1+2l_0\sqrt{q_0})\sqrt{2dh}+4h l_0^2+4d l_0\sqrt{q_0}.
\end{aligned}
\tag{10}
$$

为核对该式，设当前主组的错误模式为 $r_X$，弱组错误模式为 $w_X$，背景 $\Psi$ 由辅助加另一侧的主组信号组成。两万五千稿式 (12) 中 $HZ$ 项移项后的上界为

$$
2K\|a_{r_X}\Psi\|\,\|a_{w_X}\Psi\|
\le 2(l_{X+}/\sqrt2+\sqrt{d_X})(l_{X-}/\sqrt2+\sqrt h\,d).
$$

两侧相加，第一项给 $T_*$，第二类项
$\sum\sqrt{2d_X}l_{X-}\le\sqrt{2d}Z_0+2\sqrt d E_0$，其余项合计至多 $4\sqrt h\,d(l_0+\sqrt d)$。式 (12) 含 $a_{F r_X}$ 的末项使用 $\sum l_{X-}/\sqrt2\le P+\sqrt2 E_0$，得到 $E_2$ 第二行以后的平方根项。式 (14) 消去另一侧信号时，$l_{Xz}/\sqrt2\le l_0$，产生最后三个误差。其余按照该稿式 (11)–(16) 保持不变。
