# 互补权、两层估计与奇偶读出

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

简记 $N=K+1,\ Q=P_{\rm fail},\ \delta=NQ-1,\ 0\le\delta\le1/K$，其中反设 $Q\le1/K$。取共同 Pauli 轴，按两侧信号行纵向强度之和的符号选择组标。信号列为 $A_\pm,B_\pm$，$\Gamma$ 是辅助一体密度。对一侧 $X=A,B$，$s_X$ 是两列落在错误组的模方和。记

$$
\begin{aligned}
s&=s_A+s_B,\quad S=KQ-D_g,\quad E=s+S,\quad d=Ks,\quad t=KS,\quad g=1-t+d/2,\\
x_{Xz}&=K\sum_{i\in z}|X_{i+}X_{i-}|,\quad x_X=x_{X+}+x_{X-},\quad p^2=(x_A^2+x_B^2)/2,\\
R&=2-x_A-x_B+d,\quad C_*=\sum_X x_{X+}x_{X-}.
\end{aligned}
$$

这里 $D_g$ 是 $++$ 与 $--$ 对 $\lfloor n/2\rfloor$ 的期望差，$n$ 为正组计数。假设 $E>0$。起点仍是 $d\le20,\ x_X\le1+d,\ g\ge0$。如有 $s/E\le C/K$ 且 $3Ch<2$，便有

$$
d\le \frac{Ch}{1-3Ch/2}.
\tag{1}
$$

## 2　合并两个背景的计数权

用分层稿的 16 个测试。试 $A$ 时，背景为 $\psi_\sigma=a_{B_\sigma}^\dagger\psi$，其中 $\psi$ 是辅助态。设抽取臂投影为 $M\le P$，$m$ 是抽取臂计数，仅本节和第 3 节如此使用 $m$。三次权 $q$ 同分层稿，$q_-=q,\ q_+=1-q$。对任意向量 $v$，有

$$
\begin{split}
&\left(\sum_\sigma\langle a_v\psi_\sigma|q_\sigma(n+2)|a_v\psi_\sigma\rangle\right)^{1/2}\\
&\qquad\le \sqrt{1+16h}\,\|a_v\psi\|
+\left(\sum_\sigma|\langle v,B_\sigma\rangle|^2\right)^{1/2}.
\end{split}\tag{2}
$$

证明时展开 $a_v\psi_\sigma=a_{B_\sigma}^\dagger a_v\psi+\langle v,B_\sigma\rangle\psi$，在两个背景的直和上取三角不等式。$B_\sigma$ 仍是 $a_v\psi$ 的空模式。按初稿第 3.3 节，添加它使 $q_\sigma(n+2)$ 的期望变化至多 $8h\|a_v\psi\|^2$。两背景的权之和是 1，故式 (2) 成立。$a_v\psi_\sigma$ 只有 $K-1$ 颗光子，位移 2 后的自变量最大为 $N$。

设 $a_i,b_i$ 是两侧行模方的一半，$\gamma_i=\Gamma_{ii}$。每个测试的抽取率 $\omega_i$ 均满足 $0\le\omega_i\le u_i$，其中 $u_i$ 为 $A$ 侧横向 Bloch 长度。令 $m_*$ 为 $\sum_i\omega_i\gamma_i$ 的上界。对第一阶抽取差分的主系数，由 $1-\Delta f(m)\le m/L$，需控制

$$
\sum_\sigma\langle m\,q_\sigma(n+1)\rangle_{\psi_\sigma}.
$$

将 $m$ 拆成抽取臂中每个单口的湮灭模方，权变成 $q_\sigma(n+2)$。对此组向量一起用式 (2)，用 $\sum_i\omega_i b_i\le W_A+\delta\le(2+D)h$，得到主系数下界

$$
\lambda(m_*,L)=1-16h-\frac{\left(\sqrt{(1+16h)m_*}+\sqrt{(4+2D)h}\right)^2}{L}.
\tag{3}
$$

在 $MM$ 二阶差分中，两个背景同样带 $q_\sigma(n+2)$。用 $|\Delta^2 f|\le1/L$，对两背景一起作加权柯西估计，上界为式 (2) 左端在 $v=MA_+,MA_-$ 的两个值的乘积除以 $L$。设
$\sqrt{\gamma_i+|B_{i\pm}|^2}\le\sqrt K\,c\sqrt{a_i}+\xi_i,\ \|\xi\|_2\le\rho$
如十万稿式 (2)。对任意完整信号列 $x$，

$$
\left(\sum_\sigma|\langle Mx,B_\sigma\rangle|^2\right)^{1/2}
\le\sum_i\omega_i |x(i)|\sqrt{2b_i}
\le\sqrt2\sum_i\omega_i|x(i)|\sqrt{a_i}
+\sqrt{2h}\left(\sum_i\omega_i^2|x(i)|^2\right)^{1/2}.
$$

所以分层稿的两个抽取臂上界仍然有效，换用

$$
c'=c\sqrt{1+16h}+2\sqrt h,\qquad
\rho'=\rho\sqrt{1+16h}+2\sqrt h .
\tag{4}
$$

与先分别放大两背景相比，$MM$ 项前面的系数从 2 降为 1。单独估算其他差分时仍可用较大的 $c',\rho'$。

## 3　高低两层分别选取截断

按分层稿在每侧以 $x_i=\sqrt{1-z_i c_i}$ 划分低组 $x_i\le\sqrt{K s_X}$ 和高组，$c_i$ 是该侧纵向坐标。取不同的整数 $L_\ell,L_h$，$L'$ 仍用于反号口。设低组承担的错组权比例为 $r_X^2\in[0,1]$，此处的 $r_X$ 只在本节使用。若 $s_X=0$，略过此侧。两层对应的 $MM$ 损失分别至多

$$
\begin{aligned}
&[R_\ell r_X^2+2c'\rho'(1+D)r_X]s_X/L_\ell,\qquad
R_h(1-r_X^2)s_X/L_h,\\
R_\ell&=2(c')^2(1+D)+2\sqrt{2D}\,\rho'(c'+\rho'),\\
R_h&=2\sqrt{2D}\,c'(c'+\rho')+1.54(\rho')^2+2c'\rho'.
\end{aligned}\tag{5}
$$

按十万稿第 2.2 节的四种数组核对，低组对 $A B,\ U B,\ U V$ 三项的界依次为 $2(c')^2(1+D),\ 2\sqrt{2D} c'\rho',\ 2\sqrt{2D}(\rho')^2$ 乘低组错组权。最后一项使用 $\|V_\ell\|\le\sqrt{2D}\sqrt{s_{X,\ell}}$。低组 $A V$ 给出上面的线性 $r_X$ 项。高组中 $\|A_h\|\le\sqrt{2s_X/K}(1-r_X^2)$，四项的系数依次为 $2\sqrt{2D}(c')^2,\ 2\sqrt{2D}c'\rho',\ 1.54(\rho')^2,\ 2c'\rho'$。

初始两层均可取 $m_\ell=m_h=1+D+\sqrt{2D}$。因为 $\gamma_i\le K a_i+(\gamma_i+b_i-Ka_i)_+$，余量和至多 1。低组中每个 $\omega_i\le\sqrt{2D}$，高组中 $K\sum_i a_i\omega_i\le\sqrt{2D}$。令

$$
\lambda_\ell=\lambda(m_\ell,L_\ell),\qquad
\lambda_h=\lambda(m_h,L_h),\qquad
\beta=1-2\mu_0/L'.
$$

其中 $\mu_0$ 是纵向反号口均值上界。记 $\ell_X=\sum_i a_i(1-|c_i|)$，另一侧换成自己的行权与坐标。低组中 $x_i^2\le D<1$，所以 $\ell_{X,\ell}=r_X^2s_X$，该组横向平方主项 $\sum a_i u_i^2\ge(2-D)r_X^2s_X$。高组的同一主项至少为 $\ell_X-r_X^2s_X$。扣掉式 (5)，合计至少为

$$
\lambda_h\ell_X+\left[A r_X^2-B r_X-\frac{R_h}{L_h}\right]s_X,
\quad A=(2-D)\lambda_\ell-\lambda_h-R_\ell/L_\ell+R_h/L_h,\quad
B=2c'\rho'(1+D)/L_\ell .
$$

当 $A>0$ 时，对前两项配方。再用十万稿的纵向估计 $\beta s\le\ell_A+\ell_B+(L'+1)E/K$。用十万稿式 (4) 的 $Y,p_r,d_*,G$，其中 $\sigma=D$，仅 $G$ 换为较大的 $c',\rho'$。记 $M_*$ 为 32 个背景均值共同上界的和。其余误差按两层分别计入，得到

$$
\begin{aligned}
f_*&=(L_\ell+L_h+2)/2,\\
T_f&=2\sqrt2 f_*\cdot2.123+2\cdot1.501d_*M_*
+32\cdot6 f_*p_r^2 h+2\cdot1.501p_rG,\\
\frac{s}{E}&\le\frac CK,\qquad
C=\frac{T_f+\lambda_h(L'+1)}
{\lambda_h\beta-R_h/L_h-B^2/(4A)} .
\end{aligned}\tag{6}
$$

## 4　逐轮收紧计数与角度

按百万稿记 $e_X=K\sum_i|V_{Xi}-\overline{X_{i+}}X_{i-}|$，$e=e_A+e_B$。设 $e_{\rm rms}=\sqrt{(e_A^2+e_B^2)/2}$。按该稿式 (3) 前的分支展开，先分别对每侧作估计，再取均方根，则

$$
p\le(1+h)t+e_{\rm rms},\qquad
e/2\le e_{\rm rms}\le4ph+\sqrt{dh}+2(1+h)\sqrt{gth}.
\tag{7}
$$

最后一项用两个互补权。若 $e_0,e_1,e_2,e_3$ 为一条失败记录的乘积基对角元，次序为 $--,+-,-+,++$，记 $\varepsilon=\mathbf1_{n\ {\rm odd}}$。每侧在柯西不等式中的公共因子平方为 $\sum[\varepsilon e_0+(1-\varepsilon)e_3]\le2g/K$。另一个因子分别来自 $\varepsilon e_1+(1-\varepsilon)e_2$ 和相反分配，两侧之和至多 $4t/K^2$。故两个误差共用这一份权。

## 5　普通双计数迫使相干重叠大

以下用 $D=0.0065,\ r=0.2,\ v=0.01$，故 $\eta_0\le0.067$。令 $b=K B_*$ 为百万稿非负余量。写

$$
L_e=K\sum_z L_{z,e}
$$

为奇偶分解稿中所有偶数扇区错误投影二次型之和乘 $K$。奇偶分解稿式 (5) 给

$$
t\le d+K L_\Gamma-(2-d)L_e .
$$

所以十万稿式 (6) 的配方可保留额外一项。取 $a_0=2+2D+0.067$，有

$$
b+2C_*+(4-2D)L_e\le
3D+(1+h/2)D^2+a_0(2.415D+3h)
+\frac{a_0^2D}{2(1-r)}+2t_0h+v
<0.081=:B_0 .
\tag{9}
$$

上式保留了原先较宽松的 $D^2h/2$，删掉它也成立。

每侧把横向重叠较大的一组临时记为 $+$。如需交换标号，必须同时交换两比特和两组，再对另一侧重新选择。在下列历史算例中，$x_X\ge0.8,\ x_{X+}x_{X-}\le0.0405$ 给出

$$
x_{X+}>0.74,\qquad \mathsf X_-=\sum_X x_{X-}<0.055,\quad \mathsf X_+=\sum_X x_{X+}>1.74 .
$$

以下固定一侧，信号列记为 $a=X_+,b'=X_-$，其余一侧的同组列记为 $B$。主组投影记为 $P$，$R_0=I-P$，令

$$
r_X=P b',\quad w_X=R_0 a,\quad y=R_0B,\quad
F_{ii}=\frac{\overline{\overline{a(i)}b'(i)}}{|\overline{a(i)}b'(i)|}\quad(i\in+),\qquad
\chi=F^\dagger a .
$$

乘积为零时相位任选，负组取零。这里 $\chi$ **不再次归一化**。令 $C_X=\langle\chi,\Gamma r_X\rangle$。初稿第 5 节有序双计数中，相位乘积求和后直接出现的就是这个未归一化的 $C_X$。按十万稿式 (7) 与手算稿普通双计数恒等式，

$$
\begin{aligned}
\sum_X |C_X|
&\ge(1/2-Dh-4h)\mathsf X_+-\frac{17}6 B_0-\frac32 v
-2\sqrt{8g_0t_0h}-2\sqrt8\,t_0h-D-\sqrt{2Dh}\\
&>0.60 .
\end{aligned}\tag{10}
$$

这里用 $(5/2)x_{X-}\le(17/3)x_{X+}x_{X-}$，因 $x_{X+}>0.74$ 而成立。

## 6　奇偶加权计数却迫使同一重叠小

### 6.1　加权矩阵元及直接展开

设 $\psi$ 为纯化辅助，$\Psi=a_B^\dagger\psi$。简写 $r_1=r_X,\ w_1=w_X$，$H=\sum_i F_{ii} n_i,\ Z=(-1)^n$。定义

$$
\mathcal D_X=\langle a_{r_1}\Psi|Z|a_\chi\Psi\rangle,\quad
\mathcal C_X=\langle a_{r_1}\psi|Z|a_\chi\psi\rangle .
$$

完整输入 $a^\dagger_a\Psi,a^\dagger_{b'}\Psi$ 之间的矩阵元

$$
U_X=\langle a_a^\dagger\Psi|HZ|a_{b'}^\dagger\Psi\rangle
=\sum_T H(T)Z(T)(E_T)_{++,-+}
$$

只能由失败记录贡献，因一个信号比特被翻转。交换两侧时按相应的基次序取矩阵元。由 $|H(T)|\le N,\ \sum e_3\le2Q,\ \sum e_2\le4t/K^2$ 可得

$$
|U_X|\le (1+h)\sqrt{8t h}.
\tag{11}
$$

令 $J=I-2P$。将 $Z a_{b'}^\dagger=a_{Jb'}^\dagger Z$，用 $H a_v^\dagger=a_v^\dagger H+a_{Fv}^\dagger$ 和 $a_a H=H a_a+a_{F^\dagger a}$，并用 $a_a\Psi=a_{b'}\Psi=0$。由于 $Jb'=b'-2r_1,\ Ja=-a+2w_1,\ FJ=-F$，逐项得到

$$
\begin{aligned}
U_X={}&-2\langle a,r_1\rangle\langle H Z\rangle_\Psi
-\langle a,Fb'\rangle\langle Z\rangle_\Psi\\
&-4\langle a_{r_1}\Psi|HZ|a_{w_1}\Psi\rangle
+2\mathcal D_X-2\langle a_{F r_1}\Psi|Z|a_{w_1}\Psi\rangle .
\end{aligned}\tag{12}
$$

### 6.2　估计上述等式的非主项

置 $q_0=1/2+Dh+4h,\ \ell=(1+D+0.067)/\sqrt2$。由初稿组迹估计和百万稿式 (5)，

$$
\langle n\rangle_\Psi\le K q_0,\quad
\|a_\chi\psi\|\le\sqrt{K q_0},\quad
\|a_{r_1}\psi\|,\|a_y\psi\|\le\ell/\sqrt K.
$$

由于 $\Psi$ 加了同组信号 $B$，有

$$
\sqrt K\|a_{r_1}\Psi\|\le\sqrt{\ell^2+D},\qquad
\sqrt K\|a_{w_1}\Psi\|\le(x_{X-}+\eta_{X-})/\sqrt2+\sqrt h\,D .
$$

后一式使用 $|\langle w_1,B\rangle|\le\sqrt{s_X s_Y}$，$Y$ 为另一侧。所有 $\eta_{Xz}$ 加起来至多 $0.067$。另有

$$
|\langle a,r_1\rangle|\le x_{X-}/K,\quad
|\langle a,Fb'\rangle|\le x_{X+}/K,\quad
\|a_{F r_1}\Psi\|\le\sqrt{K s_X}.
$$

第一式由两列正交，在相反组求重叠得到。将式 (12) 移项除以 2，再对两侧求和，设 $W_0=(0.055+0.067)/\sqrt2+2\sqrt h D$，则

$$
\begin{aligned}
\sum_X|\mathcal D_X|\le U_0
&=(1+h)\sqrt{8t_0h}+0.055 q_0+h(2+D)/2\\
&\quad+(2\sqrt{\ell^2+D}+\sqrt{hD}) W_0<0.178 .
\end{aligned}\tag{13}
$$

### 6.3　消去背景中的另一条信号列

写 $\varphi=a_{r_1}\psi,\ \omega=a_\chi\psi,\ c_0=\langle r_1,B\rangle,\ d_0=\langle\chi,B\rangle$。用
$a_{r_1}\Psi=c_0\psi+a_B^\dagger\varphi,\ a_\chi\Psi=d_0\psi+a_B^\dagger\omega$，
以及 $JB=-B+2y$。$B$ 在 $\psi,\varphi,\omega$ 中均为空。将两侧产生、湮灭算符交换得到

$$
\begin{aligned}
\mathcal D_X={}&\overline{c_0}d_0\langle Z\rangle_\psi
+2\overline{c_0}\langle a_y\psi|Z|\omega\rangle
+2d_0\langle\varphi|Z|a_y\psi\rangle\\
&+(-1+2\|y\|^2)\mathcal C_X
+4\langle a_y\varphi|Z|a_y\omega\rangle .
\end{aligned}\tag{14}
$$

由 $|c_0|\le\sqrt{s_X},\ |d_0|\le1,\ \|y\|^2\le s_Y$，末项模至多 $4K s_Y\ell\sqrt{q_0}$。于是

$$
\sum_X|\mathcal C_X|
\le\frac{U_0+(1+2\ell\sqrt{q_0})\sqrt{2Dh}
+4h\ell^2+4D\ell\sqrt{q_0}}{1-2Dh}.
\tag{15}
$$

### 6.4　恢复普通重叠

由 $C_X=\langle a_{r_1}\psi|a_\chi\psi\rangle$ 与 $r_1$ 完全在主组内，记 $\psi_e$ 为主组辅助光子数为偶的未归一化分量，则

$$
C_X-\mathcal C_X=2\langle a_{r_1}\psi_e|a_\chi\psi\rangle .
$$

两侧分别按自己的主组选偶扇区。这两项均在式 (9) 的 $L_e$ 求和内。再用柯西不等式得到

$$
\sum_X |C_X|
\le\frac{U_0+(1+2\ell\sqrt{q_0})\sqrt{2Dh}+4h\ell^2+4D\ell\sqrt{q_0}}{1-2Dh}
+2\sqrt{\frac{2q_0 B_0}{4-2D}}
<0.48 .
\tag{16}
$$
