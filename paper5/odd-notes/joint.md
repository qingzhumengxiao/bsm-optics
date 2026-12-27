# 背景估计与普通双计数

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

## 1　记号和反设

写 $N=K+1$，设失败率 $Q\le1/K$，故 $\delta=NQ-1\in[0,1/K]$。四条信号列记 $A_\pm,B_\pm$，辅助一体密度为 $\Gamma$。共同 Pauli 轴和组标按[同阶稿](axis.md)式 (2)–(5) 取得。令 $P$ 为正组投影，正负组计数为 $n,m$。按初稿第 2 节记

$$
s=s_A+s_B,\qquad S=KQ-D_g,\qquad E=s+S,\qquad
d=Ks,\quad t=KS,\quad x_{Xz}=KW_{X,z},\quad x_X=\sum_z x_{Xz}.
$$

其中 $s_X$ 是两条信号列投到错误组的模方和，$W_{X,z}=\sum_{i\in z}|X_{i+}X_{i-}|$，$D_g$ 为 $++$ 与 $--$ 对 $\lfloor n/2\rfloor$ 的期望差。下文 $X=A,B$，$z=\pm$。另记

$$
p^2=(x_A^2+x_B^2)/2,\quad R=2-x_A-x_B+d,\quad
C_*=\sum_X x_{X+}x_{X-},\quad g=1-t+d/2.
$$

由同阶稿得 $d\le20,\ x_X\le1+d,\ x_A+x_B\le2+d$，其中第一式用 $2(4+12/(1-h))+448h<40,\ h=10^{-5}$。由百万稿式 (1)，$g\ge0$。以下反设 $E>0$。只要得到了 $s/E\le C/K,\ 3Ch<2$，就有

$$
d\le Ch(t+d)\le Ch(1+3d/2),
\qquad d\le\frac{Ch}{1-3Ch/2}.
\tag{1}
$$

这一步消除了先行估计 $KE$ 的损失。

## 2　改进三次权分层估计

### 2.1　初始抽取臂的误差

沿分层稿第 2 节，正在测试 $A$ 时，用 $a_i,b_i$ 表示两个比特各自的行模方的一半。辅助密度的对角元为 $\gamma_i$，有 $\Delta_i=(\gamma_i+b_i-Ka_i)_+$ 满足 $\sum_i\Delta_i\le1$，并有 $\sum_i(b_i-a_i)_+\le h$。背景为辅助加 $B_\pm$。于是

$$
\gamma_i+|B_{i\pm}|^2\le(K+1)a_i+\Delta_i+(b_i-a_i)_+.
$$

因此可以写

$$
\sqrt{\gamma_i+|B_{i\pm}|^2}\le\sqrt K\,c\sqrt{a_i}+\xi_i,\qquad
\|\xi\|_2\le\rho,\qquad c=\rho=\sqrt{1+h}.
\tag{2}
$$

对抽取臂的权 $\omega_{ji}$，两个背景均值的半和至多
$\sum_i\omega_{ji}(\gamma_i+b_i)\le KW_A+1\le2+d=:\mu$。将上式右侧的逐口共同上界乘 $\omega_{ji}$ 后求和，利用 $\sum_j\omega_{ji}\le\sqrt2 u_i$，两侧合计的均值上界可取 $M=2\sqrt2(1+h)(2+d)$。这里 $u_i$ 是 $A$ 侧归一化行的 Bloch 横向长度。

对于纵向符号相反的集合 $I$，每口 $s_i=a_i+b_i-|a_i c_i+b_i t_i|\ge\min(a_i,b_i)$，其中 $c_i,t_i$ 分别是两侧纵向坐标。故 $\sum_I a_i\le s+\delta$，同理 $\sum_I b_i\le s+\delta$。在完全混合另一比特的纵向测试中，背景均值至多 $K(s+\delta)+1\le2+d=:\mu_0$。

### 2.2　高、低两组共享同一份错误权

保留分层稿的变量 $x_i=\sqrt{1-z_i c_i}$ 和向量 $A,B,U,V$，这些字母仅在本小节表示 16 个测试的数组。两列的湮灭向量范数分别不超过

$$
h_j=\sqrt{2K}c A_j+\sqrt2\rho U_j,\qquad
l_j=\sqrt K c B_j+\rho V_j .
$$

当 $s_A>0$ 时，令 $y=\sum_i a_i x_i^4/s_A\in[0,2]$。由 $u_i^2=x_i^2(2-x_i^2)$ 得

$$
\|U\|^2=(2-y)s_A,\quad
\|V\|^2\le y(2-y)s_A,\quad
\sqrt2\|U\|\|V\|\le\frac8{3\sqrt3}s_A<1.54s_A .
$$

第二式对权 $a_i x_i^2/s_A$ 使用方差非负。再令 $q$ 为 $s_A$ 中由高组 $x_i>\sqrt{Ks_A}$ 承担的份额。于是

$$
\begin{array}{ll}
\|A_{\rm low}\|\le(1+d)/K,&
\|V_{\rm low}\|\le\sqrt{2K(1-q)}\,s_A,\\
\|A_{\rm high}\|\le q\sqrt{2s_A/K},&
\|V_{\rm high}\|\le\sqrt{q s_A}.
\end{array}
$$

低组用 $x_i^2\le Ks_A$，高组用 $u_i\le\sqrt2 x_i\le\sqrt2 x_i^2/\sqrt{Ks_A}$。利用
$(1+d)\sqrt{1-q}+q^{3/2}\le1.25+d$，和分层稿式 (F) 其余两个乘积的界，可把该式替换为

$$
\sum_j h_j l_j\le R_f s_A,\quad
R_f=2c^2(1+d)+2\sqrt{2d}\,c\rho+1.54\rho^2+2c\rho(1.25+d).
\tag{3}
$$

若 $s_A=0$，所有权均为零。另一侧交换符号即可。

### 2.3　可核对的参数公式

以 $D,\sigma$ 分别表示已经证明的 $d,s/E$ 上界，下式中凡随 $d$ 增大的上界均代入 $D$。沿分层稿第 5 节用

$$
\begin{aligned}
y_0&=\tfrac92\sqrt h,\quad
Y=y_0+\sqrt{2(1+h)(2+D)/(1-3h)+y_0^2},\\
p_r&=\sqrt{\left[(Y+\sqrt{D\sigma})/\sqrt2+\sqrt{(1+h)\sigma}\right]^2+\sigma},
\quad d_*=\frac{1.501(1+h)/2+22p_r^2h}{1-84h},\\
G&=2cY+2c\sqrt{D\sigma}+17\rho\sqrt\sigma,\quad f_*=(L+1)/2,\\
\lambda&=1-16h-2\mu/L,\qquad \beta=1-2\mu_0/L',\\
T_f&=4\sqrt2 f_*\cdot2.123+2\cdot1.501d_*M
+64\cdot6 f_*p_r^2h+2\cdot1.501p_rG,\\
C&=\frac{T_f+\lambda(L'+1)}{\lambda\beta-2 R_f/L}.
\end{aligned}\tag{4}
$$

其中 $Y$ 用[渐近稿](asymptotic.md)式 (15) 的第一行推出，$2\sqrt s+8(1+h)\sqrt S\le9(1-3h)\sqrt E$。$G$ 利用两侧 $\sum U_j\le8\sqrt s,\ \sum V_j\le\sqrt{32s}$。$p_r$ 表示整组湮灭向量上界的系数，与 $p$ 区分。三次权比值 $1.126$、差分系数 $1.501$、联合常数 $2.123$ 在 $h=10^{-5}$ 仍有效。若 $\lambda,\beta$ 和分母均为正，则分层稿式 (K) 仍给 $s/E\le C/K$。这里 $\lambda$ 只用两个背景均值的和。即使单独背景均值超过 $\mu$，其和仍至多 $2\mu$。

## 4　普通双计数上界

记 $g_0,t_0$ 为 $g,t$ 的上界。定义 $e_X=K\sum_i|V_{Xi}-\overline{X_{i+}}X_{i-}|$，并记

$$
b_X=K\sum_i(\textstyle\sum_T n_iU_X-|V_{Xi}|).
$$

有 $\sum e_X=e,\ \sum b_X=b$。百万稿式 (16) 的第一项只使用本侧余量，故

$$
J_X=\sum_{i\in+}\left|\sum_T n_i m C_+^X\right|
\le\tfrac32(b_X+x_{X-}+e_X)+\tfrac23 b+\sqrt{8g_0t_0h}+\sqrt8\,t_0h .
\tag{7}
$$
