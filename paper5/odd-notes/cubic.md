# 分层测试、三次权与反号口

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

前四节的旧算例给定 $K\ge10^{14}$，$s/E\le0.0004$，整组湮灭范数界为 $1.5\sqrt E$。其具体常数仅展示代入位置。取显式稿的三次权

$$
q(n)=\frac{n(n-1)(3N-2n-2)}{N(N-1)(N-2)},\quad
w(n)=2\lfloor n/2\rfloor/K .
$$

对 $n\ge2$，$q(n)/w(n)\le n(3N-2n-2)/[N(N-2)]\le(3N-2)^2/[8N(N-2)]$。故 $q\le1.126w,\ 1-q\le1.126(1-w)$，又 $|\Delta q|\le1.501/K$。令

$$
Z_X=q C_-^X+(1-q) C_+^X,\qquad
P_0=\sum_{\mathcal F}[w e_0+(1-w)e_3].
$$

用 $2P_0+\sum_{\mathcal F}(e_1+e_2)=4S/K$。对 $A$ 侧，柯西不等式给

$$
\sum_T|Z_A|\le
\sqrt{1.126\,P_0\sum_{\mathcal F}(q e_1+(1-q)e_2)}
\le1.501 S/K .
$$

另一侧交换 $e_1,e_2$。两侧联合用柯西不等式得

$$
\sum_{T,X}|Z_X|\le
\sqrt{2\cdot1.126\,P_0(4S/K-2P_0)}\le2.123 S/K.
\tag{C}
$$

显式稿第 3.2 节检验整组非对角元时，把 $f=n$ 换成 $f=n-N/2$，其模至多 $N/2$。乘积 $f q$ 与 $f(1-q)$ 的二、三阶前向差仍满足 $11/K,31/K^2$ 的原界。主系数仍至少 $1-84/K$，得到

$$
|d|=|\langle A_+,P A_-\rangle|
\le\frac{1.501\,NS/(2K)+2\cdot11\cdot1.5^2 E/K}{1-84/K}\le0.76E.
\tag{D}
$$

## 2　把每个横向坐标再分为两组

固定 $A$ 侧，在当前口的组标上写 $x_i=\sqrt{1-z_i c_i}$，则 $u_i\le\sqrt2 x_i$。每口强列、弱列的行振幅模分别至多 $\sqrt{2a_i}$、等于 $\sqrt{a_i}\,x_i$。从正负组分别取两个横向坐标的正负部，和显式稿一致。现在再按

$$
x_i\le\sqrt{K s_A}\qquad\text{或}\qquad x_i>\sqrt{K s_A}
$$

分成低组和高组，共得到 $2\cdot2\cdot2\cdot2=16$ 种透射权 $\omega_{ji}$，索引 $j$ 表示一次测试。若 $s_A=0$，该侧全部为零，可直接跳过。另一侧交换信号记号。对同一侧定义非负实向量

$$
A_j=\sum_i a_i\omega_{ji},\quad B_j=\sum_i a_i\omega_{ji}x_i,\quad
U_j^2=\sum_i a_i\omega_{ji}^2,\quad V_j^2=\sum_i a_i\omega_{ji}^2 x_i^2 .
$$

这里的大写字母仅本节及下节表示标量数组。每个口跨测试满足 $\sum_j\omega_{ji}^2=u_i^2,\ \sum_j\omega_{ji}\le\sqrt2 u_i$，故

$$
\|A\|_2\le W_A,\quad\|B\|_2\le\sqrt2s_A,\quad
\|U\|_2\le\sqrt{2s_A},\quad\|V\|_2\le\sqrt{s_A}.
$$

前两式用向量三角不等式。分层还给出

$$
\|V_{\rm low}\|_2\le\sqrt{2K}\,s_A,\qquad
\|A_{\rm high}\|_2\le\sqrt{2s_A/K}.
\tag{E}
$$

例如高组中 $\sum a_i u_i\le\sum\sqrt2 a_i x_i^2/\sqrt{Ks_A}$。

辅助密度对角元满足 $\gamma_i+|B_{i\sigma}|^2\le K a_i+\Delta_i^++b_i$，其中 $\Delta_i^+=(\gamma_i+b_i-Ka_i)_+$，$\sum_i(\Delta_i^++b_i)\le2$。$B_{i\sigma}$ 在此是实际 $B$ 信号列的行分量。两个背景均值 $\mu_{j\sigma}$ 逐个至多 $K W_A+2\le3.001$。由[二次权稿式 (12)](addition.md)的同一估计，抽取臂投影 $M_j$ 对强、弱两列的背景湮灭向量范数分别至多

$$
h_j=\sqrt{2K}\,A_j+2U_j,\qquad l_j=\sqrt K\,B_j+\sqrt2\,V_j.
$$

因此

$$
\begin{aligned}
\sum_j h_jl_j
&\le \sqrt2K\|A\|\|B\|+2\sqrt K\|U\|\|B\|+2\sqrt2\|U\|\|V\|\\
&\quad+2\sqrt K(\|A\|\|V_{\rm low}\|+\|A_{\rm high}\|\|V\|)\\
&\le(2.002+0.127+4+2.832+2.829)s_A<12s_A .
\end{aligned}
\tag{F}
$$

这正是分层的用途，原来只控制为 $O(E)$ 的二阶项现在整体为 $O(s)$。

## 4　处理反号口

沿显式稿第 3.4 节定义 $D=\sum_{c_i t_i<0}(a_i|c_i|+b_i|t_i|)$。反号口总权重至多 $2s+2\delta\le2.002/K$，故两个背景计数均值至多 $3.002$。这次取 $L'=80$。在同一记录上将两种反号测试相减，对应的两个截断权之差模至多 $(L'+1)/2$。由 $\sum_{\mathcal F}p_T|x_{T,z}-y_{T,z}|\le2S/K$，失败侧至多 $81 S/K$。对角加光子的期望增量与单粒子投影的偏差至多 $2\mu\|P_J w\|^2/L'$，其中 $\mu$ 是背景均值。对两条信号列取半差，误差至多 $2\mu\sum_J a_i/L'$，另一侧同理。故

$$
D\le81S/K+(6.004/80)(D+\ell),\qquad
0.924\,s\le0.924(D+\ell)\le\ell+81S/K.
$$

## 5　从 $K\ge10^6$ 独立启动的有理数证明

将第 1 至 4 节中的固定数值换成可变上界。不调用第 1 节算例所用的 $4000/\sqrt K$。下文 $h=10^{-6}$，参数 $t,\sigma$ 是当前已证的 $Ks,s/E$ 上界，始终有 $0\le t\le20,\ 0\le\sigma\le1$。令

$$
\begin{aligned}
Y&=0.0045+\sqrt{2.00001(2+t)+0.0045^2},\\
p&=\sqrt{\left[(Y+\sqrt{t\sigma})/\sqrt2+\sqrt{(1+h)\sigma}\right]^2+\sigma},\\
d_*&=\frac{1.501(1+h)/2+22p^2 h}{1-84h}.
\end{aligned}
\tag{I}
$$

这些量的使用与第 1 节相同。由渐近稿式 (15)，当 $K\ge10^6$ 时 $W\le2.00001S+9\sqrt E/K$。因此 $y=\sqrt{K/E}W$ 满足 $y^2\le2.00001(2+t)+0.009y$，即 $y\le Y$。又 $\sqrt K\,s/\sqrt E\le\sqrt{t\sigma}$，故 $\sqrt{(L_\Gamma+s)/E}\le p$。整组非对角元满足 $|d|\le d_*E$，即式 (D) 中把 $1.5$ 换成 $p$。三次权本身的 $1.126,1.501,2.123$ 各常数均适用于 $K\ge10^6$。

任取正整数 $L,L'$，分别用于横向和纵向测试。定义

$$
\begin{aligned}
R&=2(1+t)+4\sqrt t+4+2\sqrt2(2+t),\\
M&=\sqrt2(6+t),\qquad G=2Y+2\sqrt{t\sigma}+24\sqrt\sigma,\qquad f_*=(L+1)/2,\\
\lambda&=1-16h-2(3+t)/L,\qquad \beta=1-2(3+2t)/L',\\
T&=4\sqrt2\,f_*\cdot2.123 + 2\cdot1.501\,d_* M
+64\cdot6 f_* p^2 h+2\cdot1.501\, p G .
\end{aligned}
\tag{J}
$$

式 (F) 的单侧总和上界变为 $R s_A$，依次使用 $KW_A\le1+t,\ Ks_A\le t$。全部测试的 $\sum_j\widehat\mu_j\le M$，$\sum_j(h_j+l_j)\le G\sqrt E$。单个测试的背景计数均值至多 $3+t$，反号集合的背景均值至多 $3+2t$。式 (G) 和第 3 节三类非 $MM$ 误差分别组成 $T$ 的四项。因此

$$
\lambda\ell\le T E/K+2Rs/L,\qquad
\beta s\le\ell+(L'+1)E/K .
$$

只要 $\lambda,\beta,\lambda\beta-2R/L$ 都为正，就有

$$
\frac{s}{E}\le\frac{C}{K},\qquad
C=\frac{T+\lambda(L'+1)}{\lambda\beta-2R/L}.
\tag{K}
$$
