# 整组非对角元、纵向测试与组迹

> 暂行技术补充材料，未经同行评议。[适用范围、依赖与核验方法](README.md)
>
> 仅摘录论证用到的引理，保留原有式号和局部记号。历史算例中的门槛、数值常数和渐近式不直接用于最终结论。具体替换与适用条件见[大奇数推导](large.md)。

## 2　记号与启动估计

只需研究 $Q\le1/K$。记 $N=K+1,\ \delta=NQ-1$，有 $0\le\delta\le 1/K$。沿用甲稿的 $A_\pm,B_\pm,a_i,b_i,c_i,t_i,u_i,v_i,z_i,\Gamma,\gamma_i$。两比特在各口的行模平方为 $2a_i,2b_i$，两列归一化行的 Bloch 向量分别为 $\mathbf r_i,\mathbf s_i$，沿共同 Pauli 轴的分量为 $c_i,t_i$，横向长度为 $u_i,v_i$。由 $a_ic_i+b_i t_i$ 的符号划分正负组。记正组投影为 $P$，计数为 $n$。定义

$$
s_A=\sum a_i(1-z_i c_i),\quad W_A=\sum a_i u_i,\quad
 s=s_A+s_B,\quad W=W_A+W_B,\quad
 S=KQ-D_g,\quad E=s+S ,
$$

其中 $D_g$ 是 $++$ 与 $--$ 乘积输入对 $g(n)=\lfloor n/2\rfloor$ 的期望差。$S\ge0$。若 $E=0$，则信号精确分组，平移两颗光子给出 $D_g=1$，于是 $KQ=1$。以下反设 $E>0$。

先只需 $K\ge10^6$。同阶改进稿式 (4)、(5) 给出

$$
s\le1-\sqrt{1-2C\delta-48\delta^2}\le20/K,\qquad C=4+12K/k .
$$

最后一步直接平方比较。甲稿式 (3)、(15) 给出

$$
KW\le22,\quad KW_X\le21,\qquad W\le2.1 S+9\sqrt E/K.
$$

此处 $X=A,B$，误差中用 $2\sqrt s+8(N/K)\sqrt S\le8.3\sqrt E$。令 $y=\sqrt{k/E}\,W$，有 $y^2\le46.2+9y/\sqrt K$，因此

$$
kW^2\le53E,\qquad
 L_\Gamma\le [\sqrt{k/2}(W+s)+\sqrt{N\delta s}]^2\le90E. \tag{1}
$$

$L_\Gamma$ 为四条错误组投影对辅助单体密度矩阵的二次型之和，第一步用甲稿式 (10) 的逐侧估计及三角不等式，第二步用 $ks^2\le20E$。同时

$$
S\le s+s^2/4+L_\Gamma . \tag{2}
$$

## 3　用三次多项式权得到相对小量

### 3.1　两个端点精确取值

仍用甲稿的效应 $E_T$，对角元 $e_0,e_1,e_2,e_3$ 依次按 $--,+-,-+,++$ 排列。对第一侧，置 $C_-=(E_T)_{+-,--},C_+=(E_T)_{++,-+}$，成功记录这两个矩阵元都为零；另一侧交换比特。记 $w=2g(n)/K$，甲稿式 (11) 为

$$
\sum_{\mathcal F}[2w e_0+2(1-w)e_3+e_1+e_2]=4S/K. \tag{3}
$$

取

$$
q(n)=\frac{n(n-1)(3N-2n-2)}{N(N-1)(N-2)}.
$$

这是不放回抽取三颗时至少两颗在正组的概率。$q(0)=q(1)=0$，$q(N-1)=q(N)=1$，$q(N-n)=1-q(n)$。令 $\Delta$ 为前向差，则

$$
\Delta q(n)=\frac{6n(N-1-n)}{N(N-1)(N-2)},\quad
 |\Delta q|\le2/K,\quad |\Delta^2q|\le6/K^2 .
$$

因此 $q\le 2w,\ 1-q\le2(1-w)$。对任意记录函数 $|f|\le L$，由正性和式 (3) 得

$$
\Big|\sum_T f[q C_-+(1-q)C_+]\Big|\le4LS/K. \tag{4}
$$

### 3.2　先估整组的非对角元

记 $a=A_+,\ b=A_-$，$d=\langle a,Pb\rangle$。暂时将辅助与 $B_\sigma$ 作背景 $\psi_\sigma$，$\sigma=\pm$，其一体矩阵为 $\Lambda_\sigma=\Gamma+B_\sigma B_\sigma^\dagger$。$a,b$ 都为空模式，故
$\|a_{P a}\psi_\sigma\|,\|a_{P b}\psi_\sigma\|\le10\sqrt E$。确实，对 $a$ 可用 $-(I-P)a$ 代替 $Pa$ 作湮灭，二次型至多 $L_\Gamma+s$。混合态可纯化处理。

对式 (4) 取 $f=n$，两支路上 $F_-(n)=n q(n), F_+(n)=n(1-q(n))$。一变量光子添加公式给出

$$
\sum_T F_\sigma C_\sigma
 =d\langle\Delta F_\sigma\rangle_{\psi_\sigma}
 +\langle a_{P b}\psi_\sigma|\Delta^2F_\sigma|a_{P a}\psi_\sigma\rangle .
$$

在各差分定义域内，$|\Delta^2 F_\sigma|\le11/K$，$|\Delta^3 F_\sigma|\le31/K^2$，由 $\Delta^3 q=-12/[N(N-1)(N-2)]$ 直接得出。两支路的主系数之和为
$1+\langle h\rangle_{\psi_-}-\langle h\rangle_{\psi_+}$，其中 $h=\Delta F_-$。将 $B_\sigma$ 添加到纯辅助上，一变量对角公式给出 $|\langle h\rangle_{\psi_\sigma}-\langle h\rangle_{\rm aux}|\le11/K+31k/K^2\le42/K$。所以

$$
|d|\le\frac{4NS/K+2200E/K}{1-84/K}\le6E. \tag{5}
$$

### 3.3　选取少量正组输出并截断计数

任取正组内 $0\le\omega_i\le u_i$，负组权置零。按甲稿第 3 节将端口以真空分束器细分，计算抽取臂的计数 $m$，投影 $M\le P$。同组两臂全部保留在 $P$ 内。给定原记录，每个细分效应是原效应乘经典概率，故原判决、式 (3) 和式 (4) 保持有效。

有 $\sum a_i\omega_i\le W_A$，$\sum a_i\omega_i^2\le\sum a_i u_i^2\le2s_A$。同阶稿式 (2) 给出 $\sum(\gamma_i+b_i-Ka_i)_+\le K\delta\le1$，故任一背景下 $\langle m\rangle\le K W_A+2\le23$。对 $x=a,b$，

$$
\|a_{M x}\psi_\sigma\|
 \le \sum_i\omega_i\sqrt{2a_i\gamma_i}+\|M x\|
 \le \sqrt{2K}W_A+2\sqrt{s_A}+\|M x\| .
$$

最后一项若仅用投影范数会过松。这里将该项直接替换为背景中 $B_\sigma$ 的实际重叠

$$
|\langle B_\sigma,M x\rangle|
 \le\Big(\sum_i\omega_i^2 |x(i)|^2\Big)^{1/2}\le2\sqrt{s_A}.
$$

利用式 (1) 可取统一界

$$
\|a_{M x}\psi_\sigma\|\le 15\sqrt E. \tag{6}
$$

所有带 $\omega_i$ 的行分量均指细分前的量。细分后 $\Gamma$ 的二次型使用的是两个 $\omega$ 因子，因为细分等距映射 $V$ 满足 $V^\dagger M V=\operatorname{diag}(\omega_i)$。

令 $L=\lceil4\sqrt K\rceil$，$f(0)=0,\ \Delta f(m)=(1-m/L)_+$。有 $0\le f\le L,\ |\Delta^2 f|\le1/L$。对
$F_\sigma=f(m)q_\sigma(n)$，其中 $q_-=q,q_+=1-q$，用二次权稿式 (8)。其差分为 $D_P=\Delta_n$，$D_M$ 为先将 $n$ 增 1 再取 $m$ 的前向差。有

$$
\begin{split}
\sum_T F_\sigma C_\sigma
={}&\langle a,M b\rangle\langle\Delta f(m) q_\sigma(n+1)\rangle_{\psi_\sigma}
+d\langle f(m)\Delta q_\sigma(n)\rangle_{\psi_\sigma}\\
&+\sum_{X,Y=P,M}\langle a_{Yb}\psi_\sigma|D_YD_X F_\sigma|a_{Xa}\psi_\sigma\rangle .
\end{split}
$$

第一项两支路主系数之和至少 $1-16/K-46/L$。因将 $B_\sigma$ 加入辅助时 $q(n+1)$ 的期望变化至多 $2/K+6k/K^2\le8/K$，再用 $1-\Delta f\le m/L$。后三类二阶差分 $PP,MM,PM$ 的模分别不超过 $6L/K^2,1/L,2/K$。代入式 (4)–(6)，

$$
|\langle a,M b\rangle|
 \le\frac{28L/K+1200L/K^2+450/L+1200/K}{1-16/K-46/L} E
 \le 235 E/\sqrt K . \tag{7}
$$

在 $K\ge10^6$ 时用 $4\le L/\sqrt K\le4.001$ 可验最后一式。这里 $28L/K$ 包含式 (4) 及式 (5) 对 $d$ 的贡献；混合差分有两种顺序及两个背景。

### 3.4　符号相反的口

取 $J=\{i:c_it_i<0\}$，令 $D=\sum_J(a_i|c_i|+b_i|t_i|)$。由甲稿式 (8) 后的逐口估计，$\sum_J(a_i+b_i)\le2s+2\delta\le42/K$。按 $c_i$ 正负将 $J$ 分成两个子集。对其中任一子集 $J'$ 以同一个 $f$ 截断其计数，背景取辅助加另一比特的完全混合态。其子集平均计数至多 43。甲稿式 (7) 及其误差界给出纵向差估计

$$
\left|\sum_{J'}(a_i c_i-b_i t_i)\right|
 \le 2LS/K+\frac{172}{L}\sum_{J'}(a_i+b_i).
$$

第一项使用 $\sum_{\mathcal F} p_T|x_{T,z}-y_{T,z}|\le2S/K$，这直接来自式 (3) 的 $e_1+e_2$ 项。两子集求和，得 $D\le4LS/K+172(D+\ell)/L$。故

$$
\boxed{\displaystyle s\le D+\ell\le
 \frac{3760+16.004}{1-43/\sqrt K}\frac{E}{\sqrt K}
 \le\frac{4000E}{\sqrt K}\quad(K\ge10^6).} \tag{9}
$$

这一节的所有常数仅需共同 Pauli 轴的启动估计，没有用到单模集中的排除。

## 5　有序双计数与组迹

在失败记录上记 $m=N-n$（本节起为负组计数），

$$
U_A=\tfrac12[w(e_0+e_1)+(1-w)(e_3+e_2)],\qquad
 U_B=\tfrac12[w(e_0+e_2)+(1-w)(e_3+e_1)] .
$$

正性给出 $w|C_-^X|+(1-w)|C_+^X|\le U_X$。令

$$
B_*=\sum_{X,i}\Big(\sum_{\mathcal F} n_i U_X-|V_{Xi}|\Big)
 =2NS/K-\sum_{X,i}|V_{Xi}|.
$$

取 $a=A_+, b=A_-$，$R=I-P,\ r=Pb,\ \Lambda_+=\Gamma+B_+B_+^\dagger,\ h_-=\operatorname{Tr}R\Lambda_+$。使用 $a(i),b(i)$ 表示两条单位列的元素以区别于行权重 $a_i,b_i$。由
$\sum_{i\in-}a_i=(1+\|Ra\|^2-\|Pb\|^2)/2$，以及
$\sum(\gamma_i-k a_i)_+=\sum(k a_i-\gamma_i)_+\le N\delta$，知 $|h_-/K-1/2|\le s+4/K$。同理
$\operatorname{Tr}P\Gamma/K\le1/2+s+4/K$。

对 $i\in+$，有序双计数展开为

$$
\sum_T n_i m C_+^A=h_- \overline{a(i)}b(i)
 +(\Lambda_+)_{ii}\langle a,Rb\rangle
 +\overline{a(i)}(\Lambda_+ R b)_i
 +\overline{(\Lambda_+ R a)_i} b(i).
$$
