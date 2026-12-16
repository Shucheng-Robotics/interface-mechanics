# 同一组力与通量数据，能把界面耗散分得多准？

**条件稳定性、最坏误差与反例**　·　[前一篇可识别性研究](https://shucheng-robotics.github.io/interface-mechanics/identifiability/)　·　独立推导，供复核

> **结论取决于测点。** 对有统一斜率界的等势平层，连续观测原始力和通量时有三个稳定性等级。零速总阻力最稳定，结构与扩散阻力同阶，内部剖面最难恢复。把观测固定为上一轮的 24 个速度，四个目标都有无法靠降噪消除的歧义。对这 24 点再给定 0.5% 的有界噪声，结构阻力的最坏绝对误差反而严格小于总阻力的最坏绝对误差。

| 要恢复的量 | 连续原始数据的最坏误差阶 | 24 点，0.5% 有界噪声的最小最坏误差区间 |
|---|---|---|
| 零速总阻力 $B_0$ | $\Theta(\epsilon K)$ | $[1.827,4.741]\times10^{-4}$ |
| 结构阻力 $\beta$ | $\Theta(K^{-4})$ | $[3.367,5.983]\times10^{-5}$ |
| 零速扩散阻力 $b_0$ | $\Theta(K^{-4})$ | $[2.164,5.339]\times10^{-4}$ |
| 平衡剖面 $g$，$L^2$ 距离 | $\Theta(K^{-1})$ | $[4.808,7.958]\times10^{-3}$ |

这里 $K=\log(1/\epsilon)/\log\log(1/\epsilon)$。中列讨论噪声趋于零时的阶，右列是固定噪声下的非渐近界，端点向外舍入。两列采用同一先验、同一组通道和同一归一化，采样集合不同。每列内四个目标享有完全相同的数据。阻力与浓度量纲不同，绝对数值不能跨量纲作优劣比较。

![左图为四个目标的最小最坏误差上下界，标注上界除以下界。右图采用独立高斯噪声和两个候选模型，具体定义见第 7 节。](finite.svg)

## 1　固定模型、噪声与评价标准

### 1.1　从输运方程到两个通道

沿用前一篇的单溶质、准稳态、平面移动层。结构、局部阻力分布与温度固定，化学自由能为 $a(C-g)^2/2$，两端扩散势为零。无独立的局部交叉耗散、面储存、速度诱导结构变化和记忆项。$g(s)$ 是平衡剖面，$C(s,p)$ 是随速度变化的真实浓度。$s$ 为累积阻力占比，$p=R_0 V/a$。假定 $R_0,a$ 已知，以下无量纲取 $R_0=a=1$。其他固定正值只改变常数。若要恢复物理位置上的浓度，还需标定 $s(z)$。

设 $J=j_n-VC$ 为带符号的相对通量，$F$ 为已扣除可单独标定外功的构型驱动力。令 $u=C-g$，则 $u'+pu=-J-pg$，$u(0)=u(1)=0$。积分及乘 $e^{ps}$ 后积分给出

$$
J(p)=-pY(p),\qquad
Y(p)=\bar C=\frac{\int_0^1 e^{ps}g(s)\,ds}{Z(p)},\qquad
Z(p)=\int_0^1 e^{ps}\,ds .
$$

功率恒等式 $Fp=\beta p^2+\int_0^1(J+pC)^2\,ds$ 给出 $B=F/p=\beta+\|C-\bar C\|_2^2$。记 $g_k=\int_0^1 g(s)e^{-i\omega_k s}ds$，$\omega_k=2\pi k$，$d_k=\omega_k^2$，$x_k=1/d_k$，$q=p^2$。对 $u'=-p(C-\bar C)$ 分部积分，用 $u(0)=u(1)$ 即得 $C_k=i\omega_k g_k/(p+i\omega_k)$，$k\ne0$。因此

$$
F(p)=pB(p),\qquad B(p)=\beta+b_g(p),\qquad
b_g(p)=2\sum_{k\ge1}\frac{|g_k|^2}{1+q x_k}.
\qquad (1)
$$

定义 $B_0=B(0)=F'(0)$，$b_0=b_g(0)=\int_0^1(g-\bar g)^2ds$。所有比值在零速取连续延拓。非零速度时 $B$ 是割线阻力。前一篇的剖面定理固定了 $\beta$，本篇让它与 $g$ **同时未知**。

### 1.2　所有目标共用的参数集

$$
\begin{aligned}
\mathcal A=\{(\beta,g):\ &0.003\le\beta\le0.009,\quad g\in W^{1,\infty}(0,1),\\
& g(0)=0.4,\quad g(1)=0.5,\quad \bar g=0.45,\\
&0.05\le g'(s)\le0.15\ \text{几乎处处}\}.
\end{aligned}
$$

结构阻力区间是本次为有限噪声比较选取的先验。渐近证明只需有界且 $0.006$ 为内点。令 $\ell=0.4+d s$，$d=0.1$，$h=g-\ell$，于是 $h(0)=h(1)=\bar h=0$，$\|h'\|_\infty\le0.05$。固定斜率和端点是实质限制。真实界面若在阻力坐标下出现奇异端点，例如 $s=3\phi^2-2\phi^3$ 而 $g$ 对 $\phi$ 线性，斜率界会失效。

### 1.3　稳定模量和最小最坏误差

在同一速度集 $I$ 上观测两个原始量。写 $\mathcal D=(F,J)$，两模型的差记为 $\Delta$，约定量程 $S_F=0.18,\ S_J=8$，并定义

$$
\|\Delta\mathcal D\|_I=\max\left\{\frac{\|\Delta F\|_{\infty,I}}{S_F},
\frac{\|\Delta J\|_{\infty,I}}{S_J}\right\},\quad
\Omega_T(\epsilon)=\sup_{\theta_1,\theta_2\in\mathcal A,\ \|\Delta\mathcal D\|_I\le\epsilon}
\|T(\theta_1)-T(\theta_2)\|.
$$

标量取绝对值，剖面取 $L^2(0,1)$，整条曲线取窗口上的一致范数。对单次确定性误差半径 $\eta$ 定义

$$
R_T(\eta)=\inf_{\widehat T}\sup_{\theta\in\mathcal A,\ \|e\|_I\le\eta}
\|\widehat T(\mathcal D(\theta)+e)-T(\theta)\|,\qquad
\tfrac12\Omega_T(2\eta)\le R_T(\eta)\le\Omega_T(2\eta).
\qquad (2)
$$

**证明。** 两个数据的中点离二者至多 $\eta$，同一输出至少对其中一个错半个目标距离。反过来，对每个可达读数任选一个与读数相容的模型，它与真值的无噪声数据距离至多 $2\eta$。标量还可取可行目标范围的中点，得到左端等号。故上下界可在两种表述间传递，渐近阶不变。高斯误差无确定上限，第 7 节单独处理。

### 1.4　连续窗口定理

**定理一。** 取任意固定 $P>0$，$I=[-P,P]$，记 $L=\log(1/\epsilon)$，$K=L/\log L$。当 $\epsilon\downarrow0$，每一格均有正的上下界常数，常数只依赖固定先验、量程及窗口。

| 目标 | 原始 $F,J$ 有界误差 | 直接观测比值 $B,Y$ 且误差有界 |
|---|---|---|
| $B_0$ 或整条 $B$ | $\asymp\epsilon K$ | $\asymp\epsilon$ |
| 已固定的 $B(p_*)$，$0<|p_*|\le P$ | $\asymp\epsilon$ | $\asymp\epsilon$ |
| $\beta$ | $\asymp K^{-4}$ | $\asymp K^{-4}$ |
| $b_0$、固定 $b_g(p_*)$ 或整条 $b_g$ | $\asymp K^{-4}$ | $\asymp K^{-4}$ |
| $g$ 或固定速度的 $C(\cdot,p_*)$ | $\asymp K^{-1}$ | $\asymp K^{-1}$ |

右列假定比值本身具有一致绝对误差界。简单地将带噪 $F,J$ 除以很小的速度无法保证这一点。下文 $c,C,C_P$ 均为与阶数和噪声无关、可随行改变的正常数。反复使用 $n\sim aK$ 时 $n\log n=(a+o(1))L$。

**为什么两个分项要放在一起？** 由 $b_0=B_0-\beta$，两次三角不等式给出

$$
|\Omega_\beta(\epsilon)-\Omega_{b_0}(\epsilon)|\le\Omega_{B_0}(\epsilon).
\qquad (3)
$$

只要总量的稳定模量严格小于其中一项的阶，两个分项的模量之比就趋于 1。同样的数据允许结构与扩散误差方向相反。从估计某个拟合模型的参数方差，无法推出两种机制普遍存在不同的稳定性等级。


## 2　总阻力为何接近线性稳定

### 2.1　上界及可计算的微分公式

令 $Z_c(p)=\int_0^1 e^{p(s-1/2)}ds$。由直接积分，

$$
\int_0^1e^{p(s-1/2)}\cos(\omega_k s)\,ds=Z_c(p)\frac{p^2}{p^2+d_k}.
$$

所以 $G=Z_c\Delta F$ 具有下述无极点表示，其中 $e_k=2|g_k|^2$。

$$
G(p)=p\int_0^1 e^{p(s-1/2)}
\left[\Delta\beta+\sum_{k\ge1}\Delta e_k(1-\cos(\omega_k s))\right]ds.
$$

Parseval 保证方括号一致有界，$G'(0)=\Delta B_0$。令 $Q_N$ 为在零处截到 $N$ 次的 Taylor 多项式，则

$$
\|G-Q_N\|_{\infty,I}\le C_P (P/2)^N/N!,\qquad
\|Q_N\|_{\infty,I}\le C_P\epsilon
$$

只需选取靠近 $2K$ 的奇数 $N$。给出不依赖数值微分黑箱的证明。取 $p_j=P\cos(j\pi/N)$，$j=0,\ldots,N$，$W(p)=\prod_j(p-p_j)$ 为偶函数。Lagrange 基函数的导数为

$$
L'_j(0)=-\frac{W(0)}{p_j^2 W'(p_j)} .
$$

其符号交替。用 $T_N(\cos t)=\cos(Nt)$ 插值，得到

$$
\sum_j|L'_j(0)|=\left|\sum_j(-1)^j L'_j(0)\right|=N/P.
$$

因此 $|\Delta B_0|=|Q'_N(0)|\le C_P N\epsilon$。直接用 $\sum_j L'_j(0)Z_c(p_j)F_{\mathrm{obs}}(p_j)$ 即可估计 $B_0$，截断与噪声各自按上述界控制。

若求整条曲线，令 $U(z)=z^NQ_N(P(z+z^{-1})/2)$。这是至多 $2N$ 次的多项式，在单位圆上的模至多 $C_P\epsilon$。对单位圆内用最大模原理，对外用倒数多项式，得 $|z|\le1+1/N$ 时模至多 $e^2 C_P\epsilon$。在单位圆上用半径 $1/N$ 的 Cauchy 导数界并对 $z=e^{it}$ 求导，在 $|p|=|P\cos t|\le P/2$ 得 $|Q'_N(p)|\le C_P N\epsilon$。$Q_N(0)=0$，且 Taylor 余项除以 $p$ 仍为 $O_P(\epsilon)$，所以中段 $|\Delta B|\le C_P N\epsilon$。外段直接以 $|p|\ge P/2$ 除力即可。

### 2.2　匹配下界，连通量也一起控制

仅给一个波动很快的力函数不够，必须证明它能由同一先验中的两个平层生成。下述构造利用余弦对通量的线性响应和对阻力的二次响应。取 $n=\lfloor K/3\rfloor$，$S=\{n+1,\ldots,3n\}$。以下未写范围的求和与乘积均在 $S$ 中。作部分分式分解

$$
\frac{q^{2n-2}}{\prod_k(q+d_k)}=\sum_k\frac{u_k^0}{q+d_k},\qquad
u_k^0=\frac{(-d_k)^{2n-2}}{\prod_{j\ne k}(d_j-d_k)} .
$$

无穷远比较得 $\sum_k u_k^0=0$。置 $u_k=\rho u_k^0$，$\rho>0$ 选到 $\sum_k\omega_k|u_k|=0.01$。另令 $\delta=S_F\epsilon$，指定

$$
D(q)=\frac{\delta T_{2n-1}(p/P)}{p\prod_k(1+q/d_k)}
=\sum_k \frac{a_k}{1+q/d_k},\qquad
a_k=\frac{\delta T_{2n-1}(i\sqrt{d_k}/P)}
{i\sqrt{d_k}\prod_{j\ne k}(1-d_k/d_j)} .
$$

奇多项式除以 $p$ 后为 $q$ 的多项式，故 $a_k$ 都实。令 $v_k=a_k/(2u_k)$，选取相同的 $\beta=0.006$ 并令

$$
g_\pm=\ell+\sum_k(v_k\pm u_k)\cos(\omega_k s)
-\left(\sum_k v_k\right)\cos(2\pi s).
$$

**可行性。** 若 $k$ 是第 $j$ 个频率，则 $\prod_{l\ne k}|d_l-d_k|$ 介于 $(cn)^{2n-1}(j-1)!(2n-j)!$ 与 $(Cn)^{2n-1}(j-1)!(2n-j)!$ 之间。由二项式界及阶乘估计，这给出 $n^{-2}e^{-Cn}\le|u_k^0|\le n^{-2}e^{Cn}$，故 $\rho\le e^{Cn}$ 且 $|u_k|\ge e^{-Cn}$。类似地 $\prod_{j\ne k}|1-d_k/d_j|\ge e^{-Cn}$。由 Chebyshev 递推或双曲函数表示，

$$
\max_k |a_k|\le\epsilon\exp(2n\log n+C_P n),\qquad
\sum_k(\omega_k+2\pi)|v_k|\le\epsilon^{1/3+o(1)} .
$$

故充分小噪声下斜率约束成立。补偿的一阶余弦固定端点，积分为零。

**观测差。** 斜坡的非零 Fourier 系数纯虚，余弦系数为实。因此 $\Delta B=D(q)$，且 $\|\Delta F\|_\infty\le\delta$。通量差为

$$
\Delta Y=2\sum_k u_k\frac{q}{q+d_k}
=\frac{2\rho q^{2n-1}}{\prod_k(q+d_k)},\qquad
\|\Delta J\|_\infty\le\exp(-4n\log n+C_P n)
=\epsilon^{4/3+o(1)}.
$$

两通道同时合格，而 $|\Delta B_0|=\delta(2n-1)/P$。这证明原始数据的 $\epsilon K$ 下界。若直接测 $B$，或在固定非零速度估计总阻力，上界由读数给出，下界用保持 $g$ 不变、只扰动 $\beta$ 一个足够小的 $c_P\epsilon$ 即可。

## 3　分项阻力的上界为何出现四次方

### 3.1　先用两向通量消去斜坡交叉项

记 $Y_h=Y_g-Y_\ell$，$Y_h^{\mathrm{odd}}(p)=(Y_h(p)-Y_h(-p))/2$。第 $k$ 个正弦模式的 $Y$ 响应为 $-p\omega_k/(q+d_k)$，余弦响应为 $q/(q+d_k)$。斜坡在正弦基上的系数为 $-2d/\omega_k$，余弦系数为零。逐项代入式 (1)，对 $p\ne0$ 得

$$
A(p):=B(p)-b_\ell(p)-\frac{2d}{p}Y_h^{\mathrm{odd}}(p)
=\beta+\sum_{k\ge1}\frac{E_k}{1+q x_k},\qquad
E_k=2|h_k|^2 .
\qquad (4)
$$

$h$ 两端相等，周期延拓无跳跃，由 Parseval 有 $\sum E_k/x_k=\|h'\|_2^2\le0.05^2$。直接对 $g$ 使用这个导数等式会漏掉端点跳跃。$p\in[P/2,P]$ 上，式 (4) 从两通道噪声引入的误差至多 $C_P\epsilon$。这是使用通量的关键步骤。

### 3.2　构造能抑制高频尾项的线性组合

取 $2m$ 个等距 $q_i\in[P^2/4,P^2]$，令 $D=x_{m+1}$。取 $T_m$ 为第一类 Chebyshev 多项式，定义

$$
Q(x)=\prod_{k=1}^{m}(1-x/x_k)\,
\frac{1-T_m(1-2x/D)}{2m^2 x/D},\qquad
H(x)=\frac{Q(x)}{\prod_{i=1}^{2m}(1+q_i x)}
=\sum_{i=1}^{2m}\frac{w_i}{1+q_i x}.
$$

$T_m'(1)=m^2$ 给出 $Q(0)=1$，次数至多 $2m-1$。于是

$$
w_i=\frac{Q(-1/q_i)}{\prod_{j\ne i}(1-q_j/q_i)},\qquad
\sum_i w_i=1 .
$$

前 $m$ 个谱点 $H(x_k)=0$。其余点 $0<x_k\le D$，乘积因子均在 $[0,1]$ 内，且 $|T_m|\le1$，故

$$
0\le x_k H(x_k)\le D/m^2=\frac{1}{4\pi^2(m+1)^2m^2}.
$$

因此估计器 $\widehat\beta_m=\sum_i w_i A_{\mathrm{obs}}(\sqrt{q_i})$ 的无噪声偏差至多 $0.05^2D/m^2$。其中两次幂来自谱点位置，其余两次幂来自端点处多项式的变化率。

**噪声代价。** 每个 $|1-q_j/q_i|\ge c_P/m$，$|1+1/(q_i x_k)|\le C_P m^2$。Chebyshev 递推在 $1+2/(q_i D)$ 处给出 $|T_m|\le(C_P m^2)^m$，因此 $\sum |w_i|\le \exp(C_P m\log m)$。对一对相容模型，

$$
|\Delta\beta|\le C m^{-4}+C_P\epsilon\exp(C_Pm\log m).
$$

取 $m=\lfloor cK\rfloor$，$c$ 充分小，使第二项为 $O(\epsilon^{1/2})$。遂有 $\Omega_\beta\le C K^{-4}$。第 2 节及 $b_g=B-\beta$ 给出同样的扩散阻力上界。比值观测下这一证明原样成立。有限精度下高阶加权可能极不稳定，阶数必须随噪声选取。


## 4　分项阻力的匹配下界

证明上界无法改进，需要让分项明显变化，同时把力差与通量差一起压低。这里把高频的扩散阻力组合成近似常数，再由结构阻力抵消该常数。

### 4.1　插值权重与整数频率

令 $n=\lceil K\rceil$，$M=4n^2$，$N=n+2$。取互异整数频率

$$
k_j=\lfloor M/j\rfloor\ (1\le j\le n),\qquad k_{n+1}=2M,\quad k_{n+2}=3M.
$$

在本节记 $X_j=(2\pi k_j)^{-2}$，$r_j=(2\pi M)^2 X_j$。取节点 $X_j$ 在零点的 Lagrange 权重

$$
\lambda_j=\prod_{i\ne j}\frac{X_i}{X_i-X_j}
=\prod_{i\ne j}\frac{k_j^2}{k_j^2-k_i^2},\qquad
E(q)=\prod_{j=1}^N\frac{qX_j}{1+qX_j}.
$$

常数及一次函数插值得 $\sum\lambda_j=1,\ \sum\lambda_jr_j=0$。另有

$$
\sum_j\frac{\lambda_j}{1+qX_j}=1-E(q).
\qquad(5)
$$

可将右端通分，其分子至多 $N-1$ 次，逐个代入 $q=-1/X_j$ 即可验证。

**权重引理。** 存在不依赖于 $n$ 的 $C$，使得普通点 $|\lambda_j|\le Cj^{-4}$，两个辅助点 $|\lambda_j|\le C$。

**证明。** 先略去辅助点，且暂不取整，以 $K_j=M/j$ 代替 $k_j$。此时绝对值为

$$
\prod_{i\ne j,\ i\le n}\frac{i^2}{|i^2-j^2|}
=\frac{2(n!)^2}{(n-j)!(n+j)!}
=2\prod_{i=1}^j\left(1-\frac{2i-1}{n+i}\right)
\le2e^{-j^2/(2n)} .
$$

普通点间 $|K_i-K_j|=M|i-j|/(ij)\ge4|i-j|$。取整使差改变至多 1，和改变至多 2。将平方差分成和与差两因子，用 $|\log(1+t)|\le2|t|$（$|t|\le1/2$），取整后与取整前权重绝对值之比的对数至多

$$
C\left(\frac{nj}{M}+\sum_{i\ne j,\ i\le n}
\left[\frac{ij}{M|i-j|}+\frac{n}{M}\right]\right)
\le C\left(1+\frac{j^2\log(en)}{n^2}\right).
$$

末步用 $i\le j+|i-j|$。对充分大的 $n$，含 $j^2$ 的正项被前式的负指数吸收，故普通点之间形成的乘积一致有界。两个辅助点各再贡献至多 $Cj^{-2}$。对任一辅助点 $k_a$，普通点的乘积至多 $\exp(C\sum_{j\le n}j^{-2})$，两个辅助点之间的因子固定。引理得证。

### 4.2　构造两组同样可行的物理参数

令 $A=\kappa/n^2$，$\kappa>0$ 为充分小的固定常数，取

$$
\begin{aligned}
g_\pm=&\ \ell+A\sum_{j=1}^N(r_j^{-1}\pm\lambda_j r_j)\cos(2\pi k_j s)\\
&-A\left(\sum_{j=1}^N r_j^{-1}\right)\cos(2\pi s),\\
\beta_\pm=&\ 0.006\mp A^2 .
\end{aligned}
$$

端点由 $\sum\lambda_jr_j=0$ 固定，均值由余弦零积分固定。普通点 $r_j\asymp j^2$，故 $r_j^{-1}+|\lambda_j|r_j\le Cj^{-2}$。相应导数的模之和至多 $CA M\sum j^{-3}$，两个辅助点及补偿项至多 $CA(M+1)$。这些界均为 $O(\kappa)$，故可同时满足严格单调与斜率限制。

同频两余弦振幅的平方差为 $4A^2\lambda_j$，由式 (1)、(5) 及 $\Delta\beta=-2A^2$ 得

$$
\Delta b_g(p)=2A^2(1-E(q)),\qquad
\Delta B(p)=-2A^2 E(q).
$$

另一方面，$\cos(2\pi k_js)$ 的 $Y$ 响应等于 $qX_j/(1+qX_j)$。先用 $\sum\lambda_jr_j=0$，再用式 (5)，得

$$
\Delta Y=-2A\sum_j\frac{\lambda_jr_j}{1+qX_j}
=-2A(2\pi M)^2\frac{E(q)}q .
$$

零点按连续延拓取值。所有 $X_j\le C/n^2$，所以在整个窗口上 $|E|+|E/q|\le C_P(C_P/n^2)^{N-1}$。乘上上述多项式因子后，原始与比值两种数据差均至多 $\exp(-2n\log n+O_P(n))=o(\epsilon)$。然而

$$
|\Delta\beta|=|\Delta b_0|=2\kappa^2 n^{-4},\qquad
\Delta B_0=0 .
$$

任一固定有限速度的扩散阻力差也一致达到同阶。这完成了第 3 节上界的匹配，并展示了耗散重分配的具体机制。构造中的斜率是有界的，剖面可以完全单调。

## 5　剖面的上下界与实际移动浓度

### 5.1　上界

令 $f=g_1-g_2$，$r=\|f\|_2$，取 $p_j=P/2+jP/(2n)$，$0\le j\le n$。原始通量和比值两种误差模型均保证 $|\int e^{p_j s}f(s)ds|\le C_P\epsilon$。作变量变换

$$
z=e^{P s/(2n)},\qquad x=\frac{z-1}{e^{P/(2n)}-1}.
$$

$x$ 把 $[0,1]$ 映至自身，正逆导数均一致有界。$f(s(x))$ 具有统一 Lipschitz 常数。由 [Jackson 多项式逼近定理](https://www.pure.ed.ac.uk/ws/portalfiles/portal/19272609/Drucker_De_Wolk_2011_Quantum_Proofs_for_Classical_Theorems.pdf) 可取次数至多 $n$ 的 $Q_n$，使 $\|f-Q_n(x)\|_\infty\le C_P/n$。

这里也给出该逼近步骤的直接理由。将函数复合 $x=(1+\cos t)/2$，得到偶的周期 Lipschitz 函数。用归一化非负核 $[\sin(mt/2)/\sin(t/2)]^4$ 卷积，$m=\lfloor n/2\rfloor+1$。未归一化核的积分在 $[-\pi,\pi]$ 上为 $\asymp m^3$，由 $|t|\le1/m$ 的下界与 $C\min(m^4,|t|^{-4})$ 的上界得到。乘 $|t|$ 的积分至多 $Cm^2$，故误差为 $O(1/n)$。卷积为次数 $2m-2$ 以内的偶三角多项式，回到 $x$ 即得所需多项式。

因 $\|Q_n\|_\infty\le C_P$，其移位 Chebyshev 展开系数由余弦积分一致控制。$T_j(2x-1)$ 的幂系数绝对和由递推至多 $7^j$。代回 $x$ 得 $Q_n=\sum_{j=0}^n a_j z^j$，$\sum|a_j|\le(C_P n)^n$。故

$$
r^2\le\int_0^1 e^{P s/2}f^2ds
\le C_P r/n + C_P\epsilon(C_P n)^n .
$$

取 $n=\lfloor K/2\rfloor$，第二项为 $\epsilon^{1/2+o(1)}$，解二次不等式即得 $r\le C_P/K$。

### 5.2　可直接计算的下界

取偶数 $n\ge6$，令 $t=2s-1$，定义

$$
w_n(s)=\frac{(1-t^2)^{3/2}T_n(t)}{2(n+3)},\qquad
g_\pm=\ell\pm0.05w_n,\qquad\beta_\pm=0.006.
$$

$w_n$ 关于中点对称，端点为零。对 $T_n(\cos\theta)=\cos(n\theta)$ 求导可得 $|w_n'|\le[3|t|\sqrt{1-t^2}+n(1-t^2)]/(n+3)\le1$。代 $t=\cos\theta$，矩 $\int s^j w_n\,ds$ 正比于 $(1+\cos\theta)^j\sin^4\theta$ 的第 $n$ 阶余弦系数，故 $j<n-4$ 时为零。特别地，均值满足要求。另有

$$
\|w_n\|_2^2=\frac{1}{8(n+3)^2}\int_0^\pi
\sin^7\theta\,\cos^2(n\theta)\,d\theta\asymp n^{-2}.
$$

最后的积分由 $\cos^2(n\theta)=(1+\cos(2n\theta))/2$ 及分部积分趋于严格正常数。$w_n$ 非零谐波的系数为实数，$\ell$ 的为纯虚数，故全力速曲线精确相同。将 $e^{p(s-1/2)}$ 展开到 $n-5$ 次，用 $Z_c(p)\ge1$，得到

$$
\|\Delta Y\|_\infty\le
\frac{0.1}{2(n+3)}e^{P/2}\frac{(P/2)^{n-4}}{(n-4)!}.
$$

取靠近 $2K$ 的偶数，即使乘上 $P$ 也满足原始数据阈值，而 $\|\Delta g\|_2\ge c/K$。

### 5.3　从平衡剖面转到移动剖面

任意固定 $|p_*|\le P$，两剖面均值相同，故非零谐波足以给出

$$
\frac{2\pi}{\sqrt{P^2+4\pi^2}}\|\Delta g\|_2
\le \|\Delta C(\cdot,p_*)\|_2
\le\sqrt{1+\|e^{p_*s}/Z(p_*)\|_2^2}\,\|\Delta g\|_2 .
$$

左边用非零 Fourier 乘子的最小模，右边再用 Cauchy–Schwarz 控制均值 $\Delta Y$。因此固定速度移动层浓度在阻力坐标下同样为 $K^{-1}$ 阶。这个结论没有解决未知空间重参数化。至此定理一得证。


## 6　固定 24 个测点，四个目标都有精确双解

**定理二。** 在上述同一先验类中，取 $m$ 个不同的非零绝对速度，允许同时测正、负两个方向。在任意这样的固定有限设计上，原始 $F,J$ 的四个目标 $B_0,\beta,b_0,g$ 均满足 $\Omega_T(0)>0$。因先验有界，当 $\epsilon\downarrow0$ 时四个稳定模量均为 $\Theta(1)$，其中常数依赖测点。此处加入零速原始读数也没有帮助，因为 $F(0)=J(0)=0$。若直接提供精确 $B(0)$，结论对总量当然改变。

### 6.1　显式构造

本节用 $x=(p/(2\pi))^2$，实测节点为 $x_i>0$。取 $m+2$ 个互异正整数频率 $k$，记 $D_k=k^2$，构造

$$
H(x)=\frac{\prod_{i=1}^m(x-x_i)}{\prod_k(x+D_k)}
=\sum_k\frac{r_k}{x+D_k},\qquad
r_k=\frac{\prod_i(-D_k-x_i)}{\prod_{l\ne k}(D_l-D_k)} .
$$

比较无穷远的前两项得 $\sum r_k=0,\ \sum D_k r_k=-1$。取 $c>0$ 且 $cH(0)\ne1$。设 $M_f$ 为 $D_k+c/D_k$ 在所选频率上的算术平均，$f_k=D_k+c/D_k-M_f$。取

$$
g_\pm=\ell+\sum_k(\tau f_k\pm\alpha r_k)\cos(2\pi k s),\qquad
\beta_\pm=0.006\pm\alpha\tau.
$$

两个系数列都零和，取充分小的正 $\alpha,\tau$ 保证斜率与阻力范围。取差得

$$
\Delta Y=2\alpha xH(x),\qquad
\Delta B=2\alpha\tau\left(1+\sum_k\frac{D_k f_k r_k}{x+D_k}\right)
=2\alpha\tau(x^2+M_f x+c)H(x).
\qquad(6)
$$

末步将 $D_k f_k/(x+D_k)$ 除成 $D_k-x-M_f+(x^2+M_fx+c)/(x+D_k)$。故各实测点上两个原始通道完全相同，却有

$$
\Delta B_0=2\alpha\tau cH(0)\ne0,\quad
\Delta\beta=2\alpha\tau,\quad
\Delta b_0=2\alpha\tau[cH(0)-1]\ne0,\quad
\|\Delta g\|_2=\alpha\sqrt{2\sum_k r_k^2}>0 .
$$

所有等式来自多项式恒等式，不依赖浮点容差。对任一估计器，式 (2) 立即给出四个正下界。若误差服从同一加性高斯分布，两个参数诱导的整个读数分布相同，二者的均方根最坏误差也至少为目标差的一半。

### 6.2　代入前一篇的速度

以下各节固定 $P=22$，测点为

$$
p=\pm\{0.5,1,2,3,4,6,8,10,13,16,19,22\}.
$$

取 $k=1,\ldots,14$，$c=256$，$\alpha=0.025/\sum\omega_k|r_k|$，$\tau=0.025/\sum\omega_k|f_k|$。这使两部分的导数预算各为 0.025。高精度代入得

| $\Delta B_0$ | $\Delta\beta$ | $\Delta b_0$ | $\|\Delta g\|_2$ |
|---|---|---|---|
| $2.536\times10^{-33}$ | $4.302\times10^{-12}$ | $-4.302\times10^{-12}$ | $2.309\times10^{-4}$ |

总量差极小。这个例子只证明固定设计的无噪声歧义，不能从中推断实际仪器的误差。下面直接为现实噪声量级建立上下界。

## 7　同一噪声下的有限样本误差与模拟

### 7.1　确定性噪声，四个下界共用同一对模型

取 $w=2\pi$，$r(p)=w^2/(w^2+p^2)$，$g_\pm=\ell\pm A\sin(ws)$，$\beta_\pm=0.006\pm\Delta\beta/2$。取

$$
\Delta b_0=-2dA/\pi,\qquad
\Delta\beta=-\Delta b_0\frac{\sum_{p\in I}p^2 r(p)}{\sum_{p\in I}p^2}.
$$

$\Delta b_0$ 由斜坡与正弦的交叉项给出。所选 $\Delta\beta$ 使测点的力差平方和最小，且

$$
\Delta F=p(\Delta\beta+r(p)\Delta b_0),\qquad
\Delta J=\frac{2Aw p^2}{w^2+p^2},\qquad
\|\Delta g\|_2=\sqrt{2}A .
$$

取 $A=0.0068$，$Aw<0.05$。两数据中点所需的归一化噪声半径为 $0.0049379351<0.005$。在 0.5% 逐点误差上限，即 $|e_F|\le0.0009$、$|e_J|\le0.04$ 下，四个下界分别取 $|\Delta\beta+\Delta b_0|/2$、$|\Delta\beta|/2$、$|\Delta b_0|/2$ 及 $A/\sqrt2$。它们对任何反演算法成立。

### 7.2　确定性噪声，显式估计器给出上界

用 $B_{\mathrm{ev}}(p)$ 表示两向实测 $F/p$ 的平均，式 (4) 中也以此估计 $B$。记 $\delta_F=S_F\eta,\ \delta_J=S_J\eta$。

1. **总阻力。** $0\le B_0-B(p)\le b_0p^2/(w^2+p^2)$。由 $b_0=\tfrac12\int_0^1\int_0^1|g(s)-g(t)|^2ds\,dt\le0.15^2/12$，取 $p=3$，$a_B=0.15^2p^2/[24(w^2+p^2)]$。估计 $\widehat B_0=B_{\mathrm{ev}}(3)+a_B$ 的误差至多 $U_B=\delta_F/3+a_B$。
2. **结构阻力。** 式 (4) 非负尾项不超过 $0.05^2/(w^2+P^2)$。令 $a_s=0.05^2/[2(w^2+P^2)]$，取 $\widehat\beta=A_{\mathrm{obs}}(P)-a_s$，误差至多 $U_s=\delta_F/P+2d\delta_J/P^2+a_s$。
3. **扩散阻力。** $\widehat b_0=\widehat B_0-\widehat\beta$，误差至多 $U_B+U_s$。
4. **剖面。** 取 $\widehat g=\ell$。$h$ 为均值零的周期函数，所以由 Fourier 展开 $\|h\|_2\le\|h'\|_2/w\le0.05/w$。即便这个只用先验的估计器，其上界也仅为第 7.1 节下界的 1.66 倍以内。

代入即得文首页右列。所有估计器都有相同的 24 点数据可用，选用子集不会改变上界的有效性。数值上 $U_s<5.983\times10^{-5}$，而总阻力的下界超过 $1.827\times10^{-4}$。所以 **这套设计和噪声下结构阻力比总阻力更精确**，两者的最坏绝对误差至少差三倍。总阻力与扩散阻力的区间重叠，此处无法排序。

### 7.3　同样的测点，改为前一篇的独立高斯噪声

以 $\sigma$ 表示标准差占量程的比例，48 个读数的误差相互独立。沿用第 7.1 节模型族，另取 $A=0.002$，使多档噪声下的判别难度可见。计算均值差的标准化长度

$$
D^2=\sum_{p\in I}\left[\left(\frac{\Delta F}{S_F\sigma}\right)^2+
\left(\frac{\Delta J}{S_J\sigma}\right)^2\right].
$$

两模型等概率时，减去均值中点、逐通道标准化，再投影到标准化差向量的单位方向，得到 $N(\pm D/2,1)$，其余方向分布完全相同。因此最优误判率是 $e_*=\Phi(-D/2)$。每档模拟 100 000 次，用 48 维数据直接作似然比判别，随机种子 20261216。

| 标准差比例 | $D$ | 理论最优误判率 | 模拟误判率 |
|---|---|---|---|
| 0.1% | 10.570 | $6.28\times10^{-8}$ | 0 次 |
| 0.5% | 2.114 | 14.53% | 14.48% |
| 1% | 1.057 | 29.86% | 29.89% |
| 2% | 0.529 | 39.58% | 39.46% |

首行理论值用概率表示，10 万次试验不足以精确分辨。这里评估的是只有两个已知候选时的判别困难，不能直接把误判率当成参数相对误差。

**四个目标在高斯模型中的均方根界。** 记 $R_T^{\mathrm{rms}}=\inf_{\widehat T}\sup_{\theta\in\mathcal A}(\mathbb E_\theta\|\widehat T-T\|^2)^{1/2}$。两密度 $f_+,f_-$ 的重叠积分为 $\int\min(f_+,f_-)=2e_*$。将两个风险平均，并对每个数据值用两平方距离之和至少为 $\|\Delta T\|^2/2$，得到

$$
R_T^{\mathrm{rms}}\ge\frac{\|\Delta T\|}{2}\sqrt{2e_*}.
$$

第 7.2 节估计器仍适用。两向平均后随机部分的方差分别为 $v_B=(S_F\sigma)^2/18$，$v_s=[(S_F\sigma/P)^2+(2dS_J\sigma/P^2)^2]/2$。两套测点互异，随机部分独立。故前三个上界依次为 $\sqrt{v_B+a_B^2}$、$\sqrt{v_s+a_s^2}$、$\sqrt{v_B+v_s+(a_B+a_s)^2}$，剖面上界不变。

| 0.5% 独立高斯标准差 | 均方根下界 | 均方根上界 |
|---|---|---|
| $B_0$ | $2.897\times10^{-5}$ | $2.744\times10^{-4}$ |
| $\beta$ | $5.338\times10^{-6}$ | $3.130\times10^{-5}$ |
| $b_0$ | $3.431\times10^{-5}$ | $2.777\times10^{-4}$ |
| $g$ | $7.622\times10^{-4}$ | $7.958\times10^{-3}$ |

表中向外舍入。高斯模型中，结构阻力上界低于扩散阻力下界。结构和总量的界有重叠，不能把第 7.2 节的严格排序照搬至此。


## 8　高精度数值核验与适用边界

### 8.1　让四个目标共用一组连续观测阈值

固定 $P=22$ 和相同量程。每个 $\epsilon$ 分别用第 2、4、5 节的构造，检验整窗原始数据距离至多 $\epsilon$。每个目标允许有自己的最不利参数对，因为稳定模量对每个目标分别取上确界。结构与扩散共用一对，且其总量差恰为零。下表列的是可行双解之间的目标差，给出 $\Omega_T$ 的下界。若要转成单次噪声半径为 $\epsilon/2$ 的最坏误差下界，还应再除以二。

| $\epsilon$ | 三个构造的阶数 | $|\Delta B_0|$ | $|\Delta\beta|=|\Delta b_0|$ | $\|\Delta g\|_2$ |
|---|---|---|---|---|
| $10^{-40}$ | 10，11，92 | $1.555\times10^{-41}$ | $1.229\times10^{-13}$ | $2.516\times10^{-4}$ |
| $10^{-100}$ | 20，24，150 | $3.191\times10^{-101}$ | $5.425\times10^{-15}$ | $1.562\times10^{-4}$ |
| $10^{-200}$ | 33，44，232 | $5.318\times10^{-201}$ | $4.802\times10^{-16}$ | $1.017\times10^{-4}$ |
| $10^{-400}$ | 57，81，372 | $9.245\times10^{-401}$ | $4.182\times10^{-17}$ | $6.375\times10^{-5}$ |

![八档共同噪声下，分别将可行差距除以已证的渐近率，再乘图注中的固定倍率。曲线检验构造的尺度，有限区间的拟合不承担最优性证明。](scales.svg)

这些极低阈值专用于检查渐近构造及严重消去误差。计算采用 230 至 950 位十进制工作精度，剖面范数另用双精度 Gauss–Legendre 积分。三个构造在每档阈值下分别选择能满足数据上限的阶数，保持 $n$ 与 $K$ 同量级。例中特别取 $\kappa=3\times10^{-5}$。核验方式如下。

- **总量。** 检查两个部分分式恒等式，直接计算导数预算及零速差。$\|\Delta F\|_\infty\le S_F\epsilon$ 由 $|T_{2n-1}|\le1$ 保证。对通量差，$p^{4n-1}/\prod_k(p^2+d_k)$ 在所用正半窗递增，因为 $4n-1>2\sum_k P^2/(P^2+d_k)$。
- **分项。** 对照直接 Fourier 和与乘积余项，独立核验 $p=0.5,11,22$。全窗上力差由 $pE$ 控制，通量差由 $E/p$ 控制。后者在正半窗递增，因为 $2\sum_j d_{k_j}/(P^2+d_{k_j})>1$。另对上界滤波器检验权重和、零点与尾项。$m=4$ 时 $\max_k x_k|H(x_k)|$ 的采样值约 $4.05\times10^{-5}$，证明上界为 $6.33\times10^{-5}$，而权重绝对和已经达到 $1.90\times10^7$。因此该高阶公式用于证明时有效，实验中必须评估噪声放大。
- **剖面。** 用第 5.2 节指数余项控制全窗，另以修正 Bessel 函数计算窗端通量。令 $a=P/2$，利用 $\sin^4\theta=(3-4\cos2\theta+\cos4\theta)/8$。记 $W_n=\int_0^1 e^{P(s-1/2)}w_n(s)ds$，则

$$
W_n=\frac{\pi}{32(n+3)}
\left[3I_n(a)-2(I_{n-2}(a)+I_{n+2}(a))+
\frac{I_{n-4}(a)+I_{n+4}(a)}{2}\right].
$$

范数平方被积函数关于 $t$ 为 $2n+6$ 次多项式，$n+6$ 点求积在精确算术下足够。

### 8.2　三类可以推翻普遍排序的反例

**有限维且观测满秩。** 取 $g=\ell+u(\cos(2\pi s)-\cos(4\pi s))$，$u\in[0.001,0.002]$，$\beta$ 仍未知。导数预算不超过 $6\pi\times0.002<0.05$。任一固定非零速度下 $Y-Y_\ell$ 是 $u$ 乘非零常数 $q/(q+d_1)-q/(q+d_2)$。先由 $J$ 恢复 $u$，再由 $F$ 恢复 $\beta$，两步在该紧区间均 Lipschitz。$b_0=b_\ell(0)+u^2$。单独改变 $u$ 或 $\beta$ 一个 $c\epsilon$ 即得四个下界，故四者全为 $\Theta(\epsilon)$。这也是有限谐波反演结果依赖模型维数的原因。

**去掉统一光滑性与单调约束。** 仅保留浓度有界、解析、端点和均值固定。比较 $(0.006,\ell)$ 与

$$
g_n=\ell+0.04[\cos(2\pi n s)-\cos(4\pi n s)],\qquad
\beta_n=0.006-0.04^2 .
$$

每个剖面都解析。由余弦响应及式 (1)，两通道在任意固定窗口的数据差为 $O_P(n^{-2})$。然而 $|\Delta\beta|=|\Delta b_0|=0.04^2$，$\|\Delta g\|_2=0.04$，$\Delta B_0=0$。故即使连续观测，在此弱先验类上分项及剖面也没有统一趋零的稳定模量。此例同时放宽了两项限制，不能据此判定只保留单调性时的最优率。

**放宽先验后的有限噪声算例。** 用第 6 节的 14 个 $r_k$，令 $v=\sum r_k\cos(\omega_k s)/\sum|r_k|$。取第二组为 $(0.006,\ell)$，第一组为 $g_1=\ell+0.15v$，$\beta_1=0.006-0.15^2 b_v(22)$。浓度在 $[0.25,0.65]$ 内，允许多峰。全部训练通量相同，最大原始力差约 $0.0017434$，中点误差小于 $0.0009$。此时 $\Delta B_0\approx0.0002130$，$\Delta\beta\approx-0.0022714$，$\Delta b_0\approx0.0024844$。去掉斜率约束会显著放大可能的耗散分配差异。

### 8.3　结论边界与下一步实验

1. 若目标是零速总阻力，优先验证低速外推，并测量多个接近零速的双向点。若目标是结构阻力，高速端的双向通量能校正已知斜坡带来的交叉项。对固定设计重复测量可降低随机误差，式 (6) 的完全重合仍会保留。
2. 第 2、3、5 节上界实际只用了三组各 $O(K)$ 个速度点。取这三组测点的并集，四个目标即可在同一个随噪声加密的设计上达到连续窗的阶，连续窗下界也适用于该子集。该充分条件不要求仪器测量无穷多个速度。任意位置的 $O(K)$ 个点未必满足上界。
3. 已知 $\beta$ 时 $b_0=B_0-\beta$ 可直接恢复，两个分项同时未知是定理一的重要前提。速度尺度误差、额外耗散机制、未知端势、随速度变化的结构以及其他剖面范数都需要重新建立观测算子或常数。本文没有证明在这些改变下仍有相同指数。

## 9　与已有理论的联系及复现

[Bourguiba 与 Karoui 的有限双边 Laplace 算子谱分析](https://arxiv.org/abs/1804.05207) 给出了特征值超指数衰减的理论背景，解释了为什么高阶剖面信息很弱。[Butucea 与 Méziani 的二次泛函估计](https://arxiv.org/abs/0902.2309) 研究多项式噪声放大的高斯序列模型。本文的两个观测一个线性、一个二次，且有未知常数项，不能直接套用这两项工作的收敛率。Chebyshev 多项式采用 [NIST DLMF 的约定](https://dlmf.nist.gov/18.5.E1)。第 2 至 7 节给出了此模型的独立推导，尚未经同行评审，未作首创性判断。

**复现包。** 在仓库的 stability 目录依次运行 python check.py、python plot.py、python ../render.py stability/index.md。第一个脚本生成九份 CSV，第二个重画图，第三个将公式转成原生 MathML 并内嵌 SVG。已经生成的 HTML 可直接离线阅读。各文件与版本要求见[复现说明](https://github.com/Shucheng-Robotics/interface-mechanics/tree/main/stability)。全部算例为合成数据，数值检查可发现推导或实现错误，最优性来自上下界的解析证明。
