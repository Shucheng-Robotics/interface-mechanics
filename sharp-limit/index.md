# 从式（61）到非零锐界面极限

**有限变形下的匹配渐近展开、扩散阻力与两条独立检验**　·　[原文 DOI](https://doi.org/10.1016/j.jmps.2026.106887)　·　[正则层复算](../configurational-force/zh.html)　·　[计算脚本](check_limit.py)　·　[几何积分数据](surface-energy.csv)

> **先回答能否恢复。** 在均匀有界、光滑的原模型下，修正后的薄层式只给出退化的零面能极限。要使曲率项和有限迁移阻力都留下来，必须指定能量与耗散如何集中。下面选择一个具体的扩展模型。以微力方程的可解性和三维构型应力的弱极限分别计算，均得到 $[C_{nn}]+2H\gamma+\operatorname{div}_s\mathbf c=\beta V_\nu$，其中 $\mathbf c=-D_{S^2}\gamma$。得到的是 Gurtin 型相干界面的一个特例。第 8 节再放宽局部化学平衡，计算移动平层的扩散阻力何时进入锐界面动力学。第 9 节给出只用原守恒组分的变体。

本文的 $\varepsilon$ 仍代表 Wu 等文献的几何半厚度。为清楚区分原文边界和新增的弥散宽度，引入内层尺度 $\delta$，不在一开始就令两者相等。几何长度均以固定的宏观长度无量纲化。以下为形式匹配渐近分析，假定存在平滑匹配解，不给出偏微分方程的存在性、稳定性或误差界。

## 1　从（61）的精确几何开始

取原文（49）的 $\mathbf X=\mathbf p+\zeta\mathbf n_0$，法向从负侧指向正侧，$\zeta=d(\mathbf X,t)$ 为有符号距离。记 $\mathbf n=\mathbf n_0,\ V=V_\nu$，$\Pi=\mathbf I-\mathbf n\otimes\mathbf n$，$\mathbf h=-\operatorname{grad}_s\mathbf n$，$H=\operatorname{tr}\mathbf h/2$，$K=\det_T\mathbf h$。外法向球面满足 $H=-1/R$。$[a]=a^+-a^-$，所有张量和面积均在参考构形。

（61）的精确部分及附录（A.6）给出

$$
\begin{aligned}
dV_0&=G(\zeta)\,d\zeta\,dA_0,\qquad
G=1-2H\zeta+K\zeta^2,\\
\boldsymbol\Phi&=G(\Pi-\zeta\mathbf h)^{-1}_T
=\Pi-\zeta(2H\Pi-\mathbf h).
\end{aligned}
$$

体密度用 $G$ 积分，跨侧面的应力通量用 $\boldsymbol\Phi$ 积分。只要法向坐标单值、$G>0$，这两式都无需薄层近似。原（61）对常数 $1$ 的积分仍成立，困难在于用同一中点规则代表集中的物理量。

### 1.1　正则层的极限

若自由能、浓度、应力、耗散及相应导数有一致界，厚度积分皆为 $O(\varepsilon)$。此前对（96）的修正式为

$$
\begin{aligned}
f_{\mathrm{reg}}^*={}&[G C_{nn}]+\boldsymbol{\mathcal C}_{\mathrm{tan}}:\mathbf h
+\operatorname{div}_s\boldsymbol\tau^*\\
&-\boldsymbol\ell\cdot\mathfrak b_0-2\varepsilon\bar f'_{\mathrm{exp}}
+O(\varepsilon^2),\qquad
\boldsymbol\tau^*=-\Pi\mathcal P^T\boldsymbol\ell.
\end{aligned}
$$

这里 $\mathbf C=j_0\mathbf I-\mathbf F^T\mathbf P$，$j_0=f_0-\mu C$，$C_{nn}=\mathbf n\cdot\mathbf C\mathbf n$。以下先取一种可移动组分，$C$ 为原式 $C_i$，与粗体构型应力区分。若只看量级，唯一可能留下的项为 $[C_{nn}]$。进一步采用（31）、（43）、（45）及一致正则层，两个端面的层内构型牵引之差也是 $O(\varepsilon)$，故该跳跃也趋零。相同有界性下无法产生普遍的非零 $\gamma$ 或有限的结构阻力。

### 1.2　集中极限需要先积分后取极限

取 $z=\zeta/\delta$。为与两侧外解匹配，选 $\varepsilon\to0$、$\delta\to0$、$\varepsilon/\delta\to\infty$。例如 $\varepsilon=\sqrt{\delta}$。此时原来的两个端面作为匹配管的截面，真实剖面的尾部落在管内。若坚持 $\varepsilon=\delta$，积分区间永远是 $-1<z<1$，必须另给有限区间内层边值问题、端部功和匹配规则。仅更换变量无法得到整条实线上的剖面。

定义过剩量时扣除由分界面两侧外解延拓的分段体相基准 $a^{\mathrm{out}}$。设 $a^\delta-a^{\mathrm{out}}=\delta^{-1}a_{-1}(z)+r^\delta$，其中 $a_{-1}$ 可积且有足够矩，$r^\delta$ 在管内的积分趋零。则

$$
\int_{-\varepsilon}^{\varepsilon}G(a^\delta-a^{\mathrm{out}})\,d\zeta
\longrightarrow \int_{\mathbb R}a_{-1}(z)\,dz .
$$

若只算该奇异项，几何矩为 $m_0-2\delta Hm_1+\delta^2Km_2$，$m_k=\int z^ka_{-1}dz$，另有截断尾差。实际一阶还包括内层下一阶解和基准的变化。不能从 $m_1=0$ 单独判断整套理论二阶准确。

## 2　哪些假设要改，怎样使模型闭合

| 原文位置 | 处理 | 原因 |
|---|---|---|
| （49）、（61）、（A.6） | 保留几何及侧面映射 | 不涉及物理量的正则性 |
| （50）、（53）–（54） | 一般情形允许法向变形列随内坐标改变，切向主阶相干 | 线性厚向映射强制同一 $\boldsymbol\ell$，限制了两相法向伸长 |
| （61）–（66）、表 2 | 用过剩量的全剖面积分 | $\delta^{-1}$ 集中项不能用中点截断 |
| （17）、（32）、（38）、（44） | 增加序参量、梯度能、微应力功与结构耗散，扩展构型应力 | 原局部光滑模型没有提供选择剖面、面能及独立阻力的机制 |
| （27）、（30）、（39） | 保留体相守恒、机械平衡和扩散，允许外相有宏观梯度 | 若体相通量处处为零，同时要求稳态和 $[C]\ne0$，则 $V=0$ |
| （43）、（45）、（82） | 将人工端面换为与同一光滑场的匹配截面 | 跨界面势连续由法向迁移率与通量标度决定。总构型跳跃由整层积分给出 |
| （89）、（90）、（98）–（101） | 本例仅保留结构迁移的有限面耗散，另由守恒确定法向相对通量 | 有界扩散率与浓度不会自动产生有限面储存、面内扩散或跨层阻力 |

**必要性和选择。** 非零面能要求有非零的单位面积过剩能极限。有限阻力还需要能产生有限面耗散的机制。下述双阱与独立序参量是实现这两点的一组充分选择，也可以另建守恒密度梯度模型。具体的 $\gamma,\beta$ 不能只由原（61）识别。

### 2.1　一个有完整功率平衡的扩展

引入无量纲非守恒序参量 $\eta$，平衡值为 $0,1$。$C$ 仍是守恒组分。令 $\mathbf q=\nabla_0\eta$，$\mathbf m=\mathbf q/|\mathbf q|$，取

$$
\begin{aligned}
f_0^\delta&=f_0(\mathbf F,C,\eta)+\frac{W(\eta)}{\delta}+\delta A(\mathbf q),\\
A(\mathbf q)&=\tfrac12\lambda(\mathbf m)|\mathbf q|^2,\qquad
\boldsymbol\xi=\delta A_{\mathbf q},\\
\mathbf P&=\partial_{\mathbf F}f_0,\quad
\mu=\partial_C f_0,\qquad
\mathbf j_0=-D\nabla_0\mu .
\end{aligned}
$$

$W(0)=W(1)=0$，两端非退化极小，内部正。$\lambda>0$ 为光滑取向函数，取 $A$ 在非零梯度处一致凸，$A_{\mathbf q}(0)=0$。为便于说明，$f_0$ 无显式空间或时间依赖，$D$ 为有界且有正下界的标量，体力有界。原文的标量 $j_0$ 为巨势，粗体 $\mathbf j_0$ 为组分通量。

保留 $\dot C=-\operatorname{Div}\mathbf j_0$ 和 $\operatorname{Div}\mathbf P+\mathbf b_0=0$。另给微力方程

$$
\delta b(\eta,\mathbf m)\dot\eta=
\operatorname{Div}\boldsymbol\xi-\partial_\eta f_0-\delta^{-1}W'(\eta),\qquad b>0 .
$$

可先取常数 $b$，若取向相关则假定在无梯度区有合适延拓。对固定材料点求导得到

$$
\begin{aligned}
\dot f_0^\delta
&=\mathbf P:\dot{\mathbf F}
-\operatorname{Div}(\mu\mathbf j_0)
+\operatorname{Div}(\boldsymbol\xi\dot\eta)-d_0^\delta,\\
d_0^\delta
&=D|\nabla_0\mu|^2+\delta b\dot\eta^2\ge0.
\end{aligned}
$$

新增边界功为 $(\boldsymbol\xi\cdot\boldsymbol\nu_0)\dot\eta$。只在原文自由能里加梯度项、仍用（32）的旧边界功会漏项。由于 $\dot\eta=O(V/\delta)$，系数取 $\delta b$ 才在 $V=O(1)$ 且所选剖面下留下有限结构耗散。

## 3　内外展开和匹配条件

### 3.1　外解

在距界面为宏观距离的区域，取 $\eta^\delta=\eta_\pm+O(\delta)$，$\eta_-=0,\ \eta_+=1$，与 $\mathbf x^\pm,C^\pm,\mu^\pm$ 的常规外展开配套。假定外相无快速时间层。主阶满足

$$
\operatorname{Div}\mathbf P^\pm+\mathbf b_0^\pm=0,\qquad
\dot C^\pm=-\operatorname{Div}\mathbf j_0^\pm,\qquad
\mathbf j_0^\pm=-D^\pm\nabla_0\mu^\pm .
$$

$\mathbf P^\pm$、$\mu^\pm$ 分别在各井用 $f_0$ 的偏导给出。允许 $\eta$ 的外解在下一阶偏离井值，以平衡 $\partial_\eta f_0$。若两井处 $\partial_\eta f_0=0$，该偏移的首项为零。

### 3.2　内解

在固定 $z=d/\delta$ 的范围内，微分主项为 $\nabla_0=\delta^{-1}\mathbf n\partial_z+\operatorname{grad}_s+O(\delta)$，$\partial_t|_{\mathbf X}=-V\partial_z/\delta+O(1)$。曲率来自 $\operatorname{div}_s\mathbf n=-2H$。内解写为

$$
\begin{aligned}
\eta^\delta&=\phi(z,\mathbf n)+\delta\chi(z,\mathbf p,t)+\cdots,\\
\bar{\mathbf x}^\delta&=\mathfrak f(\mathbf p,t)+\delta\mathbf y_1(z,\mathbf p,t)+\cdots,\\
\bar C^\delta&=C_0(z,\mathbf p,t)+\delta C_1+\cdots,\qquad
\bar\mu^\delta=\mu_0+\delta\mu_1+\cdots,\\
\mathbf F_0&=\mathcal F+\mathbf a(z)\otimes\mathbf n,\qquad
\mathcal F=\operatorname{grad}_s\mathfrak f,\quad \mathbf a=\partial_z\mathbf y_1 .
\end{aligned}
$$

与外相匹配要求 $\phi(\pm\infty)=\eta_\pm$，$\phi_z(\pm\infty)=0$，$C_0(\pm\infty)=C^\pm|_\Gamma$，$\mathbf a(\pm\infty)=\mathbf F^\pm\mathbf n$。位移的首阶修正 $\mathbf y_1$ 在两端允许线性增长以匹配外解法向斜率。选 $\phi(0)=1/2$ 固定分界面。相干性给出 $[\mathbf F]\Pi=0$ 和 $[\dot{\mathbf x}]=-V[\mathbf F]\mathbf n$。

### 3.3　牵引、势与质量的主阶

机械平衡的 $\delta^{-1}$ 项给出 $\partial_z(\mathbf P_0\mathbf n)=0$，故 $\mathbf P_0\mathbf n=\mathbf T$，$[\mathbf P]\mathbf n=0$。扩散的 $\delta^{-2}$ 项给出 $\partial_z(D_0\partial_z\mu_0)=0$。匹配有限法向通量使常数为零，因而 $\mu_0$ 在层内为同一个值，$[\mu]=0$。再下一阶为

$$
\partial_z(j_{n,0}-VC_0)=0,\qquad
j_{n,0}=-D_0\partial_z\mu_1,\qquad
[\mathbf j_0]\cdot\mathbf n=V[C] .
$$

$\mu_1$ 的远场斜率要与外解 $\partial_n\mu^\pm$ 匹配。这里没有要求两端实际通量为零。若 $D$ 按 $\delta$ 缩小，则上述主阶重排，可能有有限 $[\mu]$，不再属于当前等势极限。

给定 $\mathcal F,\mathbf T,\mu_0,\eta$ 时，假定代数关系 $\mathbf P_0\mathbf n=\mathbf T$、$\partial_C f_0=\mu_0$ 选出光滑稳定的 $\mathbf a,C_0$ 分支，且变形保向。无需假设两相法向伸长相等。

## 4　微力方程的可解性给出迁移条件

### 4.1　主阶剖面、面能和有限阻力

设剖面单调增加，$D_{S^2}$ 为对单位法向的球面导数。固定位置、法向后，记 $\lambda=\lambda(\mathbf n)$、$\mathbf d_\lambda=D_{S^2}\lambda/2$。由于 $A_{\mathbf q}(\mathbf n)=\lambda\mathbf n+\mathbf d_\lambda$，微力方程的 $\delta^{-1}$ 项为

$$
\lambda\phi_{zz}=W'(\phi),\qquad
\frac{\lambda}{2}\phi_z^2=W(\phi) .
$$

第二式来自乘 $\phi_z$ 后积分及两端匹配。记 $I=\int_{\mathbb R}\phi_z^2\,dz$，$\sigma_W=\int_0^1\sqrt{2W(s)}\,ds$，则

$$
\begin{aligned}
I&=\sigma_W/\sqrt{\lambda},\\
\gamma(\mathbf n)&=\int_{\mathbb R}
\left(W(\phi)+\tfrac{\lambda}{2}\phi_z^2\right)dz
=\lambda I=\sqrt{\lambda}\,\sigma_W,\\
\beta(\mathbf n)&=\int_{\mathbb R}b(\phi,\mathbf n)\phi_z^2\,dz,\qquad
\mathbf c=-I\mathbf d_\lambda=-D_{S^2}\gamma .
\end{aligned}
$$

由（61），$G(\delta z)\to1$，上述 $\gamma$ 正是单位参考中面面积上的奇异过剩能。由于层内化学势梯度和通量在此标度下有界，普通扩散的面耗散趋零。结构耗散满足 $\int G\delta b\dot\eta^2\,d\zeta\to\beta V^2$。这解释了为什么本例中的迁移阻力来自序参量弛豫。它与移动平层中仅由扩散给出的 $b_{\mathrm{diff}}$ 来源不同。

### 4.2　下一阶的取向和曲率项

写 $\mathcal L=\lambda\partial_{zz}-W''(\phi)$。对固定内坐标 $z$ 求切向导数。由 $A$ 的二次齐次性，$A_{\mathbf q\mathbf q}(\mathbf n)\mathbf n=A_{\mathbf q}(\mathbf n)$，故

$$
\begin{aligned}
\boldsymbol\xi_0&=\phi_z(\lambda\mathbf n+\mathbf d_\lambda),\\
\boldsymbol\xi_1&=A_{\mathbf q\mathbf q}(\mathbf n)
(\chi_z\mathbf n+\operatorname{grad}_s\phi),\\
\operatorname{Div}\boldsymbol\xi
&=\frac{\lambda}{\delta}\phi_{zz}
+\lambda\chi_{zz}-2H\lambda\phi_z\\
&\quad+2\mathbf d_\lambda\cdot\operatorname{grad}_s\phi_z
+\phi_z\operatorname{div}_s\mathbf d_\lambda+O(\delta).
\end{aligned}
$$

因子 2 很重要。一个切向梯度来自 $\operatorname{div}_s\boldsymbol\xi_0$，另一个来自 $\partial_z(\boldsymbol\xi_1\cdot\mathbf n)$。在曲面上漏掉后者会影响取向项。代回得到 $O(1)$ 方程

$$
-bV\phi_z=\mathcal L\chi-\partial_\eta f_0-2H\lambda\phi_z
+2\mathbf d_\lambda\cdot\operatorname{grad}_s\phi_z
+\phi_z\operatorname{div}_s\mathbf d_\lambda .
$$

主阶方程对 $z$ 微分给出 $\mathcal L\phi_z=0$。两端匹配使分部积分边界项 $\lambda[\chi_z\phi_z-\chi\phi_{zz}]_{-\infty}^{+\infty}$ 为零。乘以 $\phi_z$ 并沿 $z$ 积分，得到平移零模的可解性条件

$$
-\beta V=-\int_{\mathbb R}\partial_\eta f_0\,\phi_z\,dz
-2H\gamma+\operatorname{div}_s(I\mathbf d_\lambda).
$$

### 4.3　为什么弹性项恰好成为原文的构型跳跃

内层主阶 $C_{nn,0}=f_0-\mu_0 C_0-\mathbf a\cdot\mathbf T$。因为 $\mathcal F,\mathbf T,\mu_0$ 对 $z$ 恒定，逐项求导得

$$
\begin{aligned}
\partial_z C_{nn,0}
&=\mathbf T\cdot\partial_z\mathbf a+\mu_0\partial_z C_0
+\partial_\eta f_0\,\phi_z
-\mu_0\partial_z C_0-\partial_z\mathbf a\cdot\mathbf T\\
&=\partial_\eta f_0\,\phi_z .
\end{aligned}
$$

这一步保留有限变形，使用的是法向牵引恒定。由两端匹配，积分即 $[C_{nn}]$。取 $\mathbf c=-I\mathbf d_\lambda$，故

$$
\boxed{[C_{nn}]+2H\gamma+\operatorname{div}_s\mathbf c=\beta V_\nu .}
\qquad(\mathrm{M})
$$

这给出了在当前扩展模型中由微力平衡独立推得的界面法向驱动力。

## 5　用三维构型应力独立复核

### 5.1　先积分的版本可以保留，正则中点公式不能直接套用

定义包含序参量微应力的构型应力

$$
\mathbf C^\delta=(f_0^\delta-\mu C)\mathbf I
-\mathbf F^T\mathbf P-\nabla_0\eta\otimes\boldsymbol\xi .
$$

直接取散度，$\nabla_0\mathbf F$ 项由相容性消去，梯度能中二阶导数与最后一个张量散度的对应项消去，余下

$$
\operatorname{Div}\mathbf C^\delta
=-C\nabla_0\mu+\mathbf F^T\mathbf b_0
-\delta b\dot\eta\,\nabla_0\eta .
$$

设 $\mathcal E^\delta=\int_{-\varepsilon}^{\varepsilon}\mathbf C^\delta\boldsymbol\Phi\,d\zeta$。从（61）和侧面映射对任意面片用散度定理，得到

$$
[G\mathbf C^\delta]\mathbf n+\operatorname{div}_s\mathcal E^\delta
=\int_{-\varepsilon}^{\varepsilon}G\operatorname{Div}\mathbf C^\delta\,d\zeta .
$$

此处方括号是匹配管两端相减。取管宽使奇异尾项在端面趋零，如第 1 节的选择配合指数衰减剖面，并假定外解匹配余项足够小。右侧前两项有界因而趋零。最后一项由 $\dot\eta\sim-V\phi_z/\delta$ 和 $\nabla_0\eta\sim\phi_z\mathbf n/\delta$ 给出 $+\beta V\mathbf n$。

### 5.2　面构型应力的法向与切向投影

用主阶等分关系，

$$
\begin{aligned}
\lim_{\delta\to0}\delta\mathbf C^\delta
&=\phi_z^2\left[\lambda\mathbf I-\mathbf n\otimes
(\lambda\mathbf n+\mathbf d_\lambda)\right]\\
&=\phi_z^2(\lambda\Pi-\mathbf n\otimes\mathbf d_\lambda).
\end{aligned}
$$

该奇异应力右乘 $\mathbf n$ 为零。$\boldsymbol\Phi(\delta z)\to\Pi$，故其厚度合量为

$$
\boldsymbol{\mathcal C}
=\gamma\Pi+\mathbf n\otimes\mathbf c,\qquad
\mathbf c=-D_{S^2}\gamma,\qquad
\boldsymbol{\mathcal C}^T\mathbf n=\mathbf c .
$$

现在得到整个矢量平衡

$$
\boxed{[\mathbf C]\mathbf n+\operatorname{div}_s\boldsymbol{\mathcal C}
-\beta V_\nu\mathbf n=0 .}
\qquad(\mathrm{G})
$$

法向投影为（M）。切向也相容，因为 $\Pi[\mathbf C]\mathbf n=-\mathcal F^T[\mathbf P]\mathbf n=0$，而

$$
\Pi\operatorname{div}_s\boldsymbol{\mathcal C}
=\operatorname{grad}_s\gamma-\mathbf h\mathbf c=0.
$$

这里 $\operatorname{grad}_s\gamma=-\mathbf h D_{S^2}\gamma$。对面片边缘的切向外余法线 $\boldsymbol\omega_0$，法向构型牵引为 $\mathbf n(\mathbf c\cdot\boldsymbol\omega_0)$，与法向标量平衡中的散度来自同一个面应力。

### 5.3　这对前次修正式意味着什么

| 前次正则层修正式中的量 | 此处的极限 | 能否直接使用原代数式 |
|---|---|---|
| $[GC_{nn}]$ | $[C_{nn}]$ | 可以，端面取在匹配区，保留完整面积因子到积分结束 |
| $\boldsymbol{\mathcal C}_{\mathrm{tan}}:\mathbf h$ | $2H\gamma$ | 保留投影结构。必须先算完整奇异应力的厚度合量 |
| $\operatorname{div}_s\boldsymbol\tau^*$ | $\operatorname{div}_s(-D_{S^2}\gamma)$ | 原机械剪切 $-\Pi\mathcal P^T\boldsymbol\ell$ 对有界应力趋零。新增剪切由微应力产生 |
| 面体力和显式材料非均匀性 | 0 | 本例体力有界且材料无显式位置依赖 |
| 迁移阻力 | $g=-\beta V_\nu$ | 由结构耗散积分得到，不能再重复添加相同的 $-V_\nu/M_\nu$ |

例如，直接把 $\gamma$ 代入前次公式、仍用纯机械的 $\boldsymbol\tau^*$，各向同性情形可能碰巧得到正确的曲率项。取向相关时会漏掉 $\operatorname{div}_s\mathbf c$。因此可以保留的是从三维应力到面应力的**投影和平衡结构**，其局部能量、微应力和厚度积分必须随模型更新。

## 6　与 Gurtin 经典理论对照

取相干、局部化学平衡、无面质量储存、无额外面内扩散、无外加集中构型力、取向相关面能和线性法向阻力的锐界面。把曲率和跳跃统一到本文约定，得到

$$
\begin{aligned}
[\mathbf F]\Pi&=0,\qquad [\mathbf P]\mathbf n=0,\qquad [\mu]=0,\\
[\mathbf j_0]\cdot\mathbf n&=V_\nu[C],\\
[\mathbf C]\mathbf n+\operatorname{div}_s\boldsymbol{\mathcal C}
+\mathbf g+\mathbf e&=0,\qquad
\mathbf g=-\beta V_\nu\mathbf n,\qquad \mathbf e=0 .
\end{aligned}
$$

若 $\beta>0$，则 $M_\nu=1/\beta$。$\gamma$ 为常数时有 $[C_{nn}]+2H\gamma=\beta V_\nu$。若改为无耗散相变标度 $\beta=0$，该式给出局部构型平衡，速度还需与扩散和质量守恒联立确定。

**小应变比较。** 若 $\mathbf F=\mathbf I+\nabla_0\mathbf u$，两侧牵引相同，$[(\mathbf F\mathbf n)\cdot\mathbf T]=[\partial_n\mathbf u]\cdot\mathbf T$。在线性化应力精度下，这正是相干界面发生法向位移时的弹性功跳跃。本文保留有限变形 Eshelby 记号，不将小应变文献的每个体相张量直接辨认为同一张量。

**文献定位。** [Fried 与 Gurtin（1999）的期刊摘要](https://link.springer.com/article/10.1023/A%3A1004535408168)明确讨论原子密度、弹性及构型平衡的形式薄层极限。可对照作者公开的同题技术稿[式（3.29）–（3.31）](https://www.ideals.illinois.edu/items/120470/bitstreams/394554/data.pdf#page=26)、[式（3.53）–（3.55）](https://www.ideals.illinois.edu/items/120470/bitstreams/394554/data.pdf#page=31)及[式（5.78）](https://www.ideals.illinois.edu/items/120470/bitstreams/394554/data.pdf#page=50)。本稿新增非守恒 $\eta$，与该文守恒原子密度模型的变量和时间标度不同。序参量、微力与取向剪切的匹配渐近路径可另参阅 [Fried 与 Gurtin（1996）](https://doi.org/10.1016/0167-2789(95)00121-2) 及 [Fried 与 Grach（1997）](https://link.springer.com/article/10.1007/s002050050045)。以下计算使用本稿自行规定的能量归一化。

## 7　计算检验和可证伪的预测

### 7.1　完整剖面与式（61）中点规则

取 $W(\eta)=\eta^2(1-\eta)^2/2$，单调解和积分为

$$
\phi(z)=\frac{1}{1+\exp(-z/\sqrt\lambda)},\qquad
\gamma=\frac{\sqrt\lambda}{6},\qquad
\beta=\frac{b}{6\sqrt\lambda}\quad (b\ \text{为常数}) .
$$

当 $\lambda=1$，完整过剩能积分为 $1/6$。若把半厚度和剖面尺度直接等同，即 $\varepsilon=\delta$，只在 $-1<z<1$ 内积分为 $0.10730544$，该区间的中点估计为 $2\delta f_{\mathrm{ex}}^\delta(0)=1/8$。后两数不同，且均与完整积分不同。固定这个尺度比，$\delta$ 再小也不会消除截断尾部和求积两类误差。若改用匹配管 $\varepsilon=\sqrt{\delta}$，中点估计反而随 $\varepsilon/\delta$ 增大而发散。

取 $R=2$，$G=(1+\delta z/R)^2$，将给定的平面主阶剖面在球形匹配管中积分。程序输出如下。

| $\delta$ | 积分面能 | 对 $1/6$ 的绝对差 | 观测阶 |
|---:|---:|---:|---:|
| 0.010000 | 0.1666720391 | $5.3724\times10^{-6}$ | — |
| 0.005000 | 0.1666680103 | $1.3436\times10^{-6}$ | 1.99945 |
| 0.002500 | 0.1666670026 | $3.3590\times10^{-7}$ | 2.00000 |
| 0.001250 | 0.1666667506 | $8.3976\times10^{-8}$ | 2.00000 |
| 0.000625 | 0.1666666877 | $2.0994\times10^{-8}$ | 2.00000 |

偶对称能量密度使线性几何矩为零，留下二次几何修正。表中二阶只验证这个剖面的面积权重积分，不测量演化方程的解误差。

### 7.2　曲率符号和各向异性剪切

在 $[C_{nn}]=0$ 的各向同性基准下，外法向球面 $V_\nu=-2\lambda/(bR)$。$R=2,\lambda=b=1$ 时为 $-1$，方向指向收缩，与降低界面能一致。此处比较局部速度，外部物质供给仍需满足 Stefan 条件。

再取 $A(\mathbf q)=\mathbf q^T\mathbf B\mathbf q/2$，$\mathbf B=\operatorname{diag}(1,2,4)$，$\lambda=\mathbf n^T\mathbf B\mathbf n$，$\mathbf n=(1,2,2)/3$，$R=2,b=1$。用两条切线对积分得到的 $\mathbf c$ 作中心差分，并与解析曲率刚度比较，

$$
2H\gamma+\operatorname{div}_s\mathbf c
=-\frac{\operatorname{tr}\mathbf B-|\mathbf B\mathbf n|^2/\lambda}{6R\sqrt\lambda}.
$$

| 项 | 数值 |
|---|---:|
| $2H\gamma$ | $-0.27777778$ |
| $\operatorname{div}_s\mathbf c$ | $+0.08977778$ |
| 总曲率力 | $-0.18800000$ |
| $\beta$ | $0.10000000$ |
| $[C_{nn}]=0$ 时的 $V_\nu$ | $-1.88000000$ |

若漏掉新增剪切，速度会变成 $-2.77777778$。这是区分纯机械修正式与扩展公式的直接检验。差分与解析总力的绝对差约 $4.5\times10^{-12}$。

### 7.3　有限变形弹性跳跃的独立检验

取 $\mathbf n=\mathbf e_3$，$s(\eta)=\eta^2(3-2\eta)$，$k=1+s,\ r=1+0.4s$，$f_0=k\mathbf F:\mathbf F/2+a(C-r)^2/2$。给定 $a=2,\mu_0=0.5,\mathbf T=\mathbf e_3$。选 $\mathbf F_0=\operatorname{diag}(1,1,1/k)$、$C_0=r+\mu_0/a$，则切向变形相同，法向伸长从 $1$ 到 $1/2$。牵引和势恒定。

端值直接计算 $[C_{nn}]=1.05$。用内层积分 $\int\partial_\eta f_0\,\phi_z\,dz$ 独立得到 $1.05$，双精度绝对差小于 $10^{-12}$。这说明取消一般情形下（50）对厚向伸长的限制并不破坏法向功的匹配。

**复现与界限。** 在本目录运行 `python check_limit.py`，依赖 NumPy、SciPy。前 11 项检验对应本节，几何积分写入 [surface-energy.csv](surface-energy.csv)。这些算例检验主阶剖面、曲面散度和局部投影。尚未求解完整的时间演化、外相边值问题或证明解收敛。

## 8　移动平层的系数怎样进入锐界面方程

[移动平层的有限厚度推导](../moving-planar-layer/index.html)给出了以 $1/D$ 为权重的三个阻力矩。第 3 节取 $D$ 有正下界，浓度与速度有界，因此三个矩都趋零。此时即使平层在固定厚度下有阻力，它对极限的直接贡献仍为零。下面保留第 2 节的能量和微力方程，只改法向输运的标度。

### 8.1　把单位面积扩散阻力保持为有限值

为简单起见，选标量迁移率，取

$$
\frac1{D^\delta}=\frac1{D_{\mathrm{bulk}}}+\frac{r(\eta)}{\delta},
\qquad
r\ge0,\quad r(0)=r(1)=r'(0)=r'(1)=0.
$$

$D_{\mathrm{bulk}}$ 有上下正界，$r(\phi)$ 对 $z$ 可积，且积分严格为正。两井的条件使 $O(\delta)$ 的外相偏移不改变主阶体相输运。假定 $C_0$、法向通量和切向势梯度有界，无额外面储存或奇异面内通量。质量守恒仍给 $J=j_{n,0}-VC_0$ 与 $z$ 无关。势的法向导数现在可能达到 $O(\delta^{-1})$，因此

$$
\partial_z\mu_0=-r(\phi)(J+VC_0),\qquad
R_k=\int_{\mathbb R}r(\phi)C_0^k\,dz,\qquad
-[\mu]=R_0J+R_1V .
$$

即使两端指定 $[\mu]=0$，内部也可以有非恒定的 $\mu_0$。第 4.3 节须保留势变化的一项。令 $\mathscr F=[C_{nn}]+2H\gamma+\operatorname{div}_s\mathbf c$，则

$$
\begin{aligned}
\partial_z C_{nn,0}&=\partial_\eta f_0\,\phi_z-C_0\partial_z\mu_0,\\
\int\partial_\eta f_0\,\phi_z\,dz
&=[C_{nn}]+\int C_0\partial_z\mu_0\,dz
=[C_{nn}]-R_1J-R_2V,\\
\mathscr F&=R_1J+(\beta+R_2)V .
\end{aligned}
$$

最后一行也可从第 5 节重新积分得到，因为 $-C\nabla_0\mu$ 的法向积分不再消失。$[C_{nn}]$ 由两侧各自的 $\mu^\pm$ 计算，不能在 $[\mu C]$ 中擅自用同一化学势。消去 $J$，记 $C_*=R_1/R_0$，得到

$$
\boxed{\begin{aligned}
J&=-[\mu]/R_0-C_*V,\\
\mathscr F+C_*[\mu]&=(\beta+b_{\mathrm{diff}})V,\qquad
b_{\mathrm{diff}}=R_2-R_1^2/R_0 .
\end{aligned}}
$$

按功率检查符号，

$$
\mathscr F V-[\mu]J=
\beta V^2+\int_{\mathbb R}r(\phi)(J+VC_0)^2 dz
=(\beta+b_{\mathrm{diff}})V^2+\frac{[\mu]^2}{R_0}\ge0 .
$$

所以在这组标度下，结构阻力与扩散阻力都进入法向动力学。$R_0=0$ 时应直接回到第 3–6 节，不能将零代入这里的分母。对于有限驱动，上式是由实际剖面计算的关系，仍需联立求解 $\partial_C f_0=\mu_0$ 和 $\mathbf P_0\mathbf n=\mathbf T$。

### 8.2　算例，独立求解内层势来验证系数

取平面，无弹性差异，第 7.1 节的 $W$，$\lambda=b=1$。令 $u=\phi(z)$，$S(u)=3u^2-2u^3$，选择

$$
r(u)=6u^2(1-u)^2,\qquad
f_0(C,\eta)=\tfrac12(C-1-\eta)^2+Q S(\eta),
\qquad \mu^-=\mu^+=0 .
$$

$Q$ 是两相自由能的偏置，$[C_{nn}]=Q$。无驱动时 $C_{\mathrm{eq}}=1+u$。因 $u_z=u(1-u)$，有 $r\,dz=6u(1-u)du=dS$。平衡剖面给出

$$
(R_0,R_1,R_2)=\left(1,\tfrac32,\tfrac{23}{10}\right),
\qquad \frac{Q}{V}\longrightarrow
\underbrace{\tfrac16}_{\beta}+\underbrace{\tfrac1{20}}_{b_{\mathrm{diff}}}
=\frac{13}{60}.
$$

因而在两端等势的低速实验中，有效迁移率为 $60/13$。有限厚度平层的线性参考分布给出 $1/12$，这里的 $1/20$ 来自另一种阻力权重，两者没有普适性。

为独立计算有限速度，给定 $V$，用 $C_0=1+u+\mu_0$ 代入输运方程。积分因子为 $\exp(VS)$，两端势为零给出

$$
\begin{aligned}
J&=-V\frac{\int_0^1 e^{VS(t)}(1+t)S'(t)\,dt}
{\int_0^1 e^{VS(t)}S'(t)\,dt},\\
\mu_0(u)&=-e^{-VS(u)}\int_0^u e^{VS(t)}
\big(J+V(1+t)\big)S'(t)\,dt ,\\
Q&=\beta V+\int_0^1\mu_0(u)\,du .
\end{aligned}
$$

最后一式直接从微力投影 $\int_0^1[-\mu_0(u)+Q S'(u)]du=\beta V$ 得到，计算中没有把 $13/60$ 当成输入。再将求出的 $C_0$ 代回三项阻力矩，逐项复核相对通量、力与总功率。

| $V$ | $J$ | $\mu_0(1/2)$ | $Q/V$ | 与 $13/60$ 的绝对差 |
|---:|---:|---:|---:|---:|
| 1 | −1.56329755 | 0.09191245 | 0.215946053 | $7.21\times10^{-4}$ |
| 0.1 | −0.15064276 | 0.00937312 | 0.216659294 | $7.37\times10^{-6}$ |
| 0.01 | −0.01500643 | 0.00093750 | 0.216666593 | $7.37\times10^{-8}$ |
| 0.001 | −0.00150006 | 0.00009375 | 0.216666666 | $7.37\times10^{-10}$ |

[计算数据](transport-limit.csv)与[程序](check_limit.py)一并保留。该内层解要求体相提供 $j_n^\pm=J+VC^\pm$，所列结果是局部界面条件。给定某一宏观几何和边界条件后，外解能否持续提供这些通量还要另算。

## 9　若只允许原文的守恒浓度作为相变量

也可去掉独立的 $\eta$。以下作为第 2 节闭合方式的替代。令 $C$ 已无量纲化，$W(C)$ 的两个固定井为 $C_-<C_+$，取

$$
\begin{aligned}
f_0^\delta&=f_0(\mathbf F,C)+W(C)/\delta+\delta A(\nabla_0 C),\\
\boldsymbol\xi&=\delta A_{\mathbf q}(\nabla_0 C),\\
\mu&=\partial_C f_0+W'(C)/\delta-\operatorname{Div}\boldsymbol\xi
+\delta b\,\dot C,\quad
\dot C=-\operatorname{Div}\mathbf j_0,\quad
\mathbf j_0=-D^\delta\nabla_0\mu .
\end{aligned}
$$

此处 $b\ge0$ 可为零。化学势成为含空间导数的变分化学势，可选的最后一项提供黏性耗散。第 2.1 节能量率的边界功改为 $(\boldsymbol\xi\cdot\boldsymbol\nu_0)\dot C$，体耗散为 $D^\delta|\nabla_0\mu|^2+\delta b\dot C^2$。采用第 8 节的集中阻力时，需让 $r(C)$ 在实际浓度井处二阶消失。

假定 $\mu$ 有界。外解主阶浓度固定为 $C_\pm$，下一阶 $C_1^\pm=(\mu^\pm-\partial_C f_0^\pm)/W''(C_\pm)$。若无体源，主阶外场满足 $\operatorname{Div}\mathbf j_0^\pm=0$。匹配条件仍需 $[\mathbf j_0]\cdot\mathbf n=V[C]$。内层以 $C^\delta=\phi+\delta\chi+\cdots$ 替代 $\eta^\delta$，主阶为 $\lambda\phi_{zz}=W'(\phi)$。第 4 节的 $\sigma_W$ 现积分于 $C_-$ 到 $C_+$。下一阶与第 4.2 节相同，只需将其中的 $\partial_\eta f_0$ 换成 $\partial_C f_0-\mu_0$。投影时有

$$
\int_{\mathbb R}(\partial_C f_0-\mu_0)\phi_z\,dz
=[C_{nn}]+\int_{\mathbb R}\phi\,\partial_z\mu_0\,dz .
$$

这是由 $\partial_z(f_0-\mu_0\phi-\mathbf a\cdot\mathbf T)$ 直接积分得到。等势时恢复（M），有集中阻力时恢复第 8.1 节耦合式，此时矩中的 $C_0=\phi$。无黏性且扩散率有正下界时，$\beta=0$，得到 $\mathscr F=0$，界面速度仍由外相输运与守恒条件决定。

**选择的代价。** 单场方案沿用守恒浓度和质量方程，需改写原来的局部自由能、化学势和边界功，且会把主阶外相浓度锁在两井。若需要描述同一晶相内独立可变的溶解度，前述 $\eta,C$ 双场方案更灵活。两条路径都说明了从原文几何式到非零锐界面方程还缺哪些物理输入。

**复核范围。** 程序共执行 32 项检查，覆盖第 7、8 节的例子。第 9 节给出形式推导，未把单场变体作为另一个数值边值问题求解。
