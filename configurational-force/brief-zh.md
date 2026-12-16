# 式（93）的构型驱动力与一阶修正

::: lead
我想请教一个有限厚度问题。按式（93），均匀固体中的假想球面受到 $8\varepsilon Hq$ 的驱动力。我从附录 A.4 重新计算机械功，区分了两种速度和两种厚向导数。由此得到的候选式在同一算例中给出零，也通过了另外两项检验。
:::

<nav aria-label="阅读顺序">
<a href="#why"><b>01</b> 问题在哪里</a>
<a href="#how"><b>02</b> 如何修正</a>
<a href="#results"><b>03</b> 结果与边界</a>
</nav>

::: {#why .part}

## [01　WHY]{.step} 为什么均匀固体能检验式（93）？

::: setup
![球层截面。中面半径 R，厚度 2ε，法向指向球外。](sphere.svg){.sphere}

固定外边界位移，在物体内部标出半径为 $R$、厚度为 $2\varepsilon\ll R$ 的球层。层内外材料、浓度和体巨势密度 $j_0$ 相同，无体力和额外界面能。取恒等变形和均匀静水应力

$$\mathbf F=\mathbf I,\qquad \mathbf P=q\mathbf I,\qquad q\ne0.$$

$q$ 是带符号的应力分量。改变 $R$ 只改变分区，所有材料点的位置和储能密度都不变。因此，**与这个虚拟位移共轭的驱动力应为零**。
:::

### 直接代入原式

取外法向 $\mathbf n=\mathbf n_0$，按原文约定 $H=-1/R$。在第 21 页式（93）中，两侧状态相同，$[\mathbf C]=0$。球面上 $\widehat{\mathbf h}=0$。层内没有显式材料梯度。五项中只剩下两项。

::: term
**第 2 项 · 面散度**　记 $\Pi$ 为切平面投影。式（92）给出 $\mathcal C_{\mathrm{tan}}=2\varepsilon(j_0-q)\Pi$。脚注 6 给出 $\operatorname{div}(\varphi\Pi)\cdot\mathbf n=2H\varphi$。

::: line
$\operatorname{div}\mathcal C_{\mathrm{tan}}\cdot\mathbf n$ $=4\varepsilon H(j_0-q)$
:::
:::

::: term
**第 4 项 · 两端面积差**　按三维全收缩理解，$\mathbf F:\mathbf P=\mathbf I:q\mathbf I=3q$。

::: line
$-4\varepsilon H\langle j_0-\mathbf F:\mathbf P\rangle$ $=-4\varepsilon H(j_0-3q)$
:::
:::

::: result
两项中的 $j_0$ 抵消，应力项给出 $(-4+12)\varepsilon Hq$。

::: total
$f_{\mathrm{conf}}^{(93)}=8\varepsilon Hq$ $=-8\varepsilon q/R\ne 0.$
:::
:::

**为什么这个余量重要？** 它与论文保留的厚度修正同为一阶。若采用式（90），它将给出 $8M_\nu\varepsilon Hq$ 的法向速度。即使余量随厚度趋零，这个有限厚度的预测仍需解释。以上代入可独立核对，无需先接受下文的修正式。

<details>
<summary>核对式（92）和力平衡式（74）</summary>

令 $\Pi=\mathbf I-\mathbf n\otimes\mathbf n$ 为切平面投影。由式（54）、式（63）后的定义及式（71），面变形梯度 $\mathcal F=\Pi$，面巨势密度 $\mathfrak j_0=2\varepsilon j_0$，面应力 $\mathcal P=2\varepsilon q\mathbf I$。代入式（92）得

$$\mathcal C_{\mathrm{tan}}=(\mathfrak j_0\Pi-\mathcal F^T\mathcal P)\Pi=2\varepsilon(j_0-q)\Pi.$$

由式（52）后的散度约定，$\operatorname{div}(\mathcal P\Pi)=4\varepsilon Hq\mathbf n$，恰与式（74）中的 $-4\varepsilon H\langle\mathbf P\rangle\mathbf n$ 抵消，牵引跳跃和体力均为零。

</details>

<details>
<summary>如果两侧材料必须不同，能否得到同一余量？</summary>

取各组分化学势和通量均为零。内相、层内和外相分别用 $a$ 标记，取共同的 $q$ 和不同的 $\kappa_a>0$，令

$$f_0^a(\mathbf F)=q\det\mathbf F+\frac{\kappa_a}{4}\lVert\mathbf F^T\mathbf F-\mathbf I\rVert^2.$$

在 $\mathbf F=\mathbf I$ 处，第二项及其一阶导数为零。各区均有 $j_0=f_0^a=q$、$\mathbf P=q\mathbf I$。总能量 $q|\Omega_0|$ 与 $R$ 无关。第 2 项单独为零，第 4 项仍给出 $8\varepsilon Hq$。

</details>

:::

::: {#how .part}

## [02　HOW]{.step} 从功率平衡重新提取驱动力

将 $3q$ 换成 $q$ 就能让上面的两项抵消，但这样改能否适用于非等向变形？为回答这个问题，我回到附录（A.7），逐项计算虚拟法向速度 $V=V_\nu$ 的功率系数。

**计算范围**　沿用等温、准静态、相干接触及式（50）的线性厚向运动学。层内采用局部弹性自由能，端面无独立储能或耗散。取恒定厚度、固定于参考坐标的材料分布，并假设曲率和展开所需导数一致有界。上横线表示层内场，$\doteq$ 表示保留至厚度一阶。

### 1　区分中面标记与材料点的速度

由 $\bar{\mathbf x}=\mathfrak f+\zeta\boldsymbol\ell$，$\boldsymbol\ell$ 是厚度方向的变形向量。令 $\mathbf u$ 跟随移动中面上的标记，$\mathbf v_*$ 是在中面处取值的材料速度。链式法则给出

$$\mathbf u-\mathbf v_*=V\boldsymbol\ell.$$

球面算例中，材料静止，$\mathbf v_*=\mathbf0$，但标记随球面移动，$\mathbf u=V\mathbf n$。在（A.7）到（A.8）合并端面功与侧面、体力功时，式（74）令两组力平衡。**力互相抵消，乘上不同速度之后，功率仍有一项。**

设两个端面的定向牵引均为 $\mathbf t^\pm=\mathbf P^\pm\mathbf n$。用 $G_\pm\doteq1\mp2\varepsilon H$ 计入端面面积，记 $[Ga]=G_+a^+-G_-a^-$。两组功率之和为

$$\mathbf u\cdot[G\mathbf t]-\mathbf v_*\cdot[G\mathbf t]=V\boldsymbol\ell\cdot[G\mathbf t].$$

### 2　保留法向功，计算完整的变形功率

（A.10）中的牵引连续只约束 $\mathbf P\mathbf n$。若全收缩用体相应力、切向收缩用层内应力，两者之差未必等于法向功。为避免这一额外假设，我在两个端面分别保留 $N=(\mathbf F\mathbf n)\cdot\mathbf t$。

将厚度方向的伸缩和转动功与侧面变形功相加，得到式（81）的替代形式。点号表示固定材料坐标求导，星号下标表示在中面取值。

$$\mathscr W_m\doteq\mathcal P:\dot{\bar{\mathbf F}}_*+V\big(\boldsymbol\ell\cdot[G\mathbf t]-[GN]\big).$$

这里 $\mathcal P=2\varepsilon\bar{\mathbf P}_*$。第一项与储能率中的完整机械项相消，余下括号才进入驱动力。[回看原稿 §2 的端面功推导](full-zh.html#s2)

<details>
<summary>从（A.7）到（81）的中间两步</summary>

圆圈表示沿中面求导，$\mathbf n^\circ=-\operatorname{grad}V$。微分两端相干条件，得

$$\mathbf v^\pm=\mathbf u\pm\varepsilon\boldsymbol\ell^\circ-V\mathbf F^\pm\mathbf n\mp\varepsilon\mathbf F^\pm\mathbf n^\circ.$$

与 $G_\pm\mathbf t^\pm$ 点乘再作差。除 $\mathbf u\cdot[G\mathbf t]-V[GN]$ 外，还得到

$$2\varepsilon\boldsymbol\ell^\circ\cdot\langle G\mathbf t\rangle-2\varepsilon\mathbf n^\circ\cdot\langle G\mathbf F^T\mathbf t\rangle.$$

尖括号表示两端算术平均。利用相干性和牵引连续，上式到一阶等于 $(\mathcal P\mathbf n)\cdot(\boldsymbol\ell^\circ-\mathcal F\mathbf n^\circ)$。括号就是 $\dot{\bar{\mathbf F}}_*\mathbf n$。与 $(\mathcal P\Pi):\operatorname{grad}\mathbf v_*$ 相加，得到 $\mathcal P:\dot{\bar{\mathbf F}}_*$。这部分功不能再作为额外驱动力计入。

</details>

### 3　用真实变形梯度做厚向求导

式（49）与（50）分别给出参考位置和变形位置。平行曲面的切向基随 $\zeta$ 改变。把这部分变化也算入，令 $\mathbf h=-\operatorname{grad}\mathbf n$、$\mathcal F=\bar{\mathbf F}_*\Pi$，则

$$\bar{\mathbf F}'_*=\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h.$$

脚注 9 中的 $\mathbf Q=-\mathcal F\mathbf h$ 可以用于几何分解。式（91）到（93）的自由能链式法则却需要物理导数 $\bar{\mathbf F}'_*$。在恒等变形下，真实导数为 $-\mathbf h+\mathbf h=0$，而 $\mathbf Q=-\mathbf h$。用二者互相抵消会改变一阶功率。[回看原稿 §3 的厚向导数](full-zh.html#s3)

<details>
<summary>为什么链式法则中有正号？</summary>

固定 $\zeta$ 并沿中面微分，$d\mathbf X=(\Pi-\zeta\mathbf h)d\mathbf p$，$d\bar{\mathbf x}=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)d\mathbf p$。于是

$$\bar{\mathbf F}\Pi=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)(\Pi-\zeta\mathbf h)_T^{-1}.$$

逆只在切平面上取，其在零点的导数为 $+\mathbf h$。又因 $\bar{\mathbf F}\mathbf n=\boldsymbol\ell$ 与 $\zeta$ 无关，即得正文的完整厚向导数。

</details>

### 4　合并机械功、化学功与储能率

沿用论文的相对通量和式（82）的化学势近似。在 $\mathscr W_m+\mathscr W_c-\mathscr R_f$ 中，材料变形率和组分储量率分别抵消。端面扫掠给出 $[G(j_0-N)]$，中面面积变化给出 $2H\mathfrak j_0$。其中 $j_0$ 与 $\mathfrak j_0$ 是式（92）的体、面巨势密度。

余下的厚向变化按链式法则分成两部分。固定变形和浓度时的显式厚向偏导记为 $f'_{\mathrm{exp}}$，则

$$\begin{aligned}
&-2\varepsilon\Big(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*}\Big)\\
&\qquad=-\mathcal P:\bar{\mathbf F}'_*-2\varepsilon f'_{\mathrm{exp}}.
\end{aligned}$$

把各项合并，直接读取 $V$ 的系数，得到

::: candidate
**候选修正式（93⁎）**

$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq [G(j_0-N)]+2H\mathfrak j_0\\
&\quad+\boldsymbol\ell\cdot[G\mathbf t]\\
&\quad-\mathcal P:(\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h)\\
&\quad-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}$$
:::

第二行来自两种速度之差，第三行使用真实厚向导数。整个过程没有除以 $V$，因此也可以检验静止状态。若按式（94）至（97）改写成面应力形式，这两行会产生一项侧面牵引的贡献 $\operatorname{div}\boldsymbol\tau^*$，其中 $\boldsymbol\tau^*=-\Pi\mathcal P^T\boldsymbol\ell$。它在第三个检验中起决定作用。[回看原稿 §4 的功率平衡](full-zh.html#s4)

<details>
<summary>核对（89⁎）至（93⁎）的化学功和符号</summary>

令 $J_i$ 为按端面面积加权的相对法向通量，$\boldsymbol{\mathcal j}_{i0}$ 为面内通量。使用原文的通量约定，面耗散为

$$\begin{aligned}
\mathfrak d_0 &\doteq V f_{\mathrm{conf}}^*-\sum_i[\mu_i]J_i\\
&\quad-\sum_i\boldsymbol{\mathcal j}_{i0}\cdot\operatorname{grad}\mu_i^{\mathcal S}.
\end{aligned}$$

这里 $\mu_i^{\mathcal S}=\bar\mu_{i*}$。端面的化学功中，$-V[G\sum_i\mu_i C_i]$ 与自由能扫掠 $V[G f_0]$ 合为 $V[G j_0]$。再加上端面机械功中的 $-V[GN]$，便得到候选式中的 $V[G(j_0-N)]$。其余通量项保留在耗散式中。

</details>

<details>
<summary>如何对应式（94）至（97）的面应力形式？</summary>

令 $\mathbf S=\mathcal P\Pi$，$\mathfrak b_0$ 为厚度积分后的体力，$\mathcal C_{\mathrm{tan}}=\mathfrak j_0\Pi-\mathcal F^T\mathbf S$。由式（74）有 $[G\mathbf t]\doteq-\operatorname{div}\mathbf S-\mathfrak b_0$。用乘积法则合并侧面功，令 $\boldsymbol\tau^*=-\mathbf S^T\boldsymbol\ell$，得到

$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq [G(j_0-N)]+\mathcal C_{\mathrm{tan}}:\mathbf h\\
&\quad+\operatorname{div}\boldsymbol\tau^*-\boldsymbol\ell\cdot\mathfrak b_0\\
&\quad-2\varepsilon f'_{\mathrm{exp}}.
\end{aligned}$$

对面片的外余法线 $\mathbf m$，$\mathbf n\otimes\boldsymbol\tau^*$ 给出边缘牵引 $\mathbf n(\boldsymbol\tau^*\cdot\mathbf m)$。式（94）中与 $\mathbf n$ 平行的向量没有这一作用。式（97）中的显式材料项保留，曲率各向异性已进入 $\mathcal C_{\mathrm{tan}}:\mathbf h$。

</details>

:::

::: {#results .part}

## [03　RESULTS]{.step} 修正后能解释哪些结果？

### 检验一　回到开头的球面

本例 $\boldsymbol\ell=\mathbf n$、$N=q$、$\mathfrak j_0=2\varepsilon j_0$，真实厚向导数与显式材料梯度均为零。按（93⁎）的顺序直接代入，

::: result
$$\begin{aligned}
f_{\mathrm{conf}}^*&\doteq -4\varepsilon H(j_0-q)+4\varepsilon Hj_0\\
&\quad-4\varepsilon Hq=0 .
\end{aligned}$$
:::

**原式多出的 $8\varepsilon Hq$ 来自哪里？** 按上文的材料率约定，令 $L=4\varepsilon Hq$。下表逐项计算“原式减候选式”，正负号均包含在 $H$ 和 $q$ 内。

::: ledger
| 原文位置 | 本例的差值来源 | 差值 |
|:--|:--|:--:|
| （A.7）至（A.8） | 候选式保留 $\boldsymbol\ell\cdot[G\mathbf t]=-L$ | $L$ |
| （A.10）之后 | 体相与层内应力相同，替换不影响本例 | $0$ |
| 脚注 9 至式（93） | $\mathcal P:\bar{\mathbf F}'_*=0$，而 $\mathcal P:\mathbf Q=-L$ | $L$ |
:::

总差为 $L+0+L=8\varepsilon Hq$。推导中把差值归到哪一行取决于导数记号，第一节的直接代入不依赖这种归因。[回看原稿 §5 的逐项相减](full-zh.html#s5)

<details>
<summary>一般差式与两处容易混淆的细节</summary>

令 $\mathbf A=\mathcal F^T\mathcal P\Pi$。用 $\widehat{\mathbf h}=\mathbf h-H\Pi$ 整理原式，再减去（93⁎），得 $f_{\mathrm{conf}}^{(93)}-f_{\mathrm{conf}}^*\doteq R_v+R_P+R_\zeta$，其中

$$\begin{aligned}
R_v&=-\boldsymbol\ell\cdot[G\mathbf t],\\
R_P&=4\varepsilon H\langle\mathbf F:\mathbf P-N\rangle-2H\mathbf A:\Pi,\\
R_\zeta&=\mathcal P:\bar{\mathbf F}'_*+\mathbf A:\mathbf h.
\end{aligned}$$

在本例取常数虚拟速度，（A.7）的方向向量变化率为零。（A.8）与（A.9）左侧印出的 $-2\varepsilon H$ 按式（80）应为 $-4\varepsilon H$，但这里乘的是零材料速度。因此这两处都不能解释球面上的余量。

</details>

### 检验二　保留两相差异，给各区增加相同的体积能

固定外边界，取相容、保向且无新增孔洞的变形。在两体相与层内同时加入 $\Delta f_0=c\det\mathbf F$。新增总能量为常数 $c$ 乘以物体当前体积，与内部分区无关。这里检验的是**驱动力的增量**，原有驱动力可以非零。

令 $J=\det\mathbf F$，则 $\Delta\mathbf P=c\operatorname{cof}\mathbf F$。由 $\mathbf F^T\operatorname{cof}\mathbf F=J\mathbf I$，体构型应力、切向面构型应力和 $\boldsymbol\tau^*$ 均不变。原式的面积项却含有 $\Delta(j_0-\mathbf F:\mathbf P)=-2cJ$。用尖括号表示两端算术平均，得到

$$\Delta f_{\mathrm{conf}}^{(93)}=8\varepsilon Hc\langle J\rangle,\qquad \Delta f_{\mathrm{conf}}^*\doteq0.$$

### 检验三　为什么只把全收缩改成法向功还不够？

取均匀仿射变形 $\mathbf F=\operatorname{diag}(2,2,1)$、$\mathbf P=q\mathbf F$，在球面北极 $\mathbf n=\mathbf e_3$ 检验。此处 $\mathbf F:\mathbf P=9q$，$N=q$。以 $\varepsilon Hq$ 为单位，

::: comparison
| 均匀状态 | 式（93） | 仅换成 $N$ | 候选式 |
|:--|:--:|:--:|:--:|
| 恒等变形 | $8$ | $0$ | $0$ |
| 仿射变形 | $20$ | $-12$ | $0$ |
:::

在北极，$\boldsymbol\tau^*$ 本身为零，但邻近点的法线在转动，故 $\operatorname{div}\boldsymbol\tau^*=12\varepsilon Hq$。这正好补上只改收缩方式时遗漏的量。[回看原稿 §6 的三项检验](full-zh.html#s6)

<details>
<summary>独立核算仿射变形与侧面牵引</summary>

对任意均匀仿射状态，$\boldsymbol\ell=\mathbf F\mathbf n$，$\boldsymbol\ell\cdot\mathbf t=N$ 且 $\bar{\mathbf F}'_*=0$。因此（93⁎）中的两项端面贡献合为 $[Gj_0]=-4\varepsilon Hj_0$，与 $2H\mathfrak j_0$ 抵消。

在本例令 $\mathbf B=\mathbf F^T\mathbf P=q\operatorname{diag}(4,4,1)$。对 $\boldsymbol\tau^*=-2\varepsilon\Pi\mathbf B^T\mathbf n$ 先作面散度，再代入极点法向，得

$$\begin{aligned}
\operatorname{div}\boldsymbol\tau^*&=2\varepsilon(\mathbf B:\mathbf h-2H\mathbf n\cdot\mathbf B\mathbf n)\\
&=2\varepsilon(8Hq-2Hq)=12\varepsilon Hq.
\end{aligned}$$

</details>

### 结论和想请教作者的问题

这三个检验支持正则薄层的一阶修正。若进一步施加式（31）、（43）、（45）的端面条件，候选式还可化为 $f_{\mathrm{conf}}^*\doteq-\sum_i\bar C_{i*}[\mu_i]$。它所做的功与相对通量中的平流功相消。仅凭这里的推导，无法独立推出式（90）的迁移律，也无法判断导数随厚度发散的锐界面极限。

::: question
**想请您确认两处约定。** 从（A.7）到（A.8）时，式（58）中的中面速度与式（79）中的材料速度之差在哪一步计入？脚注 9 的厚向导数若是辅助延拓，在式（91）进入自由能链式法则时，如何转换为真实变形梯度的导数？
:::

:::
