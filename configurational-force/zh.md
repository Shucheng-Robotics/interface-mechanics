# 有限厚度相界面的构型驱动力

**致作者的技术讨论稿 · 关于附录 A.4 和式（91）–（97）**

Tao Wu、Wenyi Wang、Bing Li，[Thermodynamics of evolving interfaces: An asymptotic analysis from Cahn to Gurtin](https://doi.org/10.1016/j.jmps.2026.106887)，*Journal of the Mechanics and Physics of Solids* **219** (2027), 106887。下文以正式排版的 29 页版本为准。推导和检验供讨论，欢迎指正对原文记号的理解。

## 1　为什么要做这个检验

在均匀固体中选取一层曲面区域，如果各处物理状态相同，移动这张人为的分界面不改变总自由能。相应的内部驱动力应当为零。这一退化检验无需另选材料参数或迁移率。

> 取 $\mathbf F=\mathbf I$、$\mathbf P=q\mathbf I$，按式（93）直接计算得到 $8\varepsilon Hq$。若采用（90），速度预测随之改变 $8M_\nu\varepsilon Hq$。这与文中保留的厚度修正同阶。

下文从端面功和侧面功重算，在保留原文局部本构和相对通量的条件下，推导一个可复验的一阶候选式。第 5 节给出两式的差，第 6 节通过共同增加体积能的检验保留真实的两相差异，并用非等向变形检验侧面牵引。各项归因依赖速度和延拓的记号约定，需要作者进一步确认。

### 原文符号与最小澄清

以下按本地 29 页版本编号。界面参考中面为 $\mathcal P_0$，普通应力为 $\mathbf P$、面应力为 $\mathcal P$。为避免字体相似，本文用 $\mathfrak f$ 表示（50）中面的变形位置，用 $\mathfrak f_0,\mathfrak j_0,\mathfrak b_0$ 表示面自由能、面巨势、面体力合量。$j_0$ 是体巨势，$\mathbf j_{i0}$ 是组分通量。构型应力仍记作 $\mathbf C,\boldsymbol{\mathcal C}$。星号下标表示层内中面处，力的上标 $*$ 表示本笔记的修正。

沿用（49）–（55），记 $\mathbf n=\mathbf n_0$、$V=V_\nu$，$\Pi=\mathbf I-\mathbf n\otimes\mathbf n$，$\mathbf h=-\operatorname{grad}\mathbf n$，$2H=\operatorname{tr}\mathbf h$，$\widehat{\mathbf h}=\mathbf h-H\Pi$，$K=\det_T\mathbf h$。$\operatorname{grad}$ 和 $\operatorname{div}$ 为中面切向微分，张量散度逐行定义。$T$ 下标表示限于切平面。所有局部功率均按单位参考中面面积，省略相同的体相积分和中面积分。

$$
\begin{aligned}
\mathbf X&=\mathbf p+\zeta\mathbf n,\qquad
\bar{\mathbf x}=\mathfrak f+\zeta\boldsymbol\ell,\qquad
\mathcal F=\operatorname{grad}\mathfrak f,\\
\bar{\mathbf F}_*&=\mathcal F+\boldsymbol\ell\otimes\mathbf n,\qquad
\mathcal P=2\varepsilon\bar{\mathbf P}_*,\qquad
\mathbf S=\mathcal P\Pi,\qquad \mathfrak b_0=2\varepsilon\bar{\mathbf b}_{0*},\\
G(\zeta)&=1-2H\zeta+K\zeta^2,\qquad G_\pm=G(\pm\varepsilon).
\end{aligned}
$$

法向由负侧指向正侧。$[a]=a^+-a^-$，$\langle a\rangle=(a^++a^-)/2$，$[Ga]=G_+a^+-G_-a^-$。用 $\doteq$ 表示保留到一阶，相差 $O(\varepsilon^2)$ 或更小。几何权重本身满足

$$
[Ga]=(1+\varepsilon^2 K)[a]-4\varepsilon H\langle a\rangle,\qquad
\langle Ga\rangle=(1+\varepsilon^2 K)\langle a\rangle-\varepsilon H[a].
$$

**保留的假设。** 等温、准静态、相容变形、纯弹性机械响应，层两端相干且无独立储能耗散，厚度 $2\varepsilon$ 恒定，层内采用（50）的线性厚向运动学。取（17）、（32）、（38）相容的无反应局部自由能 $\bar f_0(\bar{\mathbf F},\{\bar C_i\},\mathbf X)$，无独立梯度能或内变量。显式材料分布固定于参考坐标，沿法向采样，符合第 21 页脚注 7 中固定状态求偏导的解释。

**必须澄清的条件。** 使用表 2 的中点近似时，假定曲率、速度、端面值及层内相应法向、切向和时间导数有一致界，平行面坐标有效。若法向导数随厚度发散，须回到厚度积分。若非均匀性随界面整体搬运，固定 $\mathbf X$ 下还有显式时间功率，不能直接照搬下文的 $e^{\mathcal S}$。另需区分（58）与（79）的速度，以及（77）、（88）中面储能依赖的状态。若要求原文这些相互冲突的等号逐字不改，就不存在同时满足它们的通用推导。

## 2　从（A.7）到（A.10）重做端面功

### 2.1　（58）–（60）需要两个速度

点号统一指**固定材料坐标**求导，再在指定位置取值。圆圈指沿中面点 $\mathbf p^\circ=V\mathbf n$ 求导。定义

$$
\mathbf u=\mathfrak f^\circ,\qquad
\mathbf v_*=(\partial_t\bar{\mathbf x}|_{\mathbf X})_*,\qquad
\mathbf u=\mathbf v_*+V\boldsymbol\ell,\qquad
\mathbf n^\circ=-\operatorname{grad}V .
$$

最后一式可由对 $\mathbf n\cdot\partial_\alpha\mathbf p=0$ 取随面导数得到。设 $\mathbf v^\pm=\dot{\mathbf x}^\pm$、$\mathbf r^\pm=\mathbf F^\pm\mathbf n$、$\mathbf t^\pm=\mathbf P^\pm\mathbf n$，$N^\pm=\mathbf r^\pm\cdot\mathbf t^\pm$。两个端面均以同一个 $\mathbf n$ 定向。微分 $\mathbf x^\pm(\mathbf p\pm\varepsilon\mathbf n,t)=\mathfrak f\pm\varepsilon\boldsymbol\ell$ 给出

$$
\mathbf v^\pm=\mathbf u\pm\varepsilon\boldsymbol\ell^\circ
-V\mathbf r^\pm\mp\varepsilon\mathbf F^\pm\mathbf n^\circ .
\qquad(\mathrm{58}^*)
$$

若 $\operatorname{grad}V=0$，这正是（58）使用随面标记速度的读法。此时（59）的右端必须使用 $\mathbf u$，而（79）对固定材料的体力功使用 $\mathbf v_*$。即使 $\bar{\mathbf x}=\mathbf X$，当界面移动时也有 $\mathbf u=V\mathbf n$，$\mathbf v_*=0$。

### 2.2　修正（A.7）

先令 $\operatorname{grad}V=0$。依次用（55）、（60）、（59），

$$
\begin{aligned}
[\mathbf v\cdot\mathbf t]
&=\langle\mathbf v\rangle\cdot[\mathbf t]
+[\mathbf v]\cdot\langle\mathbf t\rangle\\
&=\langle\mathbf v\rangle\cdot[\mathbf t]
-V[\mathbf r]\cdot\langle\mathbf t\rangle
+2\varepsilon\boldsymbol\ell^\circ\cdot\langle\mathbf t\rangle\\
&=\mathbf u\cdot[\mathbf t]-V[N]
+2\varepsilon\boldsymbol\ell^\circ\cdot\langle\mathbf t\rangle .
\end{aligned}
$$

原文在（A.7）使用（57）的零厚度跳跃，漏掉末项。对一般速度，直接带上（80）的两个端面权重可一次做完代数，得到

$$
\begin{aligned}
[G\mathbf v\cdot\mathbf t]
={}&\mathbf u\cdot[G\mathbf t]-V[GN]
+2\varepsilon\boldsymbol\ell^\circ\cdot\langle G\mathbf t\rangle\\
&-2\varepsilon\mathbf n^\circ\cdot
 \langle G\mathbf F^T\mathbf t\rangle .
\end{aligned}
\qquad(\mathrm{A.7}^*)
$$

这一步在上述运动学下是精确恒等式。端面随法线旋转的项在常速检验中为零。

### 2.3　修正（A.8）和（A.9）

在（79）–（80）中，表面边缘的外余法线是切向的，故参与侧面功的面应力为 $\mathbf S=\mathcal P\Pi$。由（74）与（80）

$$
\begin{aligned}
\mathbf D&=\operatorname{div}\mathbf S+\mathfrak b_0
\doteq-[G\mathbf t],\\
\mathscr W_m&\doteq
[G\mathbf v\cdot\mathbf t]+\mathbf v_*\cdot\mathbf D
+\mathbf S:\operatorname{grad}\mathbf v_* .
\end{aligned}
$$

这里 $\mathbf D$ 只简写面力合量，与扩散率无关。代入（A.7⁎），关键的一步是

$$
\mathbf u\cdot[G\mathbf t]+\mathbf v_*\cdot\mathbf D
\doteq (\mathbf u-\mathbf v_*)\cdot[G\mathbf t]
=V\boldsymbol\ell\cdot[G\mathbf t] .
\qquad(\mathrm{A.8}^*)
$$

原文把两种速度当成同一个，漏掉了右边。这是按固定材料点导数追踪的第一笔差。若仍按作者先拆出面积修正，用（74）合并（A.7）的第一组速度项，具体会得到

$$
\begin{aligned}
\mathbf u\cdot[\mathbf t]+\mathbf v_*\cdot\mathbf D
&=\mathbf u\cdot([\mathbf t]+\mathbf D)-V\boldsymbol\ell\cdot\mathbf D\\
&\doteq 4\varepsilon H\mathbf u\cdot\langle\mathbf t\rangle
-V\boldsymbol\ell\cdot\mathbf D .
\end{aligned}
$$

原（A.8）只保留第一项。这里 $-V\boldsymbol\ell\cdot\mathbf D$ 就是（A.8⁎）的右边，不能和它重复计算。当 $\operatorname{grad}V=0$ 时，

$$
\begin{aligned}
&-4\varepsilon H\langle\mathbf v\cdot\mathbf t\rangle
+4\varepsilon H\mathbf u\cdot\langle\mathbf t\rangle\\
&=4\varepsilon HV\langle N\rangle
-2\varepsilon^2H\boldsymbol\ell^\circ\cdot[\mathbf t]
\doteq 4\varepsilon HV\langle N\rangle .
\end{aligned}
\qquad(\mathrm{A.9}^*)
$$

（80）给定的系数是 $-4\varepsilon H$，原（A.8）、（A.9）左边印为 $-2\varepsilon H$。按印刷式，任意共同平移通常不能消掉。恢复系数后，（A.9）右边正确。这和前面速度差的问题要分开。

### 2.4　（A.10）之后的应力不能只换一半

用（31）$\mathbf P^\pm\mathbf n=\bar{\mathbf P}^\pm\mathbf n$。$\bar{\mathbf P}^\pm$ 指层内两个端值。把任意张量的右投影拆成切向和法向，可得

$$
\begin{aligned}
N^\pm
&=\mathbf F^\pm:\mathbf P^\pm
-(\mathbf F^\pm\Pi):(\mathbf P^\pm\Pi)\\
&=\mathbf F^\pm:\bar{\mathbf P}^\pm
-(\mathbf F^\pm\Pi):(\bar{\mathbf P}^\pm\Pi).
\end{aligned}
\qquad(\mathrm{A.10})
$$

两行各自都对。第 27 页（A.10）末尾使用第二行。第 28 页第一条公式把全收缩中的应力换回体相 $\mathbf P^\pm$，切向收缩仍由层内 $\mathcal P$ 计算。牵引连续只规定法向列。混用造成的一阶差为 $4\varepsilon H\langle\mathbf F:(\mathbf P-\bar{\mathbf P})\rangle$，其中平均在端面逐项取值。最直接的修法是保留 $N^\pm$ 到最后。同质算例中这笔差恰为零。

## 3　从（81）重建机械功、自由能率与化学功

### 3.1　厚向导数及脚注 9

固定 $\zeta$ 对（49）、（50）沿中面切线微分，有 $d\mathbf X=(\Pi-\zeta\mathbf h)d\mathbf p$ 和 $d\bar{\mathbf x}=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)d\mathbf p$。因此

$$
\begin{aligned}
\bar{\mathbf F}\Pi
&=(\mathcal F+\zeta\operatorname{grad}\boldsymbol\ell)(\Pi-\zeta\mathbf h)_T^{-1},\qquad
\bar{\mathbf F}\mathbf n=\boldsymbol\ell,\\
\bar{\mathbf F}'_*&=\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h,\qquad
\bar{\mathbf F}'_*\mathbf n=0 .
\end{aligned}
$$

撇号表示真正的 $\partial_\zeta$，逆只取在切平面。定义 $\mathbf A=\mathcal F^T\mathcal P\Pi$，$S_A=\mathbf A:\Pi$。第 28 页使用的 $\operatorname{div}\mathbf A\cdot\mathbf n=\mathbf A:\mathbf h=H S_A+\mathbf A:\widehat{\mathbf h}$ 成立，因为 $\mathbf A^T\mathbf n=0$。问题出在随后的导数。

脚注 9 将 $-2H S_A$ 分成三项。将其中的导数暂记为 $\mathbf Q$，该分拆要求

$$
-2H S_A=\mathcal P:\mathbf Q-\mathbf A:\mathbf h+2\mathbf A:\widehat{\mathbf h}
\quad\Longleftrightarrow\quad
\mathcal P:\mathbf Q=-\mathbf A:\mathbf h .
$$

第 28 页给出的 $\mathbf Q=-\mathcal F\mathbf h$ 确实满足这个代数要求。它与 $\bar{\mathbf F}'_*$ 一般不同。第 21 页（91）到（93）的链式法则必须用后者。若 $\mathbf Q$ 只定义成辅助延拓，则必须补回 $\mathcal P:(\mathbf Q-\bar{\mathbf F}'_*)$。若从一开始就把 $\mathbf Q$ 当成物理导数，错误在脚注 9 已发生。下文直接用物理导数，无需这项分拆。

### 3.2　把厚度方向功放回（81）

由（20）、（31），层内与体相在各自接触面有相同的切向变形梯度和定向牵引。对层内迹取对称平均，得到

$$
2\varepsilon\langle G\mathbf t\rangle\doteq\mathcal P\mathbf n,\qquad
2\varepsilon\Pi\langle G\mathbf F^T\mathbf t\rangle
\doteq\mathcal F^T\mathcal P\mathbf n .
$$

固定材料坐标的 $\dot{\bar{\mathbf F}}_*=(\partial_t\bar{\mathbf F}|_{\mathbf X})_*$ 满足

$$
\dot{\bar{\mathbf F}}_*\Pi=\operatorname{grad}\mathbf v_*,\qquad
\dot{\bar{\mathbf F}}_*\mathbf n=\boldsymbol\ell^\circ-\mathcal F\mathbf n^\circ .
$$

第二式来自 $\boldsymbol\ell=\bar{\mathbf F}_*\mathbf n$ 的随面导数，以及 $\bar{\mathbf F}'_*\mathbf n=0$。于是（A.7⁎）末两项与侧面变形功合成

$$
\mathbf S:\operatorname{grad}\mathbf v_*
+(\mathcal P\mathbf n)\cdot(\boldsymbol\ell^\circ-\mathcal F\mathbf n^\circ)
=\mathcal P:\dot{\bar{\mathbf F}}_* .
$$

故原（81）中需要替换的中面部分为

$$
\boxed{\mathscr W_m\doteq\mathcal P:\dot{\bar{\mathbf F}}_*
+V\big(\boldsymbol\ell\cdot[G\mathbf t]-[GN]\big).}
\qquad(\mathrm{81}^*)
$$

两侧体相仍为 $\mathbf P^\pm:\dot{\mathbf F}^\pm$。该式保留 $\operatorname{grad}V$ 运动引起的功，它已经进了完整的材料变化率。不能把遗漏的方向向量功除以 $V$ 作为附加驱动力。

### 3.3　与（76）–（77）、（87）–（88）配套的储能率

（50）允许厚度伸缩，所以一般需要继承 $\bar{\mathbf F}_*=\mathcal F+\boldsymbol\ell\otimes\mathbf n$ 的全部依赖。取 $\mathfrak f_0=2\varepsilon\bar f_{0*}$，$\mathcal C_i=2\varepsilon\bar C_{i*}$，$\mu_i^{\mathcal S}=\bar\mu_{i*}$，$\dot{\mathcal C}_i^X=2\varepsilon(\partial_t\bar C_i|_{\mathbf X})_*$。用（17）、（87）和（32），将（76）的层贡献写为

$$
\begin{aligned}
\mathscr R_f\doteq{}&
\mathcal P:\dot{\bar{\mathbf F}}_*+
\sum_i\mu_i^{\mathcal S}\dot{\mathcal C}_i^X\\
&+2\varepsilon V\bar f'_{0*}-2HV\mathfrak f_0-V[G f_0].
\end{aligned}
\qquad(\mathrm{77}^*)
$$

这等价于 $\mathfrak f_0^\circ-2HV\mathfrak f_0-V[G f_0]$。若已使用随面率，不能再加一次 $2\varepsilon V\bar f'_{0*}$。只留 $(\mathcal F,\{\mathcal C_i\})$ 作为面状态会丢失厚向变化，除非另有约束或先求解消去 $\boldsymbol\ell$。固定法向和几何时，（88）的机械偏导可写为 $\partial_{\mathcal F}\mathfrak f_0=\mathcal P\Pi$、$\partial_{\boldsymbol\ell}\mathfrak f_0=\mathcal P\mathbf n$。

采用随面记号也有同一结论。对 $\mathcal F=\operatorname{grad}\mathfrak f$ 应有 $\mathcal F^\circ\Pi=\operatorname{grad}\mathbf u+V\mathcal F\mathbf h$，故 $\operatorname{grad}\mathbf u$ 一般不能直接替代切向变形率。这样记账时第一笔误差会在（77）、（80）、（86）、（88）消去相同记号的过程中显现。与第 2.3 节属于同一速度差，只计一次。

### 3.4　由（69）、（82）–（84）计算化学功

令 $q_i^\pm=\mathbf j_{i0}^\pm\cdot\mathbf n$，$B_i=q_i-VC_i$，$\boldsymbol{\mathcal j}_{i0}\doteq 2\varepsilon\Pi\bar{\mathbf j}_{i0*}$。定义

$$
J_i=\langle G B_i\rangle\doteq\langle B_i\rangle-\varepsilon H[B_i],\qquad
S_i=\dot{\mathcal C}_i^X+2\varepsilon V\bar C'_{i*}-2HV\mathcal C_i .
$$

$J_i$ 就是（100）的 $\mathbf j_{\mathrm{rel}}^{(i)}\cdot\mathbf n_0$ 到一阶的值。（69）成为 $S_i+\operatorname{div}\boldsymbol{\mathcal j}_{i0}+[GB_i]\doteq0$。将（82）$\mu_i^{\mathcal S}\doteq\langle\mu_i\rangle$ 代入（83），用 $[G\mu_i B_i]=\langle\mu_i\rangle[GB_i]+[\mu_i]\langle GB_i\rangle$，得

$$
\begin{aligned}
\mathscr W_c\doteq\sum_i\big\{&
\mu_i^{\mathcal S}S_i-V[G\mu_i C_i]-[\mu_i]J_i\\
&-\boldsymbol{\mathcal j}_{i0}\cdot\operatorname{grad}\mu_i^{\mathcal S}\big\}.
\end{aligned}
\qquad(\mathrm{84}^*)
$$

该项的跳跃代数保留。若不取端点均势，还应加入 $\sum_i(\mu_i^{\mathcal S}-\langle\mu_i\rangle)[GB_i]$，强梯度层还要复查侧面化学功的乘积分解。

## 4　从（85）到（97）提取修正驱动力

### 4.1　（85）–（91）的功率相减

把（85）各域的耗散均视为正向计量，按（32）在自由能平衡中扣除。消去（86）内的体相项，总面耗散 $\mathfrak d_0=\sum_i\mathfrak d_{i0}$ 满足

$$
\begin{aligned}
\mathfrak d_0&\doteq\mathscr W_m+\mathscr W_c-\mathscr R_f\\
&\doteq V f_{\mathrm{conf}}^*
-\sum_i[\mu_i]J_i
-\sum_i\boldsymbol{\mathcal j}_{i0}\cdot\operatorname{grad}\mu_i^{\mathcal S}.
\end{aligned}
\qquad(\mathrm{89}^*)
$$

具体的消去顺序如下。

| 同类项 | 合并结果 |
|---|---|
| 固定材料点的机械功和储能率 | $+\mathcal P:\dot{\bar{\mathbf F}}_*-\mathcal P:\dot{\bar{\mathbf F}}_*=0$ |
| 各组分储量率 | $\sum_i\mu_i^{\mathcal S}(\dot{\mathcal C}_i^X-\dot{\mathcal C}_i^X)=0$ |
| 端面机械功、化学功与自由能的扫掠 | $V[G(f_0-\sum_i\mu_i C_i-N)]$ |
| 面积变化 | $2HV(\mathfrak f_0-\sum_i\mu_i^{\mathcal S}\mathcal C_i)$ |
| 随面速度减去材料速度 | $V\boldsymbol\ell\cdot[G\mathbf t]$ |
| 横向变化 | $-2\varepsilon V(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*})$ |

沿用（92）的体、面巨势及体构型应力

$$
j_0=f_0-\sum_i\mu_i C_i,\quad
\mathfrak j_0=\mathfrak f_0-\sum_i\mu_i^{\mathcal S}\mathcal C_i,\quad
\mathbf C=j_0\mathbf I-\mathbf F^T\mathbf P,\quad
C_{nn}=\mathbf n\cdot\mathbf C\mathbf n=j_0-N .
$$

在作者的 $V,J_i,\boldsymbol{\mathcal j}_{i0}$ 这组变量和功率分配下，读出 $V$ 的系数

$$
\begin{aligned}
f_{\mathrm{conf}}^*\doteq{}&
[G C_{nn}]+2H\mathfrak j_0+\boldsymbol\ell\cdot[G\mathbf t]\\
&-2\varepsilon\left(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*}\right).
\end{aligned}
\qquad(\mathrm{91}^*)
$$

这一步没有除以 $V$。在静态检验中可以直接比较系数。若再采用（90），则 $V_\nu=M_\nu f_{\mathrm{conf}}^*$ 是另加的动力学假设。三维扩散本身未必给出这个独立关系。

### 4.2　用真实厚向导数重写（92）–（93）

令 $f'_{\mathrm{exp}}=(\partial_\zeta\bar f_0)_{\mathrm{explicit},*}$，固定变形和浓度求偏导。只用一次真实链式法则，

$$
2\varepsilon\left(\bar f'_{0*}-\sum_i\mu_i^{\mathcal S}\bar C'_{i*}\right)
=\mathcal P:\bar{\mathbf F}'_*+2\varepsilon f'_{\mathrm{exp}} .
$$

故一个适合直接计算的形式为

$$
\boxed{\begin{aligned}
f_{\mathrm{conf}}^*\doteq{}&
[G C_{nn}]+2H\mathfrak j_0+\boldsymbol\ell\cdot[G\mathbf t]\\
&-\mathcal P:(\operatorname{grad}\boldsymbol\ell+\mathcal F\mathbf h)
-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}}
\qquad(\mathrm{93}^*)
$$

此式使用两个端面的真实法向功和牵引，可直接与能量率对照。它没有将 $\mathcal P:\bar{\mathbf F}'_*$ 与脚注 9 的辅助导数相消。

### 4.3　（94）–（97）的面应力形式

将 $\boldsymbol\ell\cdot[G\mathbf t]$ 用（74）消去。按乘积法则，

$$
\begin{aligned}
\boldsymbol\ell\cdot[G\mathbf t]-\mathcal P:\bar{\mathbf F}'_*
&\doteq-\boldsymbol\ell\cdot(\operatorname{div}\mathbf S+\mathfrak b_0)
-\mathbf S:\operatorname{grad}\boldsymbol\ell-\mathbf A:\mathbf h\\
&=-\operatorname{div}(\mathbf S^T\boldsymbol\ell)-\boldsymbol\ell\cdot\mathfrak b_0
-\mathbf A:\mathbf h.
\end{aligned}
$$

保留原（92）的切向主项，并给出能产生实际侧面牵引的向量

$$
\boldsymbol{\mathcal C}_{\mathrm{tan}}=\mathfrak j_0\Pi-\mathcal F^T\mathcal P\Pi,\qquad
\boldsymbol\tau^*=-\Pi\mathcal P^T\boldsymbol\ell,\qquad
\boldsymbol{\mathcal C}^*=\boldsymbol{\mathcal C}_{\mathrm{tan}}+\mathbf n\otimes\boldsymbol\tau^* .
\qquad(\mathrm{94}^*,\mathrm{95}^*)
$$

$\boldsymbol\tau^*$ 是切向量。对面片边缘外余法线 $\mathbf m$，第二项给出的牵引为 $\mathbf n(\boldsymbol\tau^*\cdot\mathbf m)$。原（94）以 $\boldsymbol\tau=a\mathbf n$ 形式产生同名散度标量，但其对应的边缘牵引恒为零。原（94）只把已有的残差写成散度，残差此前已经进入（93）。

**修正后的驱动力** 由 $2H=\Pi:\mathbf h$ 整理为

$$
\boxed{\begin{aligned}
f_{\mathrm{conf}}^*={}&
\mathbf n_0\cdot[\mathbf C]\mathbf n_0
-4\varepsilon H\langle C_{nn}\rangle
+\boldsymbol{\mathcal C}_{\mathrm{tan}}:\mathbf h\\
&+\operatorname{div}\boldsymbol\tau^*
-\boldsymbol\ell\cdot\mathfrak b_0
-2\varepsilon f'_{\mathrm{exp}}+O(\varepsilon^2).
\end{aligned}}
\qquad(\mathrm{96}^*)
$$

其中前两项也可写成 $[G C_{nn}]$ 到同阶。若要逐一对应（97），在本次功率分配下保留 $e_{\mathrm{mat}}^*=-2\varepsilon f'_{\mathrm{exp}}$，另列体力投影 $-\boldsymbol\ell\cdot\mathfrak b_0$ 和端面权重。没有额外导出一个独立的 $2\mathbf A:\widehat{\mathbf h}$ 阻力。曲率各向异性仍包含在 $\boldsymbol{\mathcal C}_{\mathrm{tan}}:\mathbf h$ 中。将这些项重新命名为内力或外力还要与相应功率定义相容。

### 4.4　不经过脚注 9 的第二条校验

用（31）、（43）、（45）把端值换回层内，注意 $\bar{\mathbf F}^\pm\mathbf n=\boldsymbol\ell$。每一端都满足 $C_{nn}^\pm+\boldsymbol\ell\cdot\mathbf t^\pm=\bar j_0^\pm$。所以（91⁎）中端面两项合并为 $[G\bar j_0]$。对正则层展开

$$
[G\bar j_0]=2\varepsilon\bar j'_{0*}-4\varepsilon H\bar j_{0*}+O(\varepsilon^3),\qquad
\bar j'_{0*}=\bar f'_{0*}-\sum_i(\bar\mu_{i*}\bar C'_{i*}+\bar C_{i*}\bar\mu'_{i*}) .
$$

此处写出三次余项时要求相应三阶导数一致有界。再用 $\mathfrak j_0=2\varepsilon\bar j_{0*}$ 和（43），

$$
f_{\mathrm{conf}}^*\doteq-2\varepsilon\sum_i\bar C_{i*}\bar\mu'_{i*}
\doteq-\sum_i\bar C_{i*}[\mu_i].
$$

这是原文局部纯弹性、端面无耗散、线性厚向运动学与一致正则性共同带来的限制。代入（89⁎）时，$V$ 乘此项与 $J_i\simeq\bar{\mathbf j}_{i0*}\cdot\mathbf n-V\bar C_{i*}$ 中的平流部分相消，留下三维扩散耗散的一阶积分。它不表示一般锐界面的力只能由化学势差驱动。奇异层、梯度能或额外结构耗散会改变前提。

## 5　精确定位原式与修正式的差

第 21–22 页（93）、（96）、（97）按原文合写为

$$
\begin{aligned}
f_{\mathrm{conf}}^{\mathrm{Wu}}={}&[C_{nn}]
+2H\mathfrak j_0-\mathbf A:\mathbf h
+2\mathbf A:\widehat{\mathbf h}\\
&-4\varepsilon H\langle j_0-\mathbf F:\mathbf P\rangle
-2\varepsilon f'_{\mathrm{exp}} .
\end{aligned}
$$

直接减去（93⁎），使用 $\widehat{\mathbf h}=\mathbf h-H\Pi$，得到

$$
\begin{aligned}
f_{\mathrm{conf}}^{\mathrm{Wu}}-f_{\mathrm{conf}}^*
&\doteq R_v+R_P+R_\zeta,\\
R_v&=-\boldsymbol\ell\cdot[G\mathbf t]
\doteq\boldsymbol\ell\cdot(\operatorname{div}\mathbf S+\mathfrak b_0),\\
R_P&=4\varepsilon H\langle\mathbf F:\mathbf P-N\rangle-2H S_A,\\
R_\zeta&=\mathcal P:\bar{\mathbf F}'_*+\mathbf A:\mathbf h .
\end{aligned}
$$

| 误差项 | 在原文中最早需要检查的位置 | 为什么会出现 |
|---|---|---|
| $R_v$ | （A.7）到（A.8），并回查（58）、（79）–（80） | 用 $\mathbf u$ 合并（A.7）的跳跃项，却将固定材料点速度 $\mathbf v_*$ 的侧面和体力功视为同一速度 |
| $R_P$ | （A.10）到第 28 页首式 | 全收缩采用体相应力，减掉的切向收缩采用层内应力。仅当相应切向功匹配时才无误差 |
| $R_\zeta$ | 第 28 页脚注 9 到（81）、（91）–（93） | 将为满足几何分拆而选的 $-\mathcal F\mathbf h$ 与真正的 $\bar{\mathbf F}'_*$ 视为同一个导数 |

该差式逐项比较最终标量，**不应再额外加一次（A.7）遗漏的方向向量功**。那项在完整功率里与储能率配对。另一种等价检查是直接用（96⁎）相减，得

$$
f_{\mathrm{conf}}^{\mathrm{Wu}}-f_{\mathrm{conf}}^*
\doteq4\varepsilon H\langle(\mathbf F\Pi):(\mathbf P\Pi)\rangle
+2\mathbf A:\widehat{\mathbf h}
-\operatorname{div}\boldsymbol\tau^*+\boldsymbol\ell\cdot\mathfrak b_0 .
$$

第一式便于追溯推导，第二式便于查最终结果。具体归到哪一行与点号约定有关，两种约定给出的总差一致。

## 6　同质材料、两相体积能与第三个检验

### 6.1　反例一，静水应力下人为选出的曲面

令 $\mathbf x=\mathbf X$，$\mathbf F=\mathbf I$，$\mathbf P=q\mathbf I$，$j_0$ 为常数，无体力和显式材料梯度。取空间恒定的虚拟法向速度，比较其功率系数。无需假设实际界面已经运动。此时

$$
\begin{aligned}
\boldsymbol\ell&=\mathbf n,\quad
\boldsymbol\ell^\circ=0,\quad
\mathbf v_*=\mathbf v^\pm=0,\quad
\mathbf u=V\mathbf n,\quad
\mathcal F=\Pi,\\
\bar{\mathbf F}'_*&=-\mathbf h+\mathbf h=0,\quad
\mathbf A=2\varepsilon q\Pi,\quad
\mathbf A:\mathbf h=4\varepsilon Hq,\quad
\mathbf A:\widehat{\mathbf h}=0 .
\end{aligned}
$$

令 $L=4\varepsilon Hq$。下表只追踪机械应力相关的 $V$ 系数，常数巨势的面积项彼此抵消。

| 原文位置 | 代数检查 | 留下的差 |
|---|---|---|
| （A.7）的方向向量功 | $\boldsymbol\ell^\circ=0$ | 0 |
| （A.8）的印刷系数 | $\langle\mathbf v\cdot\mathbf t\rangle=0$，本例不受 $-2$ 或 $-4$ 影响 | 0 |
| （A.7）到（A.8）合并速度 | 缺少 $\boldsymbol\ell\cdot[G\mathbf t]=-L$。正确时它与 $-[GN]=+L$ 抵消 | $+L$ |
| （A.9）右边到（A.10）及下一行 | $4\varepsilon H\langle N\rangle=L$，写成全收缩与切向功为 $3L-2L=L$ | 0 |
| 脚注 9 到（91）–（93） | $-2L$ 原本拆成 $-L-L+0$。把第一项从 $\mathcal P:(-\mathcal F\mathbf h)=-L$ 换成 $\mathcal P:\bar{\mathbf F}'_*=0$ | $+L$ |
| （94）–（97） | 改写成散度及命名，不再增减 | 0 |

所以 $R_v=L$，$R_P=0$，$R_\zeta=L$，总差 $2L=8\varepsilon Hq$。若全程改用随面记号，则机械功中 $\mathbf S:\operatorname{grad}\mathbf u=-LV$ 与（A.9）的 $LV$ 先抵消。错误地将前者与始终为零的真实储能变化配对时仍会留下第一笔 $L$。这验证了归因对记号的依赖。

最终直接代入两条力公式复验，

$$
\begin{aligned}
f_{\mathrm{conf}}^{\mathrm{Wu}}
&=4\varepsilon H(j_0-q)-4\varepsilon H(j_0-3q)=8\varepsilon Hq,\\
f_{\mathrm{conf}}^*
&\doteq -4\varepsilon H(j_0-q)+4\varepsilon H(j_0-q)+0=0 .
\end{aligned}
$$

对这组常量场，保留完整 $G$ 时上述端面与切向项也精确抵消。原文给（90）时的速度差是 $8M_\nu\varepsilon Hq$。它对有界 $H,q,M_\nu$ 随厚度消失，因此直接质疑有限厚度一阶精度。

### 6.2　反例二，两个体相与层内共同增加体积能

取保向相容变形、固定外边界变形、无新孔洞。各区域自由能都加 $\Delta f_0=q\det\mathbf F$，$q$ 为同一常数。对固定外边界的内部变化，新增总能仅是常数乘物体体积。外边界反力可改变，内部构型力应不变。记 $J_F=\det\mathbf F$，此符号与通量 $J_i$ 无关。

由 $\Delta\mathbf P=q\operatorname{cof}\mathbf F$ 和 $\mathbf F^T\operatorname{cof}\mathbf F=J_F\mathbf I$ 得 $\Delta\mathbf C=0$。相容梯度的余子式逐行散度为零，相干面上 $\operatorname{cof}\mathbf F\,\mathbf n$ 为两条变形后切线的叉积，两侧相同。故三维机械平衡、牵引连续、化学势及（45）不变。层内中面也有

$$
\begin{aligned}
\Delta\mathfrak j_0&=2\varepsilon q\bar J_{F*},\qquad
\Delta\mathbf A=2\varepsilon q\bar J_{F*}\Pi,\qquad
\Delta\boldsymbol{\mathcal C}_{\mathrm{tan}}=0,\\
\Delta\boldsymbol\tau^*&=-2\varepsilon q\Pi(\operatorname{cof}\bar{\mathbf F}_*)^T
\bar{\mathbf F}_*\mathbf n=0 .
\end{aligned}
$$

显式偏导与体力不变。修正式的每项均不变。原文中 $\Delta(j_0-\mathbf F:\mathbf P)=-2qJ_F$，而新增的 $\mathbf A$ 与偏曲率正交。由此

$$
\boxed{\Delta f_{\mathrm{conf}}^{\mathrm{Wu}}=8\varepsilon Hq\langle J_F\rangle,\qquad
\Delta f_{\mathrm{conf}}^*\doteq0 .}
$$

检验的是**增量**，原有真实两相驱动力可以非零。还可把这笔差追溯到第 5 节各步。记 $\bar J'_{F*}=\partial_\zeta\det\bar{\mathbf F}|_*$。由相干性 $\boldsymbol\ell\cdot(\operatorname{cof}\mathbf F^\pm)\mathbf n=\bar J_F^\pm$，从而

$$
\begin{aligned}
\Delta R_v&\doteq-2\varepsilon q\bar J'_{F*}+4\varepsilon Hq\bar J_{F*},\\
\Delta R_P&\doteq8\varepsilon Hq(\langle J_F\rangle-\bar J_{F*}),\\
\Delta R_\zeta&\doteq2\varepsilon q\bar J'_{F*}+4\varepsilon Hq\bar J_{F*}.
\end{aligned}
$$

两项厚度导数相消，三项合计与原式直接计算相同。脚本第 21 项采用非对角局部矩阵，允许两侧法向变形不同，参数取

$$
\bar{\mathbf F}_*=\begin{pmatrix}3&1&1\\1&2&2\\1&0&3\end{pmatrix},\quad
\operatorname{grad}\boldsymbol\ell=\begin{pmatrix}1&4&0\\1&3&0\\2&2&0\end{pmatrix},\quad
\mathbf h=\begin{pmatrix}3&2&0\\2&1&0\\0&0&0\end{pmatrix}.
$$

取 $\mathbf n=\mathbf e_3$，$\mathbf F^\pm=\bar{\mathbf F}_*\pm\varepsilon\bar{\mathbf F}'_*+\mathbf a^\pm\otimes\mathbf n$ 到一阶，$\mathbf a^+=(1,1,1)^T$，$\mathbf a^-=(1,3,4)^T$。由此 $\bar J_{F*}=15$、$\bar J'_{F*}=73$，两体相行列式零阶为 $19,36$。逐项从余子式矩阵算得 $(-26,200,266)\varepsilon q$，合计 $440\varepsilon q$，与 $8\varepsilon Hq(19+36)/2$ 一致。这是局部迹与余子式的代数检验，未将其假设为完整边值问题的解。

### 6.3　第三个检验，为什么只改（94）仍然不够

考察均匀仿射变形 $\mathbf F=\operatorname{diag}(2,2,1)$，取能量的弹性部分 $q\mathbf F:\mathbf F/2$，故 $\mathbf P=q\mathbf F$，$q>0$。在球面北极 $\mathbf n=\mathbf e_3$、$\mathbf h=H\Pi$。端面法向功 $N=q$，全收缩 $\mathbf F:\mathbf P=9q$，切向两项各为 $4q$，$\widehat{\mathbf h}=0$。此处 $\boldsymbol\tau^*=0$，但邻近点的法线在变化。

令 $\mathbf B=\mathbf F^T\mathbf P$ 在空间恒定。由 $\boldsymbol\tau^*=-2\varepsilon\Pi\mathbf B^T\mathbf n$ 及 $\operatorname{grad}\mathbf n=-\mathbf h$，

$$
\operatorname{div}\boldsymbol\tau^*
=2\varepsilon(\mathbf B:\mathbf h-2H\mathbf n\cdot\mathbf B\mathbf n)
=12\varepsilon Hq .
$$

| 同质曲面检验 | 原（93） | 仅将（94）的全收缩换成 $N$ | 完整改式（96⁎） |
|---|---:|---:|---:|
| $\mathbf F=\mathbf I$ | $8\varepsilon Hq$ | 0 | 0 |
| $\mathbf F=\operatorname{diag}(2,2,1)$ | $20\varepsilon Hq$ | $-12\varepsilon Hq$ | 0 |

这解释了为什么两个原检验都通过之后还需要独立的第三个检验。只改收缩方式可以通过静水和共同体积能两项检查，仍然遗漏曲面侧向牵引。

## 7　希望请教作者的三个问题

1. （58）、（79）、（80）中的中面位置变化率分别跟踪材料点还是几何中面？与（77）配对时，是否已隐含移动切基的变化？
2. （A.10）到第 28 页第一个公式之间，除法向牵引连续外，是否另有切向功相等的条件？
3. 脚注 9 中的导数是否使用了特殊的厚向延拓？它与第 21 页真实变形梯度的厚向导数如何对应？

本讨论限于正则薄层的一阶力。非零奇异界面极限或具体的迁移律还需额外标度及本构。配套脚本可用 Python 和 SymPy 独立运行，包含 21 项代数或算例检查，也核对了各项预期的非零差值。
