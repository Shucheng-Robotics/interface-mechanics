# 式（93）的球面检验

::: lead
在均匀固体中移动假想分界面，总能量不变。我按式（93）算得构型驱动力为 $8\varepsilon Hq$，想请您核对下面两项的代入。
:::

::: setup
![球壳截面。中面半径为 R，厚度为 2ε，法向指向球外。](sphere.svg){.sphere}

## 为什么预期驱动力为零？

固定外边界位移，取中面半径为 $R$、厚度为 $2\varepsilon\ll R$ 的球层。层内外材料、浓度和体巨势密度 $j_0$ 均相同，无体力，也无额外界面能。

$$\mathbf F=\mathbf I,\qquad \mathbf P=q\mathbf I,\qquad q\ne 0.$$

$q$ 为带符号的应力分量。改变 $R$ 仅改变分区，各材料点的位置和储能密度均不变。
:::

## 代入式（93），只剩两项

球面取外法向，$H=-1/R$ 且 $\widehat{\mathbf h}=0$。两侧状态相同，故 $[\mathbf C]=0$。材料沿厚度均匀，显式偏导为零。以下保留至厚度一阶。

::: terms
::: term
**第 2 项**　式（92）给出 $\mathcal C_{\mathrm{tan}}=2\varepsilon(j_0-q)\Pi$。按脚注 6，$\operatorname{div}(\varphi\Pi)\cdot\mathbf n_0=2H\varphi$。

::: line
$\operatorname{div}\mathcal C_{\mathrm{tan}}\cdot\mathbf n_0$ $=4\varepsilon H(j_0-q)$
:::
:::

::: term
**第 4 项**　把 $\mathbf F:\mathbf P$ 理解为三维全收缩，故 $\mathbf I:q\mathbf I=3q$。

::: line
$-4\varepsilon H\langle j_0-\mathbf F:\mathbf P\rangle$ $=-4\varepsilon H(j_0-3q)$
:::
:::
:::

::: result
**两项相加**　$j_0$ 抵消，应力项留下 $(-4+12)\varepsilon Hq$。

::: total
$f_{\mathrm{conf}}=8\varepsilon Hq$ $=-8\varepsilon q/R\ne 0.$
:::
:::

::: question
**想请教您**，按原文约定，这个一阶余量应如何抵消？上述状态是否符合模型的假设？
:::

<details>
<summary>补充核算　式（92）的面构型应力从何而来？</summary>

记 $\Pi=\mathbf I-\mathbf n_0\otimes\mathbf n_0$。由式（54），恒等变形给出 $\mathcal F=\Pi$。依照式（63）后的定义和式（71），层内均匀场的面巨势密度和面应力分别为 $2\varepsilon j_0$ 和 $\mathcal P=2\varepsilon q\mathbf I$。代入式（92），利用 $\Pi^2=\Pi$，

$$\mathcal C_{\mathrm{tan}}=(2\varepsilon j_0\Pi-\Pi^T\mathcal P)\Pi=2\varepsilon(j_0-q)\Pi.$$

由脚注 6，$\operatorname{div}(\varphi\Pi)\cdot\mathbf n_0=2H\varphi$。取 $\varphi=2\varepsilon(j_0-q)$ 就得到第 2 项。

**力平衡也成立。** 按式（52）后的散度约定，$\operatorname{div}(\mathcal P\Pi)=4\varepsilon Hq\mathbf n_0$，与式（74）中的 $-4\varepsilon H\langle\mathbf P\rangle\mathbf n_0$ 恰好抵消。牵引跳跃和体力均为零。

</details>

<details>
<summary>补充算例　两侧材料的弹性模量能否不同？</summary>

可以。取各组分的化学势和通量均为零，三个区域的自由能密度分别为

$$f_0^a(\mathbf F)=q\det\mathbf F+\frac{\kappa_a}{4}\lVert\mathbf F^T\mathbf F-\mathbf I\rVert^2.$$

$a$ 表示内相、球层或外相。取相同的 $q$，允许各区的 $\kappa_a>0$ 不同。在 $\mathbf F=\mathbf I$ 处，第二项及其一阶导数都为零，故各区均有 $j_0=f_0^a=q$、$\mathbf P=q\mathbf I$。固定恒等变形时，总能量 $q|\Omega_0|$ 与 $R$ 无关。

这时第 2 项本身就是零，第 4 项单独给出 $-4\varepsilon H(q-3q)=8\varepsilon Hq$。这一检验只涉及式（93）保留的一阶项，单凭它无法确定一般情形的修正式。

</details>
