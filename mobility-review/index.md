# 界面迁移率与溶质拖曳的文献核查

**研究问题**　由移动层得到的结构阻力与扩散阻力相加、等势加权方差以及由此计算的速度，哪些已有先例，哪些值得继续做？

[文献表 CSV](references.csv)　·　[BibTeX](references.bib)　·　[独立检验脚本](check_drag.py)　·　[95 组解](bvp-results.csv)　·　[原匹配渐近草稿第 8 节](../sharp-limit/index.html#s8)　·　[已公开的平层计算](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/)

> **结论。** 本征阻力与溶质拖曳相加已有明确先例。非守恒有序度和守恒浓度各给出一个正积分，至少在 2000 年已有明确公式。有限层内等势时的加权方差也可由 2012 年发表的系数矩阵一步消元得到。建议把研究目标收窄为确定可测量的界面信息，检验哪些不同微观结构具有相同的宏观响应，怎样用独立通量和受控力学试验区分它们。本稿给出两组反例和一项可证伪的载荷预测。它们的文献优先权尚待进一步确定。

## 1　问题、检索范围与证据标准

本次按问题进行结构化检索，检索截止 2026 年 12 月 16 日。核心清单包括 32 篇期刊文章和 1 篇另列的预印本，覆盖 1962–2026 年。对最接近的工作逐式比对，对其余工作使用公开正文、摘要或书目以确定研究范围。原始论文与同题作者稿计一次。第 8 节列出每篇在本报告中的作用与证据等级。本次没有穷尽 Web of Science、Scopus、所有付费全文或非英语早期论文，文献清单不能用作全球优先权证明。

**检索入口。** 检索期刊出版页、APS、NIST、PubMed/PMC、arXiv、大学机构库、中文《金属学报》以及相邻方向作者稿。用 Crossref 和出版页核对书目信息。沿最相关工作的引文追溯金属学和相场两条路径。以驱动力、通量、边界条件和体相扣除为比较单位。仅讨论静态偏聚、晶粒尺寸拟合或相场数值实现而不约束本问题的论文，不作为优先权依据。

| 检索线 | 核心英文词组或中文词组 | 判断问题 |
|---|---|---|
| 晶界拖曳 | solute / impurity drag, grain boundary mobility, intrinsic mobility, Cahn, Lücke, Stüwe | 阻力相加是否已经存在？ |
| 相变耗散 | trans-interface diffusion, diffusional dissipation, interface friction, solute trapping, partial drag | 控制体与参考浓度如何选？ |
| 弥散层到锐界面 | phase field, Onsager coefficients, kinetic cross coupling, excess dissipation, interfacial permeability | 等势消元、三个矩与奇异标度是否已有？ |
| 受力界面 | configurational forces, coherent solids, strain energy, applied stress, segregation | 应力耦合的潜在创新具体在哪里？ |
| 反问题及验证 | force–velocity, Fourier, inverse problem, segregation profile, identify solute drag parameters, atom probe, memory | 哪些响应数据能区分不同的层？ |
| 中文文献与近年工作 | 非平衡界面动力学、溶质拖曳、跨界面扩散、界面迁移率 | 检查新模型、材料证据及术语差异 |

## 2　先把被比较的物理量固定下来

以下为原计算的单溶质版本。法向从负侧指向正侧，$V=V_\nu$，$[q]=q^+-q^-$。在参考构形中，$j_n$ 是相对材料的法向扩散通量，$J=j_n-VC$ 是相对于移动界面的通量。二者单位相同，零值条件不同。$\mu$ 是与独立浓度共轭的扩散势。置换合金须先选独立组分及参考组元，统一摩尔体积和温度因子。本文 $D$ 由 $j_n=-D\partial_\zeta\mu$ 定义；若文献给的是 Fick 扩散率，必须用热力学因子换算。

前一稿的力为 $\mathscr F=[C_{nn}]+2H\gamma+\operatorname{div}_s\mathbf c$，$C_{nn}=\mathbf n\cdot\mathbf C\mathbf n$，$\mathbf C=(f_0-\mu C)\mathbf I-\mathbf F^T\mathbf P$，$\mathbf c=-D_{S^2}\gamma$。等势、平面且无应力时，$\mathscr F$ 简化为两侧巨势之差。若有外部搬运参考场，还要把该外功单列。不要在以下表述中把实验施加的任意压力直接认作 $\mathscr F$。

**适用假设。** 单独处理固定正厚度的有限层，或在奇异极限下取 $D_\delta^{-1}=D_{\mathrm{bulk}}^{-1}+r(\phi)/\delta$、$z=\zeta/\delta$。前者的阻力测度为 $dR=d\zeta/D$，后者为 $dR=r(\phi)dz$。要求 $0<R_0=\int dR<\infty$，$dR\ge0$，无面储存和主阶面内通量，层内准稳态。局部耗散由两个对角项组成，$\beta=\int b(\phi)\phi_z^2dz\ge0$ 描述结构弛豫。记 $R_k=\int C^k dR$。浓度可以由弹性、温度或速度改变。

$$
\begin{aligned}
\mathcal D_s&=-[\mu]J+\mathscr F V
=\beta V^2+\int(J+VC)^2dR,\\
\begin{pmatrix}-[\mu]\\ \mathscr F\end{pmatrix}
&=\underbrace{\begin{pmatrix}R_0&R_1\\R_1&\beta+R_2\end{pmatrix}}_{\mathbf K}
\begin{pmatrix}J\\V\end{pmatrix}.
\end{aligned}
$$

矩阵来自守恒、局部输运律和构型力投影。不能仅从一个标量功率表达式推出所有矩阵元。此处对角指微观无独立交叉系数。宏观 $R_1$ 一般非零，来自耦合通量 $J+VC$。近平衡时用平衡剖面得到线性阻力矩阵，有限速度时要重新解剖面。

$$
C_*=\frac{R_1}{R_0},\quad L=1/R_0,\qquad
B=\beta+b_{\mathrm{diff}},\qquad
b_{\mathrm{diff}}=R_2-\frac{R_1^2}{R_0}=\int(C-C_*)^2 dR.
$$

$$
\boxed{J=-L[\mu]-C_*V,\qquad \mathscr F+C_*[\mu]=BV.}
$$

$B$ 是消元后的阻力，即矩阵的 Schur 补。等势时 $\mathscr F/V=B(V)$ 为割线阻力，微分阻力是 $d\mathscr F/dV=B+VB'$。低速线性范围内二者相同。正耗散约束割线阻力的符号，并不保证微分阻力处处为正。

### 2.1　端面控制方式决定测到哪一个迁移率

若控制 $J=-c_{\mathrm{ref}}V$，与速度共轭的力是 $\mathscr F+c_{\mathrm{ref}}[\mu]$。配方直接得到

$$
\frac{\mathscr F+c_{\mathrm{ref}}[\mu]}{V}
=\beta+\int(C-c_{\mathrm{ref}})^2dR
=B+R_0(c_{\mathrm{ref}}-C_*)^2 .
$$

| 控制方式 | 结果 | 常见误判 |
|---|---|---|
| $[\mu]=0$ | $J=-C_* V$，测得 $B$ | 端面等势不保证层内处处等势 |
| $J=0$ | $\mathscr F/V=\beta+R_2$ | 相对通量为零仍允许 $j_n=VC$ |
| $j_n^-=0$ | $c_{\mathrm{ref}}=C^-$，使用 $\mathscr F+C^-[\mu]$ | 固相侧无扩散通常不满足等势 |
| 同相均匀远场、两端扩散通量为零 | $c_{\mathrm{ref}}=C_\infty$ | 无限域要先写收敛的偏差积分 |
| $j_n^-=j_n^+=0$ 且 $[C]\ne0$ | $V=0$ | 在稳态条件下无法任意指定非零速度 |

同一平衡剖面下的低速比较可用共同矩阵。有限驱动改变了剖面，不能在不同工况之间直接复用同一组 $R_k$。无限域若 $R_0\to\infty$ 而 $A_L=\int_{-L}^L(C-C_\infty)dR$ 有界，则截断窗口内的方差积分为 $\int_{-L}^L(C-C_\infty)^2dR-A_L^2/R_0(L)$。当第一项收敛时，极限与远场参考积分相同。这只比较固定剖面的积分，不能证明边值问题等价。


## 3　哪些结论已经发表

### 3.1　阻力相加与平方偏差积分

**Cahn（1962），晶界。** [论文](https://doi.org/10.1016/0001-6160%2862%2990092-5)式（22）–（24）先分解外压 $P=P_0(V)+P_i(V,C_\infty)$，本征部分 $P_0=\lambda V$。用其低、高速插值可写成

$$
P/V\simeq\lambda+\alpha C_\infty/(1+\beta_{\mathrm{C}}^2 V^2).
$$

这里 $\beta_{\mathrm{C}}$ 是速度尺度参数，与本稿结构阻力 $\beta$ 无关。低速阻力相加在这一框架中早已出现。结合其稀溶液输运关系，远场无通量时 $j_n=V(C-C_\infty)$，令 $m=D_{\mathrm{tr}}C/(k_BT)$，耗散中即有 $N_v\int (C-C_\infty)^2/m\,dx$ 的阻力项，$N_v$ 为单位体积格点数。以 $C_{\mathrm{eq}}=C_\infty\exp[-E/(k_BT)]$ 代入可核对其式（15）的双曲正弦平方。一般拖曳曲线不必严格服从该插值。[Lücke 与 Stüwe（1971）](https://doi.org/10.1016/0001-6160%2871%2990041-1)进一步处理了杂质控制的晶界运动和测量解释。

**Ahmad 等（1998），快速凝固。** [期刊第 3440 页](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=150730#page=5)式（25）–（28）在固侧扩散通量为零时给出 $v_mJ_{\mathrm{paper}}=V(c-c_S)$ 和 $\mu_z=-V(c-c_S)/(M_2 c(1-c))$。代入式（32）–（35），在该文的边界近似下得到

$$
-\Delta F_S/V\simeq a_{\mathrm{A}}/M_1+
\int\frac{(c-c_S)^2}{M_2c(1-c)}dz,\qquad
a_{\mathrm{A}}=\int \phi_z^2 dz .
$$

这里 $J_{\mathrm{paper}}$ 对应材料扩散通量。上式是本稿合并作者方程的结果，中心取 $c_S$。若剖面严格单调且两端浓度不等，正权平均 $C_*$ 位于两端之间，一般不能同时要求 $C_*=c_S$ 和等势。

**Cahn 与 Novick-Cohen（2000），曲率驱动的反相畴界。** 这是最直接的概念和公式先例。[论文](https://doi.org/10.1016/S1359-6454%2800%2900144-0)及[机构摘要](https://cris.technion.ac.il/en/publications/motion-by-curvature-and-impurity-drag-resolution-of-a-mobility-pa/)明确讨论守恒量和非守恒量各自贡献的拖曳。校样第 13 页式（39）用 $v$ 表示有序度、$u$ 表示成分。沿用该文的归一化，

$$
\frac1M=\int_{\mathbb R}\frac{v_x^2}{Q_2(u,v)}\,dx+
\int_{\mathbb R}\frac{(u(x)-u(-\infty))^2}{\varepsilon^2Q_1(u,v)}\,dx .
$$

第一项对应结构弛豫，第二项对应守恒浓度再分布。其 $\varepsilon$ 属于该文的梯度能和尺度设定，不能直接等同我们的匹配管半宽。其两侧主阶浓度相同，扩散阻力以体相浓度为中心。用相场渐近展开和耗散两种方式获得两项相加，也有前例。

**金属固态相变。** [Hillert 与 Sundman（1976）](https://doi.org/10.1016/0001-6160%2876%2990108-5)、[Hillert（1999）](https://doi.org/10.1016/S1359-6454%2899%2900336-5)、[Hillert 等（2001）](https://doi.org/10.1016/S1359-6462%2801%2901022-3)讨论了自由能耗散、溶质拖曳以及界面和外侧溶质峰的划分。[Svoboda 等（2002）](https://doi.org/10.1016/S1359-6454%2801%2900396-2)把偏聚与拖曳归入锐界面有效迁移率及与两侧扩散场相接的边界条件。[Odqvist 等（2003）](https://doi.org/10.1016/S1359-6454%2802%2900507-4)的相关推导见[学位论文第 2.3 节](https://www.diva-portal.org/smash/get/diva2:9526/FULLTEXT01.pdf#page=17)式（2.7）–（2.15）。总耗散分为界面扩散与界面摩擦，允许生长侧有通量。单溶质、常摩尔体积、两端等扩散势时同样可消去通量得到中心矩。[Loginova 等（2003）](https://doi.org/10.1016/S1359-6454%2802%2900527-X)也在铁素体相变中直接比较相场与拖曳模型。不能将层外溶质峰的耗散和界面内阻力重复计入。

### 3.2　最接近等势方差的已发表方程

[Brener 与 Boussinot（2012）作者稿第 2–3 页](https://arxiv.org/pdf/1207.0367#page=3)式（6）–（8）、（16）–（18）将非守恒相场与守恒浓度约化为界面 Onsager 方程。把他们的局部动力学交叉系数设为 $M_\phi=M_C=0$，保留其用 $T$ 归一化的能量单位，写 $\beta=\tau\int(\phi_0')^2dx,\ R_k=\int C_0^k/D(\phi_0)\,dx$。下标 0 表示平衡剖面。

$$
\begin{aligned}
j_n&=-J_B+VC,\qquad J=-J_B,\\
\delta\mu/T&=-R_1 V+R_0J_B,\\
\delta\mu_A/T&=(\beta+R_2)V-R_1J_B .
\end{aligned}
$$

他们的 $\mu=\mu_B-\mu_A$ 是扩散势，$\mu_A=f-C\mu$ 为巨势。约定两边法向和功率符号一致，$\delta\mu=0$ 时

$$
J_B=\frac{R_1}{R_0}V,\qquad
\boxed{\frac{\delta\mu_A}{TV}=\beta+R_2-\frac{R_1^2}{R_0}.}
$$

作者没有必要使用“加权方差”这个名字，结果已经包含在原方程中。这里用的是他们的**局部平面、有限窗口、近平衡**版本。式（19）及其后数值算例采用的外侧约束不同。不能由此声称他们已经解了我们的全部有限速度或有限变形边值问题。

**有交叉项时的检验。** 记 $H_k=\int(\phi_0')^2 C_0^kdx$，保留其互易交叉系数 $M$ 与界面尺度 $W$。再次等势消元得到

$$
B_{\mathrm{cross}}=\beta+R_2-2MW H_1-\frac{(R_1-MWH_0)^2}{R_0}.
$$

即使局部耗散保持正定，也未必能把新增项解释为两个独立正阻力。这个更一般的先例提供了检验我们模型是否漏项的基准。

**过剩与总量。** [Boussinot 与 Brener（2013）式（15）–（21）](https://arxiv.org/pdf/1305.5052#page=5)将两侧体相延拓到分界面并扣除其耗散。差值定义的界面矩阵可能非正定。我们的方差需要非负有限测度。若奇异阻力在极限中占主导且有界体相部分随管厚消失，可以得到这一正权结构。对于任意有限厚度窗口，必须报告是否扣除了体相，以及改变窗口和分界面后会发生什么。用这些不同定义得到的负超额系数不能直接解读为局部负耗散。

### 3.3　集中迁移阻力与系数 1/12

[Hulikal 等（2016）式（3）、（16）、（19）–（23）](https://arxiv.org/pdf/1610.00592#page=9)在 Li–Sn 电极的 Cahn–Hilliard 模型中取 $M=M_0/(1+\chi|c_x|/\Delta c_0)$，得到 $K_1=2M_0/\chi,\ K_2=6M_0/\chi$。令 $\Delta c_0>0$，单调平衡层的附加阻力测度为 $dR=\chi\,dc/(M_0\Delta c_0)$。因此

$$
R_0=\chi/M_0,\quad C_*=(c^-+c^+)/2,\qquad
b_{\mathrm{diff}}=\frac{\chi\Delta c_0^2}{12M_0},\qquad
L b_{\mathrm{diff}}=\Delta c_0^2/12.
$$

也可将 $j^+-j^-=V\Delta c_0$ 代入他们的耗散分解来核对。该例没有我们的独立非守恒结构阻力。它已覆盖原平层线性剖面的系数关系。上一稿的 $1/20$ 来自另一种权重 $6u(1-u)du$，$13/60$ 是加上 $1/6$ 的算例，均不构成独立发现。

[Steinbach 等（2012）](https://doi.org/10.1016/j.actamat.2012.01.035)研究有限界面耗散，[Mukherjee 等（2023）](https://arxiv.org/pdf/2303.09671#page=29)讨论不同相场构造下的势跳、溶质俘获和拖曳。[Li 等预印本（2024）式（10）–（15）](https://arxiv.org/pdf/2405.11568#page=7)给出单侧近似下相对于固相参考浓度的平方差耗散。[Zhu 等（2026）](https://www.repository.cam.ac.uk/items/6a57a141-ee80-42eb-a140-47908a0fb47c)用一维 Onsager 耗散和跳跃匹配比较锐界面与两类相场模型。单独提出“跨层扩散有限、化学势可跳跃、用相场计算界面参数”也不足以确立新颖性。

### 3.4　哪些相近物理量不能混用

- 晶界拖曳的常见条件是远场同相、端点成分相同。凝固相界面可以具有不同端点浓度和单侧零扩散通量。前一稿算例 $C^-=1,C^+=2$ 属于相变浓度变化，不能据此声称已经再现经典同相晶界的拖曳峰。
- 这里的 $b_{\mathrm{diff}}$ 是力除以速度的量。快速凝固文献中 partial drag 常指某个热力学力被分配给拖曳的无量纲比例。固定剖面下的加权方差不能直接充当该比例。参见[王海丰等（2025）](https://www.ams.org.cn/article/2025/0412-1961/0412-1961-2025-61-1-29.shtml)和[Cui 等（2026）](https://doi.org/10.1016/j.actamat.2026.122472)。
- [Fried 与 Gurtin（1999）](https://doi.org/10.1023/A:1004535408168)给出相干固体界面、扩散与构型力的联系。[Heo 等（2011）](https://doi.org/10.1016/j.actamat.2011.08.045)研究弹性应变对偏聚和拖曳的作用。把标量驱动力换为构型力、加上曲率或弹性三个动作本身不能支撑首次性。
- 多组分交叉输运已有[Taghizadeh 等（2026）式（3）–（8）](https://pmc.ncbi.nlm.nih.gov/articles/PMC13230941/)。其纯平面晶界采用快晶界扩散和近乎冻结的体扩散。我们的局域高阻层假设必须由法向迁移率的测量支持，切向扩散快不等价于法向穿透快。


## 4　只测宏观迁移率会漏掉什么

**即使知道全部三个独立的线性矩阵元，仍不能一般地分开 $\beta$ 和 $b_{\mathrm{diff}}$。** 从 $\mathbf K$ 可知 $R_0,R_1,\beta+R_2$，还缺一个来源独立的约束。下表给出两条具有相同端点、相同渗透率、相同线性矩阵的单调平衡剖面。横坐标 $s\in[0,1]$ 已按累计阻力归一化，$dR=ds$。

| 剖面 $g(s)$ | $C_*$ | $b_{\mathrm{diff}}(0)$ | $\beta$ | $B(0)$ |
|---|---:|---:|---:|---:|
| $1+s$ | $3/2$ | $1/12$ | $1/6$ | $1/4$ |
| $1+3s^2-2s^3$ | $3/2$ | $17/140$ | $9/70$ | $1/4$ |

两者均给出 $K_{11}=1,K_{12}=3/2,K_{22}=5/2$。测量完整的线性矩阵可核对互易性、边界条件和耦合，但不会自动完成机制分离。需要额外知道平衡剖面与法向阻力的对应，或独立标定结构弛豫。纯材料迁移率只能作为对照，因为添加溶质本身可能改变结构弛豫。

若独立给出层内真实浓度范围 $l\le C\le u$，积分 $(C-l)(u-C)\ge0$ 即有

$$
l\le C_*\le u,\quad
0\le b_{\mathrm{diff}}\le R_0(C_*-l)(u-C_*),
$$

$$
\boxed{\max\big\{0,B-R_0(C_*-l)(u-C_*)\big\}\le\beta\le B.}
$$

这是标准有界方差不等式的一项应用。若出现偏聚峰，$u$ 可能远大于两相端点，不能把端点误作上界。若独立测得的 $\beta$ 或 $C_*$ 明显越界，应核查控制体和单位、局部交叉系数、瞬态储存及测量误差。这个判据适用于正权模型。

## 5　新算例与候选研究问题

本节为本次推导。重点是如何设计能区分模型的观测量。这里没有主张有关数学变换、拖曳峰或力速谱的首次性。[Démery 与 Dean（2010）式（23）](https://arxiv.org/pdf/1004.0132#page=3)已有移动夹杂与线性耗散场的 Fourier 拖曳核。[Korzhenevskii 等（2011）式（74）–（75）](https://arxiv.org/pdf/1102.5184#page=9)将凝固拖曳与共移浓度场平方积分联系起来。[Alkayyali 与 Abdeljawad（2021）](https://doi.org/10.1103/PhysRevLett.127.175503)已研究非理想溶液、非对称偏聚和拖曳峰。本节讨论有限总阻力、端部等势和结构固定的特定观测问题。

### 5.1　从平衡剖面算出有限速度拖曳

考虑前稿第 8 节的内层模型。令 $a>0$ 为常数，化学能为 $a(C-g)^2/2$，另有驱动偏置。$g$ 是在两端外加扩散势均为零时的平衡浓度。假定主阶结构、法向阻力分布与结构阻力不随速度改变，且阻力在过渡区为正。取

$$
s=\frac{1}{R_0}\int_{-\infty}^z r(\phi(t))dt,\qquad
p=\frac{VR_0}{a},\qquad u=\mu/a,\qquad C=g(s)+u .
$$

有限厚度版本把积分换为从负端到当前点的累计阻力。$s$ 不是一般的几何坐标。由 $d\mu=-j_n dR$，

$$
u_s=-\frac{R_0}{a}J-p(g+u),\qquad u(0)=u(1)=0 .
$$

由积分条件有 $-J/V=\bar C=\int_0^1 C\,ds$，故 $u_s=-p(C-\bar C)$。对该式用基函数 $\exp(2\pi i k s)$ 展开。只要求 $u$ 的端点相等以消灭分部积分边界项，$g$ 两端可不同。令 $g_k=\int_0^1g(s)e^{-2\pi i k s}ds$。对 $k\ne0$，

$$
2\pi ik(C_k-g_k)=-p C_k,\qquad
C_k=\frac{2\pi ik}{p+2\pi ik}g_k .
$$

由 Parseval 恒等式以及原微分方程的积分因子分别得到

$$
\boxed{b_{\mathrm{diff}}(V)=R_0\sum_{k\ne0}|g_k|^2
\frac{(2\pi k)^2}{(2\pi k)^2+p^2}},
\qquad
\boxed{-\frac{J}{V}=\frac{\int_0^1 e^{ps}g(s)ds}{\int_0^1e^{ps}ds}.}
$$

在 $V=0$ 处取连续延拓。前式只含谱幅值，后式保留剖面的方向信息。对固定的非恒定 $g$，扩散割线阻力是速度的偶函数，随 $|V|$ 严格下降。拖曳力 $V b_{\mathrm{diff}}$ 本身可以先增后减。该结论需要二次化学能、固定剖面与有限总阻力。常见的浓度依赖迁移率、非理想热力学、结构重排或单侧供给都会改变推导。

**两个极限。** 若 $g(0)=g(1)$ 且 $g$ 具有平方可积的一阶导数，$p^2 b_{\mathrm{diff}}/R_0\to\int_0^1|g_s|^2ds$，所以高速度拖曳力衰减。若 $g=g(0)+\Delta s$，则直接求解可得 $Vb_{\mathrm{diff}}=a\Delta^2(\tfrac12\coth(p/2)-1/p)$，低速系数为 $R_0\Delta^2/12$，高速拖曳力趋向 $\operatorname{sgn}(V)a\Delta^2/2$。这解释了上次线性目标场算例的饱和，不能据此导出所有同相晶界的高速行为。这些是先取主阶模型后对 $p$ 取极限的结果，没有证明速度与厚度极限可交换。

### 5.2　低速矩阵完全相同，有限速度能否不同

取 $R_0=a=1,\ \beta=1/6$，以下数字均无量纲。令 $g_n=1+\sin^2(n\pi s)$，$n=1,2$。两者的端值、平均值、浓度取值分布和低速矩阵完全相同，扩散阻力均从 $1/8$ 起步。直接代入

$$
b_n(p)=\frac{1/8}{1+(p/(2\pi n))^2}.
$$

每个单谐波给出一个 Cahn 型有理函数。这里来自限定模型的精确解，没有拟合真实材料。取 $p=2\pi$，单峰和双峰的扩散阻力分别为 $0.0625$ 与 $0.1000$，相差 $60\%$。计入结构阻力后，总阻力分别为 $0.22917$ 与 $0.26667$，相差约 $16.36\%$。拖曳力峰的位置分别为 $2\pi$ 和 $4\pi$。峰指纯拖曳力，不一定出现在加上 $\beta V$ 的总驱动力曲线上。

![连续线是谱公式，空心点是独立内层边值求解。单峰和双峰仅改变浓度变化在阻力坐标中的排列。](drag-spectrum.svg)

### 5.3　整条力速曲线完全相同，通量能否不同

令

$$
g_\pm(s)=1+\sin^2(\pi s)\big[1\pm0.8\sin(2\pi s)\big].
$$

二者互为镜像，所有 $|g_k|$ 相等。因此所有带符号速度下的扩散阻力和总力完全相同。这里固定 $\beta$、界面法向、两端势和其他参数，单独镜像剖面。$p=2\pi$ 时得到

| 剖面 | $b_{\mathrm{diff}}$ | $B$ | $-J/V$ | $J$ |
|---|---:|---:|---:|---:|
| $g_+$ | 0.11850 | 0.28517 | 1.13 | −7.1000 |
| $g_-$ | 0.11850 | 0.28517 | 1.37 | −8.6080 |

所以力速曲线本身不足以辨认偏聚发生在哪一侧。两侧浓度均为 1，实际材料通量 $j_n^\pm=J+V$ 并不为零。这是一对由外场供给、两端扩散势受控的局部边值问题。它们不能作为远场零通量晶界实验的直接预言。验证时应先在双储库或数值边界中实现相应供给。

**理想可识别性及其限度。** 给定 $R_0/a$，若能在一段连续的速度区间无噪声测得 $J/V$，则已知 $g$ 在有限区间上的指数矩变换。两个紧支撑可积剖面的变换如在开区间相等，解析延拓可知所有矩一致，故二者几乎处处相等。此论证只识别累计阻力坐标中的 $g$。有限噪声下逆问题病态，实际宜只反演少量受约束的系数，并用未参与拟合的反向通量或独立剖面验证。未知的 $r(z)$ 与物理空间剖面无法靠该变换分别恢复。

### 5.4　怎样用有限变形提出可证伪的新预测

取相干单轴法向拉伸支，$l=|\mathbf F\mathbf e_3|>0$，固定切向变形，轴向名义牵引为 $T$。设 $c_0,\alpha,l_0$ 随相变量变化，暂取 $a,k>0$ 为常数。在这条受限变形路径上用

$$
f=\frac{a}{2}(C-c_0)^2+
\frac{k}{2}\big[l-l_0-\alpha(C-c_0)\big]^2+f_{\mathrm{bias}}(\phi).
$$

这是一维力学子问题，完整三维材料还要补充其他变形方向的稳定能量。由 $T=\partial_l f$，$\mu=\partial_C f$，得到 $C_{\mathrm{eq}}=c_0+(\mu+\alpha T)/a$。在每个 $T$ 以独立相偏置调回共存，保持共同 $\mu$ 不变，再测微小驱动。若 $\beta,r,\phi$ 不随 $T$ 变，记 $\langle\cdot\rangle_r=R_0^{-1}\int(\cdot)dR$，则

$$
\frac{d C_*}{dT}=\frac{\langle\alpha\rangle_r}{a},\qquad
B(T)=\beta+R_0\operatorname{Var}_r(c_0+\alpha T/a),
\qquad
\boxed{B''(T)=\frac{2R_0}{a^2}\operatorname{Var}_r(\alpha)\ge0.}
$$

例如 $dR=ds,\ a=1,\ c_0=1+s$。取 $\alpha=1$ 或 $1+0.5\cos(2\pi s)$，两者 $C_*'=1$，但 $B''$ 分别为 $0$ 与 $0.25$。程序对这两个数进行了积分和差分核查。若载荷显著改变阻力分布、局部结构和结构弛豫，该符号限制失效。这个小模型最有价值的地方是提供一个可以被数据推翻的载荷预测，未完成三维弹性验证。


## 6　创新性判断与优先级

| 拟议主张 | 判定 | 要达到的证据水平 |
|---|---|---|
| 结构阻力与溶质拖曳相加 | 已有直接公式 | 作为回归基准，复现 Cahn 与 Novick-Cohen 式（39） |
| 微观剖面积分得到宏观系数 | 已有明确先例 | 在同一单位、同一边界条件下复现前人系数 |
| 等势加权方差和 $1/12$ | 已有方程的特例 | 可作为清晰解释和测试，不宜独立申报原创 |
| 有限变形、各向异性、跨层阻力共存的闭合 | 有组合研究空间 | 写出统一能量与边界功，处理交叉耦合，对比分界面选取，在不同加载路径下给出独立预测 |
| 线性系数相同但曲线不同，力速曲线相同但通量不同 | **优先验证** | 在同一可控制模型中演示两类不可分辨性，定量检验联合测量能否在噪声下区分它们 |
| 牵引下 $B''$ 与局部化学膨胀方差的关系 | **力学方向候选** | 先验证固定剖面假设，再与完整弹性和输运耦合模型比较 |

建议把主问题表述为**在什么边界条件下，宏观力、界面速度和穿透通量足以区分不同的界面内部耗散机制？** 当前可成立的是有条件的数学推论和数值反例。没有证据可以宣称已经首次建立普适界面迁移率理论。

## 7　验证计划与失败判据

| 顺序 | 做什么 | 保持独立的观测量 | 何时要修改模型 |
|---|---|---|---|
| 1　文献基准 | 用同一求解器分别实现同相远场无扩散、固侧无扩散与等势双储库。统一摩尔体积、法向和驱动力 | 复现第 3 节三类参考浓度和正负速度，加测 $V=0$ 的渗透率 | 守恒或总功率未闭合，先修订符号、控制体或边界条件 |
| 2　全场收敛 | 不预设平衡剖面，联立序参量、浓度、外相扩散和机械平衡。固定 $\delta$ 加密网格，再减小 $\delta$，改变匹配管宽度和分界面 | 独立输出法向速度、势跳、两侧通量、层内与外相耗散，比较 $D=O(1)$ 与局部 $D=O(\delta)$ | 切换标度后阻力未按预期消失或保留，或结果随任意积分窗口变化 |
| 3　机制与可识别性 | 小驱动下施加两组线性独立的化学及构型载荷，正反向重复。用第三种约束盲测 | 独立拟合四个矩阵元后再查互易性。测平衡浓度与法向迁移率，独立估计结构阻力 | 测量误差不能解释矩阵不互易、越过方差界或无法预测第三工况 |
| 4　非线性观测 | 在两类成对剖面上扫描速度，比较力单独拟合与力加通量拟合。对速度与通量分别加噪，并留出反向数据 | 回收剖面少数模态、置信区间和留出数据误差。检查受控端面是否实际满足等势 | 如果通量差小于噪声或外相无法供给，明示不可识别范围，换观测量 |
| 5　力学检验 | 至少取正负牵引和零牵引，每一点先找新的共存态，加入曲面和取向依赖 | 同步记录 $C_*(T),R_0(T),\beta(T),B(T)$ 和剖面，区别曲率驱动力变化与阻力变化 | 牵引改变扩散或结构时，重新推导含这些变化的载荷响应 |
| 6　时间与真实材料 | 做加载阶跃、卸载、反向和频率扫描。用独立温度或成分组验证 | 稳态前等待时间、迟滞、偏聚剖面、界面速度及其误差 | 出现长期记忆需引入储存、内变量或历史核。不能用单条稳态曲线外推瞬态 |

**材料数据怎么选。** 优先选一个体系做闭环，避免从不同合金拼接参数。[Benrabah 等（2026）](https://doi.org/10.1007/s11661-026-08290-0)已联合铁素体长大与原子探针偏聚数据约束拖曳参数，因此简单的速度与成分联合拟合也有先例。这里优先争取独立法向通量或受控应力数据。若从晶界入手，[Kern 等（2024）](https://doi.org/10.1016/j.actamat.2024.119826)的奥氏体中磷含量和温度系列可作留出检验。须另核对界面能和晶界类型，不能把同一长大曲线反演的参数再当作独立输入。[Mavrikakis 等（2020）](https://doi.org/10.1016/j.mtla.2019.100541)给出移动再结晶界面的 Sn 偏聚观测，可参考其剖面测量。[Sinclair 与 Rottler（2025）](https://doi.org/10.1103/c4jh-g8fr)提醒低温下短时间的表观迁移率可能受记忆影响。

**已完成的验证。** 在本目录运行 `python check_drag.py`，需要 NumPy、SciPy、Matplotlib。代码以 $J$ 为未知参数，同时满足两端 $u=0$，用配点法独立求解输运边值问题，再用 4097 个点重构积分。五个剖面各 19 个带符号速度，合计 95 组。谱公式与边值解的扩散阻力最大绝对差约 $4.83\times10^{-12}$，指数矩预测通量最大绝对差约 $1.35\times10^{-10}$，投影力与速度乘阻力最大绝对差约 $4.23\times10^{-11}$。数据中的 $V=0$ 取平衡方差，不执行除零。还检查了相同矩阵的两种分解以及第 5.4 节的阻力曲率。

**没有完成的验证。** 目前只求解了已约化的准稳态内层输运方程。没有把结构当作未知量联立求解，没有证明完整偏微分方程的收敛，没有完成带噪反演和独立材料预测。95 组结果是给定模型的数学一致性检查，不能充当材料验证。

## 8　文献索引与使用层次

编号与 [CSV](references.csv) 和 [BibTeX](references.bib) 一致。A 指核对正文或作者版本的关键公式，B 指用于讨论已知范围、材料证据或研究史的正文、摘要与书目，C 指相邻领域的数学类比。预印本单独标注。部分期刊页可能需要机构权限，第 3 节优先提供可核对的公开版本。文献号与期刊 DOI 对应，公式所在位置按实际查阅的版本标注。


| 编号 | 作者及年份 | 证据 | 论文与查阅用途 |
|---:|---|:---:|---|
| 01 | Cahn · 1962 | A | [The impurity-drag effect in grain boundary motion](https://doi.org/10.1016/0001-6160%2862%2990092-5) · 晶界本征压力与溶质压力，式（15）–（16）、（22）–（24） |
| 02 | Lücke 等 · 1971 | B | [On the theory of impurity controlled grain boundary motion](https://doi.org/10.1016/0001-6160%2871%2990041-1) · 杂质控制晶界运动与实验解释 |
| 03 | Langer 等 · 1975 | B | [Theory of departure from local equilibrium at the interface of a two-phase diffusion couple](https://doi.org/10.1016/0001-6160%2875%2990041-3) · 两相扩散偶局部非平衡的早期处理 |
| 04 | Hillert 等 · 1976 | B | [A treatment of the solute drag on moving grain boundaries and phase interfaces in binary alloys](https://doi.org/10.1016/0001-6160%2876%2990108-5) · 移动晶界与相界的拖曳、扩散耗散 |
| 05 | Ahmad 等 · 1998 | A | [Solute trapping and solute drag in a phase-field model of rapid solidification](https://doi.org/10.1103/PhysRevE.58.3436) · 单侧无扩散通量，式（25）–（35） |
| 06 | Fried 等 · 1999 | B | [Coherent Solid-State Phase Transitions with Atomic Diffusion: A Thermomechanical Treatment](https://doi.org/10.1023/A:1004535408168) · 扩散、相干界面和构型力的热力学框架 |
| 07 | Hillert · 1999 | B | [Solute drag, solute trapping and diffusional dissipation of Gibbs energy11This paper is based on the Hume–Rothery Lecture presented at the 128th TMS Annual Meeting, 1 March 1999, San Diego, U.S.A.](https://doi.org/10.1016/S1359-6454%2899%2900336-5) · 拖曳、俘获与吉布斯能耗散 |
| 08 | Cahn 等 · 2000 | A | [Motion by curvature and impurity drag: resolution of a mobility paradox](https://doi.org/10.1016/S1359-6454%2800%2900144-0) · 曲率驱动反相畴界，校样式（39）的两个积分 |
| 09 | Hillert 等 · 2001 | B | [Comparison between solute drag and dissipation of Gibbs energy by diffusion](https://doi.org/10.1016/S1359-6462%2801%2901022-3) · 控制体范围与耗散比较 |
| 10 | Glasner · 2001 | A | [Solute trapping and the non-equilibrium phase diagram for solidification of binary alloys](https://doi.org/10.1016/S0167-2789%2801%2900231-7) · 非平衡凝固匹配渐近和溶质再分布，式（3.17）、（3.22） |
| 11 | Svoboda 等 · 2002 | B | [Influence of solute segregation and drag on properties of migrating interfaces](https://doi.org/10.1016/S1359-6454%2801%2900396-2) · 锐界面有效迁移率与相邻体相边界条件 |
| 12 | Cha 等 · 2002 | B | [A phase field model for the solute drag on moving grain boundaries](https://doi.org/10.1016/S1359-6454%2802%2900187-8) · 移动晶界的相场偏聚与拖曳 |
| 13 | Odqvist 等 · 2003 | A | [A general method for calculating deviation from local equilibrium at phase interfaces](https://doi.org/10.1016/S1359-6454%2802%2900507-4) · 对照作者学位论文式（2.7）–（2.15），允许生长侧通量 |
| 14 | Loginova 等 · 2003 | B | [The phase-field approach and solute drag modeling of the transition to massive γ → α transformation in binary Fe-C alloys](https://doi.org/10.1016/S1359-6454%2802%2900527-X) · 铁素体相变中相场与拖曳模型比较 |
| 15 | Démery 等 · 2010 | C | [Drag forces on inclusions in classical fields with dissipative dynamics](https://doi.org/10.1140/epje/i2010-10640-1) · 线性耗散场中的夹杂拖曳，作者稿式（23），物理系统不同 |
| 16 | Korzhenevskii 等 · 2011 | A | [Capillary-wave model for the solidification of dilute binary alloys](https://doi.org/10.1103/PhysRevE.83.041609) · 凝固中的浓度平方与力平衡，作者稿式（74）–（75） |
| 17 | Heo 等 · 2011 | B | [A phase field study of strain energy effects on solute–grain boundary interactions](https://doi.org/10.1016/j.actamat.2011.08.045) · 弹性能影响偏聚与晶界运动 |
| 18 | Steinbach 等 · 2012 | B | [Phase-field model with finite interface dissipation](https://doi.org/10.1016/j.actamat.2012.01.035) · 有限界面耗散、相间交换 |
| 19 | Brener 等 · 2012 | A | [Kinetic cross coupling between nonconserved and conserved fields in phase field models](https://doi.org/10.1103/PhysRevE.86.060601) · 最接近的矩阵，作者稿式（16）–（18） |
| 20 | Boussinot 等 · 2013 | A | [Interface kinetics in phase-field models: Isothermal transformations in binary alloys and step dynamics in molecular-beam epitaxy](https://doi.org/10.1103/PhysRevE.88.022406) · 体相外推扣除及非正定超额矩阵，作者稿式（15）–（21） |
| 21 | Hulikal 等 · 2016 | A | [Experimental Calibration of a Cahn-Hilliard Phase-Field Model for Phase Transformations in Li-Sn Electrodes](https://doi.org/10.1149/2.0701613jes) · Li–Sn 梯度依赖迁移率与集中阻力，作者稿式（3）、（16）、（23） |
| 22 | Mavrikakis 等 · 2020 | B | [Segregation of Sn on migrating interfaces of ferrite recrystallisation: quantification through APT measurements and comparison with the solute drag theory](https://doi.org/10.1016/j.mtla.2019.100541) · 再结晶界面的 Sn 偏聚测量 |
| 23 | Vikrant 等 · 2020 | B | [Electrochemical drag effect on grain boundary motion in ionic ceramics](https://doi.org/10.1038/s41524-020-00418-z) · 带电缺陷、结构与电化学拖曳 |
| 24 | Alkayyali 等 · 2021 | B | [Grain Boundary Solute Drag Model in Regular Solution Alloys](https://doi.org/10.1103/PhysRevLett.127.175503) · 非理想溶液、非对称偏聚和拖曳峰 |
| 25 | Mukherjee 等 · 2023 | B | [A quantitative variational phase field framework](https://doi.org/10.1016/j.actamat.2023.118897) · 变分相场、俘获与界面输运 |
| 26 | Kern 等 · 2024 | B | [In situ study and assessment of the phosphorus-induced solute drag effect on the grain boundary mobility of austenite](https://doi.org/10.1016/j.actamat.2024.119826) · 奥氏体中磷的温度与含量系列 |
| 27 | Wang 等 · 2025 | B | [Non-Equilibrium Interface Dynamics Theory (非平衡界面动力学理论)](https://doi.org/10.11900/0412.1961.2024.00306) · 中文综述，区分非平衡界面动力学中的各类拖曳 |
| 28 | Sinclair 等 · 2025 | B | [Influence of solute induced memory on interface migration](https://doi.org/10.1103/c4jh-g8fr) · 低温溶质记忆与长时迁移率 |
| 29 | Taghizadeh 等 · 2026 | A | [Grain boundary segregation and solute drag in multicomponent alloys](https://doi.org/10.1038/s41467-026-71062-2) · 多组分交叉扩散、偏聚及一维晶界，式（3）–（8） |
| 30 | Zhu 等 · 2026 | B | [Mechanics of diffusive phase transformations in the solid state: Phase field versus sharp interface methods](https://doi.org/10.1016/j.eml.2026.102536) · 一维 Onsager 耗散与锐界面跳跃匹配 |
| 31 | Benrabah 等 · 2026 | B | [Determination of Solute Drag Parameters in Austenite–Ferrite Transformation from Growth Kinetics and Solute Segregation](https://doi.org/10.1007/s11661-026-08290-0) · 生长动力学联合原子探针数据辨识拖曳参数 |
| 32 | Cui 等 · 2026 | B | [A full non-equilibrium partial solute drag model for rapid solidification of a binary alloy: modeling and verification](https://doi.org/10.1016/j.actamat.2026.122472) · 快速凝固中的部分拖曳及非平衡体扩散 |
| 33 | Li 等 · 2024 | A | [A thermodynamic and analytical description on the quantitative phase-field model with enhanced interface diffusivity](https://doi.org/10.48550/arXiv.2405.11568) · 预印本，单侧近似及增大界面扩散率，式（10）–（15） |
