# 移动平层的可计算动力学系数

[推导与三幅图](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/) · [交互计算器](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/calculator.html) · [在 GitHub 阅读推导](index.md)

**问题**　扩散如何同时贡献渗透和迁移阻力？在单组分、一维随面稳态的条件下，对给定的浓度和迁移率剖面，三个厚度积分决定二阶对称阻力矩阵。厚度取 $h=2\varepsilon$。

$$
R_k=\int_{-h/2}^{h/2}\frac{C^k}{D}\,d\zeta,\quad
L=\frac{1}{R_0},\qquad C_*=\frac{R_1}{R_0},\qquad
b_{\mathrm{diff}}=R_2-\frac{R_1^2}{R_0}.
$$

算例 A 核验给定速度和供给边值下的总功率。算例 B 加入外部平移的参考浓度场，使得在给定载荷和等势端点下可以求稳态速度。所有曲线均为无量纲模型计算，无实验拟合。

![Force–speed relation for the externally translated reference profile](force-speed.svg)

| 归一化外力 | 精确 Pe | 线性 Pe | 线性近似低估速度 |
|---:|---:|---:|---:|
| 0.16 | 2.050711 | 1.92 | 6.4% |
| 0.40 | 9.995441 | 4.80 | 52.0% |

在本目录运行 `python planar.py` 可重新生成三幅 SVG 和五份 CSV。依赖 NumPy、SciPy、Matplotlib。脚本含解析积分比较和独立的通量差分检验。

- [输入、求积与反演程序](planar.py)
- [端点功率与阻力](balances.csv) · [浓度剖面](profiles.csv) · [力速曲线数据](force-speed.csv)
- [积分与代数验证](checks.csv) · [通量差分验证](flux-checks.csv)
- [移动窗口的功率分解](boundary-power.svg) · [等势端点下的剖面](target-profiles.svg) · [力速曲线](force-speed.svg)
