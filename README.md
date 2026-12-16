# Interface mechanics

Research notes on transport, power and configurational force at moving interfaces. The repository contains original derivations, computational examples and checks. The published paper is linked by [DOI](https://doi.org/10.1016/j.jmps.2026.106887).

## 01 · Finite-thickness configurational force

[Read in English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/) · [中文推导](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html) · [GitHub files](configurational-force/)

A technical discussion of Appendix A.4 and Eqs. (91)–(97), with three consistency tests and independent symbolic calculations. The proposed expression is conditional on a regular thin-layer expansion.

## 02 · 移动平层中的扩散阻力与迁移速度

[推导与计算图表](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/) · [交互计算器](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/calculator.html) · [程序与数据](moving-planar-layer/)

从法向扩散求出耦合阻力系数，再用两个算例分别核对总耗散和含外加平移场的力速响应。材料参数均为演示用的无量纲数值。

## 03 · 匹配渐近展开与非零锐界面极限

[中文推导](https://shucheng-robotics.github.io/interface-mechanics/sharp-limit/) · [脚本和数据](sharp-limit/)

## 04 · 界面迁移率与溶质拖曳

[文献与研究问题](https://shucheng-robotics.github.io/interface-mechanics/mobility-review/) · [文献表](mobility-review/references.csv) · [BibTeX](mobility-review/references.bib) · [95 个算例](mobility-review/bvp-results.csv)

## 05 · 界面耗散机制的可识别性

[理论、证明与带噪反演](https://shucheng-robotics.github.io/interface-mechanics/identifiability/) · [程序和数据](identifiability/) · [误差汇总](identifiability/summary.csv)

已知力速不能保证剖面唯一。研究稿给出等势条件下独立通量可恢复的信息和有限观测的严格反例，比较平滑层与局部双峰的重建误差。

## 06 · 界面耗散的稳定性上下界

[推导、反例与数值核验](https://shucheng-robotics.github.io/interface-mechanics/stability/) · [程序与数据](stability/) · [24 点最坏误差界](stability/brackets.csv)

在相同的原始力、通量和先验条件下比较总阻力、两个分项与剖面，分别给出连续观测的渐近率与固定测点的误差界。

## 07 · 界面耗散的最优实验设计

[理论、布点与带噪检验](https://shucheng-robotics.github.io/interface-mechanics/design/) · [复现说明](design/) · [实验次数与估计权重](design/weights.csv) · [模拟统计](design/simulation.csv)

在相同实验预算下比较 24 个不同速度与中高速重复测量。给出配对试验的稳健误差界、原始斜率约束下的独立下界与受限通量方案。

## 研究问题

1. **正问题**　怎样由界面结构、浓度与局部输运性质预测非线性拖曳？比较等势、单侧无扩散与同相远场供给。
2. **反问题**　仅凭力速数据会丢失哪些信息？何时增加穿透通量能区分不同的内部剖面？
3. **加载试验**　法向牵引如何改变结构与扩散两部分阻力？检验不同化学膨胀分布下的载荷响应。

这些笔记区分已有文献、形式渐近推导和研究假设。数值算例均为无量纲模型检验，尚无材料标定。

## Reproduce

The committed HTML notes include their equations and images. Use a browser with native MathML support. Rebuild from the repository root with Python 3.12 and Pandoc 3. The first two commands use SymPy and the NumPy/SciPy/Matplotlib stack respectively.

```sh
python configurational-force/verify.py
python moving-planar-layer/planar.py
python sharp-limit/check_limit.py
python mobility-review/check_drag.py
python identifiability/invert.py
python identifiability/verify.py
python identifiability/figures.py
python stability/check.py
python stability/plot.py
python design/design.py
python design/physical.py
python design/validate.py
python design/charts.py
python render.py
```

For the experiment design study, install the [pinned dependencies](design/requirements.txt) in an isolated environment. The second command regenerates the three figures and five data tables. The [static landing page](https://shucheng-robotics.github.io/interface-mechanics/) links to all studies.
