# Interface mechanics

Two independent notes on transport, power and configurational force at moving interfaces. The repository contains original derivations, computational examples and checks. The published paper is linked by [DOI](https://doi.org/10.1016/j.jmps.2026.106887).

## 01 · Finite-thickness configurational force

[Read in English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/) · [中文推导](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html) · [GitHub files](configurational-force/)

A technical discussion of Appendix A.4 and Eqs. (91)–(97), with three consistency tests and independent symbolic calculations. The proposed expression is conditional on a regular thin-layer expansion.

## 02 · 移动平层中的扩散阻力与迁移速度

[推导与计算图表](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/) · [交互计算器](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/calculator.html) · [程序与数据](moving-planar-layer/)

从法向扩散求出耦合阻力系数，再用两个算例分别核对总耗散和含外加平移场的力速响应。材料参数均为演示用的无量纲数值。

## Reproduce

The committed HTML notes include their equations and images. Use a browser with native MathML support. Rebuild from the repository root with Python 3.12 and Pandoc 3. The first two commands use SymPy and the NumPy/SciPy/Matplotlib stack respectively.

```sh
python configurational-force/verify.py
python moving-planar-layer/planar.py
python render.py
```

The second command regenerates the three figures and five data tables. The [static landing page](https://shucheng-robotics.github.io/interface-mechanics/) links to both studies.
