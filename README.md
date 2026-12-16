# 界面迁移中结构阻力与扩散阻力的辨识

**第二版论文**　[中文 PDF](manuscripts/v2/interface-zh.pdf) · [English PDF](manuscripts/v2/interface-en.pdf) · [LaTeX 与修订说明](manuscripts/v2/) · [下载第二版源码及复现包](https://raw.githubusercontent.com/Shucheng-Robotics/interface-mechanics/main/manuscripts/v2/interface-v2-source.zip)

**第一版存档**　[中文 PDF](manuscripts/interface-zh.pdf) · [English PDF](manuscripts/interface-en.pdf) · [LaTeX 源码和编译说明](manuscripts/) · [下载源文件及复现包](https://raw.githubusercontent.com/Shucheng-Robotics/interface-mechanics/main/manuscripts/interface-manuscripts-source.zip)

**有限实验下的界面耗散机制研究** · [阅读完整研究故事](https://shucheng-robotics.github.io/interface-mechanics/study/) · [查看正文源稿](study/index.md) · [实验方案和代码](design/)

两种界面的零速扩散阻力相差 20.7%，但最高速度下的力和通量可以完全相同。用 24 次实验怎样分清两种阻力？本研究从功率平衡出发，先确定力和通量能够识别的信息，再用最坏误差界选择测量速度与重复次数。

[![从最高速同观测反例到中速布点](study/counterexample.png)](https://shucheng-robotics.github.io/interface-mechanics/study/)

在固定斜率先验、已知速度尺度和 0.5% 独立高斯噪声（相对于各通道参考尺度）下，推荐在无量纲速度 ±4.827 各做 9 次、±22 各做 3 次，同步测量力和相对通量。与原 24 个不同速度比较，8 种合成剖面上的联合均方根误差从 8.919 降至 7.092（单位为 10⁻⁵）。在同一物理先验和仿射估计器范围内，最坏联合误差保证至少改善 15.4%。上述结果尚未经过材料实测验证。

**核对结果**　[两档方案的逐次示例](design/example_joint18.csv) · [估计权重](design/weights.csv) · [模拟统计](design/simulation.csv) · [物理先验下界](design/affine.csv)

## 论证与复现材料

正文集中回答有限实验能否分辨两种阻力。下列文件保留推导细节以及研究所依据的物理假设。编号与已有网页链接保持一致。

### 01 · Finite-thickness configurational force

[Read in English](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/) · [中文推导](https://shucheng-robotics.github.io/interface-mechanics/configurational-force/zh.html) · [GitHub files](configurational-force/)

A technical discussion of Appendix A.4 and Eqs. (91)–(97), with three consistency tests and independent symbolic calculations. The proposed expression is conditional on a regular thin-layer expansion.

### 02 · 移动平层中的扩散阻力与迁移速度

[推导与计算图表](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/) · [交互计算器](https://shucheng-robotics.github.io/interface-mechanics/moving-planar-layer/calculator.html) · [程序与数据](moving-planar-layer/)

从法向扩散求出耦合阻力系数，再用两个算例分别核对总耗散和含外加平移场的力速响应。材料参数均为演示用的无量纲数值。

### 03 · 匹配渐近展开与非零锐界面极限

[中文推导](https://shucheng-robotics.github.io/interface-mechanics/sharp-limit/) · [脚本和数据](sharp-limit/)

### 04 · 界面迁移率与溶质拖曳

[文献与研究问题](https://shucheng-robotics.github.io/interface-mechanics/mobility-review/) · [文献表](mobility-review/references.csv) · [BibTeX](mobility-review/references.bib) · [95 个算例](mobility-review/bvp-results.csv)

### 05 · 界面耗散机制的可识别性

[理论、证明与带噪反演](https://shucheng-robotics.github.io/interface-mechanics/identifiability/) · [程序和数据](identifiability/) · [误差汇总](identifiability/summary.csv)

已知力速不能保证剖面唯一。研究稿给出等势条件下独立通量可恢复的信息和有限观测的严格反例，比较平滑层与局部双峰的重建误差。

### 06 · 界面耗散的稳定性上下界

[推导、反例与数值核验](https://shucheng-robotics.github.io/interface-mechanics/stability/) · [程序与数据](stability/) · [24 点最坏误差界](stability/brackets.csv)

在相同的原始力、通量和先验条件下比较总阻力、两个分项与剖面，分别给出连续观测的渐近率与固定测点的误差界。

### 07 · 界面耗散的最优实验设计

[理论、布点与带噪检验](https://shucheng-robotics.github.io/interface-mechanics/design/) · [复现说明](design/) · [实验次数与估计权重](design/weights.csv) · [模拟统计](design/simulation.csv)

在相同实验预算下比较 24 个不同速度与中高速重复测量。给出配对试验的稳健误差界、原始斜率约束下的独立下界与受限通量方案。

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
python study/figures.py
python render.py
```

For the experiment design study, install the [pinned dependencies](design/requirements.txt) in an isolated environment. The second command regenerates the three figures and five data tables. The [static landing page](https://shucheng-robotics.github.io/interface-mechanics/) links to all studies.
