# 溶质通量对迁移界面结构阻力与扩散阻力辨识的作用

*What does solute flux reveal about structural and diffusional resistance at a moving interface?*

**第二版 · Revision 2**　[中文 PDF](https://github.com/Shucheng-Robotics/interface-mechanics/blob/main/manuscripts/v2/interface-zh.pdf) · [English PDF](https://github.com/Shucheng-Robotics/interface-mechanics/blob/main/manuscripts/v2/interface-en.pdf) · [下载完整 LaTeX 源包](https://raw.githubusercontent.com/Shucheng-Robotics/interface-mechanics/main/manuscripts/v2/interface-v2-source.zip) · [第一版归档](https://github.com/Shucheng-Robotics/interface-mechanics/tree/31ad0ab00a487fd92765e8a597b9c99b0bbeebbc/manuscripts)

This is a bilingual research manuscript. The model concerns an open layer translating between reservoirs at equal diffusion potential. All numerical data are synthetic. No journal acceptance or experimental calibration is implied.

## 科学问题与主要结果

已知力速曲线时，增加相对溶质通量测量如何改变两类阻力的可辨识性和恢复精度？完整精确的力速曲线已能分离结构阻力和零速扩散阻力，却丢失平衡剖面的相位。在给定端值、均值和斜率一致界的条件下，联测恢复剖面的唯一性，保持三个阻力目标的渐近稳定阶，并可降低有限试验中的最坏误差。

下列数值针对 24 次、无量纲速度绝对值不超过 22、独立高斯噪声标准差为各通道参考尺度的 0.5% 且读数不截断的情形。推荐布局在 ±4.827 各试验 9 次，在 ±22 各试验 3 次。同步通量测量不另占试验次数或成本。

| 问题 | 比较条件 | 八剖面解析联合 RMSE 降幅 | 原物理类最坏联合 RMSE 保证降幅 |
|---|---|---:|---:|
| 重分配速度有何作用 | 原 12 档联测与推荐两档联测 | 20.67% | 至少 15.4% |
| 增加通量有何作用 | 同一推荐布点，只测力与联测 | 15.57% | 至少 9.10% |
| 若允许纯力方案重新选速 | 任意预定的 24 次纯力设计与推荐联测 | 未作样本比较 | 至少 8.66% |

表中第三列比较给定拟合方法的两组权重，第四列允许基准采用任意仿射估计器。各行比较的基准不同，降幅不能相加。附录 E 构造了相同布点上力和通量都相同的剖面。当噪声比例降至 0.001% 时，原布局存在严格优于固定推荐布局的估计器。更换噪声模型、材料先验或控制条件后需要重新评估。

## 修订内容

| 位置 | 第二版新增或修订内容 |
|---|---|
| 第 1、2 节和图 1 | 与既有随动剖面及 Onsager 模型的对应关系，储层供质、装置反力、固定瞬时浓度的虚平移及无量纲标度 |
| 第 3 节和附录 B.4 | 同一斜率一致界下，纯力及联合观测的匹配上下界与剖面相位反例 |
| 第 4、5 节和附录 C、D | 将通量收益和速度重分配收益分开，补充同一布局对照、四点先验和任意纯力仿射布局的下界 |
| 表 2、3 和图 4 | 解析与模拟误差、抽样标准误、逐剖面界、分段线性极限斜率剖面与独立反力求解 |
| 图 5 和附录 E | 两档布点的精确双解与低噪声下排序反转的显式证明 |
| 讨论 | 与速度成正比的标定残差反例、物理与统计假设的适用范围 |

## 源码与编译 · Build

以 UTF-8 打开两份主文件 [interface-zh.tex](interface-zh.tex) 和 [interface-en.tex](interface-en.tex)。两稿共用 layout.tex、protocol.tex、references.tex。mechanics 为力学推导，observations 为附录 A，stability 为附录 B，design 为附录 C 至 E。作者、单位、资助与利益声明留待定稿时补入。

Run each command three times from the directory containing the TeX files. A full TeX Live 2026 installation with XeLaTeX, ctex, TikZ, TeX Gyre and XITS Math was used. The Chinese edition uses Windows fonts if SimSun is installed and otherwise selects Fandol. A different font set can change pagination. The numerical figures are included as vector PDFs. No Python or BibTeX run is required for typesetting.

    xelatex -halt-on-error interface-zh.tex
    xelatex -halt-on-error interface-en.tex

## 数值复现 · Reproduction

建议使用 Python 3.12 独立环境并保留断言。完整计算会重写同名输出，建议在解压副本中运行。

    python -m pip install -r compute/design/requirements.txt mpmath==1.3.0
    python compute/validation/run.py

The [validation guide](compute/validation/README.md) explains the independent force calculation, the simulations with the archived weights, interval evaluation, analytical errors, high-frequency tests and the exact counterexamples. See [results.txt](compute/validation/results.txt), [analytic.csv](compute/validation/analytic.csv), [ablation.csv](compute/validation/ablation.csv) and [piecewise.csv](compute/validation/piecewise.csv). These scripts use the original tables in figures/ without refitting the archived estimator except in the fixed-layout channel comparison. The CSV files contain the unscaled dimensionless quantities.

如需从头重算原设计和高精度构造，在主目录按下列顺序运行。求解器版本及线性代数库可能影响末位。各自的结果写入 compute/design 和 compute/stability，保留 figures 目录中的基准数据不变。

    python compute/design/design.py
    python compute/design/physical.py
    python compute/design/validate.py
    python compute/stability/check.py

图 1 用 TikZ 直接绘制。图 2 至 5 使用 figures 中的基准表及 compute/validation/ablation.csv。重新绘图需安装微软雅黑、Noto Sans CJK SC、思源黑体、苹方或黑体中的一种。

    python figures/generate.py

[原始基准数据与研究记录](https://github.com/Shucheng-Robotics/interface-mechanics/tree/c4ad27795b7220c983236e22f88de3a2d4fe90d4) · [第一版提交](https://github.com/Shucheng-Robotics/interface-mechanics/commit/31ad0ab00a487fd92765e8a597b9c99b0bbeebbc)
