# 迁移界面结构阻力与扩散阻力的辨识及实验设计

**第二版**　[中文 PDF](v2/interface-zh.pdf) · [English PDF](v2/interface-en.pdf) · [新版源码、数据与修订记录](v2/)

[中文初稿 · 18 页](interface-zh.pdf) · [English draft · 19 pages](interface-en.pdf) · [下载完整 LaTeX 源码及复现包](https://raw.githubusercontent.com/Shucheng-Robotics/interface-mechanics/main/manuscripts/interface-manuscripts-source.zip)

*Identifying structural and diffusional resistance from force and solute flux at a moving interface*

两份稿件使用同一个物理模型、定理、数值算例和参考文献表。英文稿参照所提供 JMPS 论文的行文与组织方式，采用自定义单栏排版。两稿均为研究初稿，作者、单位、基金及其他需要作者核实的声明留待定稿时补入。本文的实验数据全部为无量纲合成数据。

## 编辑和编译

在解压后的 manuscripts 目录打开 interface-zh.tex 或 interface-en.tex。文件均采用 UTF-8 编码。使用包含 ctex、TeX Gyre 和 XITS Math 的 TeX Live 完整安装，以 XeLaTeX 对每个主文件运行三次，直到交叉引用稳定。无需 BibTeX 或 Python 即可编译。

    xelatex -halt-on-error interface-zh.tex
    xelatex -halt-on-error interface-en.tex

本次使用 TeX Live 2026。中文稿在装有宋体时使用 Windows 字体组，其他环境默认使用 Fandol，字体变化可能影响分页。两个主文件包含各自的摘要与正文，共用 layout.tex 和 references.tex。附录 A 使用 observations 文件，附录 B 使用 stability 文件，附录 C、D 使用 design 文件。后缀 zh 和 en 分别对应中文和英文。

## 图表与数据

figures 中按语言提供三幅图的 PDF、PNG 和 SVG。LaTeX 直接读取 PDF。图 1 展示高速观测相同而扩散阻力不同的两个模型。图 2 展示设计误差界及区间灵敏度。图 3 展示 24 次实验的重新分配与两种阻力的误差。

- compute/stability/matched.csv 记录第 5.1 节八档容差下的高精度检验。
- figures/designs.csv、weights.csv、dual.csv、certificates.csv 保存方案、估计权重、对偶乘子和误差界。compute/design/affine.csv 保存原物理参数类上的仿射估计下界。
- figures/simulation.csv 和 by_profile.csv 给出蒙特卡洛汇总和逐剖面结果。读取 sigma 等于 0.005 的 baseline 和 joint18 两行即可复核联合均方根误差降幅。CSV 中的误差使用原始无量纲单位，表格标题另注明显示倍率。
- 各通道的 0.5% 噪声均相对于预设量程。20.5% 描述八种合成剖面合并统计的均方根误差改善。15.4% 来自给定物理先验下对仿射估计器最坏误差的独立界定。

## 复算

已附用于数值验证的 Python 脚本。建议在解压后的副本中运行，脚本会写入同名结果文件。使用 Python 3.12 和独立环境。在 compute/design 目录依次运行以下命令。

    python -m pip install -r requirements.txt
    python design.py
    python physical.py
    python validate.py

在 compute/stability 目录运行以下命令。保留 Python 的断言检查。

    python -m pip install numpy==1.26.4 mpmath==1.3.0
    python check.py

如需重新绘图，可先将 compute/design 的六份同名 CSV 更新到 figures 目录，也可直接使用已附原始数据。进入 figures 目录，安装 NumPy、Matplotlib 和 ReportLab，并确保有微软雅黑、思源黑体、Noto Sans CJK SC、苹方或黑体中的一种，再运行以下命令。

    python generate.py
    python wrap.py

图表脚本逐次生成两种语言的图。若更改输入数据，请同时核对两份主文件及附录中手工排版的表格、公式常数和结果文字。

[数值研究的固定版本 c4ad277](https://github.com/Shucheng-Robotics/interface-mechanics/tree/c4ad27795b7220c983236e22f88de3a2d4fe90d4) 提供其余计算说明和数据。本压缩包保存双语论文初稿及复算所需文件。
