# 界面耗散的实验设计与误差界

直接打开 index.html 阅读中文推导、方案和误差验证。文章使用原生 MathML，图已内嵌。所有数据均为无量纲合成数据，完整模型假设与符号见正文第 1 节。

## 直接使用已保存的估计器

仅需 Python 和 NumPy。在本目录运行以下命令。

    python estimate.py example_joint18.csv joint18 0.005
    python estimate.py example_joint20.csv joint20 0.005
    python estimate.py example_limited8.csv limited8 0.005

输出顺序为结构阻力、零速扩散阻力。三份 example 文件的真值为 0.006、约 0.00078478，分别使用独立模拟噪声。一次读数有随机误差，不代表平均精度。输入表头 p,F,J。每行一个有符号速度，F 和 J 必须保持原始符号。没有安排测量 J 时留空。读数须在相同的无量纲标定下。计算要求各速度及正反向次数与 weights.csv 一致。

## 改变预算

请在隔离环境安装 requirements.txt 所列版本。在本目录运行

    python plan.py --runs 24 --flux 24 --sigma 0.005
    python plan.py --runs 16 --flux 6 --sigma 0.005

runs 是力的实验总数，flux 是其中同步测通量的次数，省略时等于 runs。两者应为非负偶数且 runs 为正，flux 不超过 runs。sigma 是相对量程的标准差。速度候选搜索范围为 0.5 到 22，证书下界覆盖 0 到 22。该脚本按凸松弛、整数取整、速度细化及局部次数交换生成可行解，显示上界和连续设计的下界。新预算下可能存在非零差距，不保证任意输入均全局最优。每次写入 custom.csv 并覆盖前一次自定义结果。以最后一份配置对应的实验表运行

    python estimate.py readings.csv custom 0.005

主文 24 次专项推导还利用了低速次数必须为偶数，见 certificates.csv，因而比通用脚本的下界更紧。

## 完整复现

已测试 Python 3.12、Pandoc 3.8 及 requirements.txt 环境。按下列顺序在本目录运行。图形需 Microsoft YaHei、Noto Sans CJK SC、PingFang SC 或 SimHei 之一。重建 HTML 时需要 pandoc 已在系统路径中，直接阅读成品不需要安装。

    python design.py
    python physical.py
    python validate.py
    python charts.py
    python ../render.py design/index.md

- design.py 求解权重、计算谱尾及灵敏度证书，输出 designs.csv、weights.csv、dual.csv、certificates.csv、relaxation.csv。后者只列分数配置中次数大于 0.001 的速度。原方案仅测 8 次通量时枚举 495 种配对子集。
- physical.py 计算真实斜率先验下的仿射下界 affine.csv，并生成单正弦信息准则 sine.csv。
- validate.py 检查证书和估计系数，独立求解输运边值问题，生成 simulation.csv、by_profile.csv、universal.csv、bounded.csv。全套模拟为 13 个方案和噪声组合，各 8 种剖面，每种 3 万轮。多平台数值优化器和线性代数库的末位可能不同。
- charts.py 生成两张图和三份随机次序的示例输入。仓库根目录的 render.py 使用本目录的 index.md、仓库根目录的 style.css 与两张 SVG 生成离线 HTML。
- 表中的 sigma 是标准差比例。nF、nJ 均为某个绝对速度下两向合计的次数。所有误差在 CSV 中均未乘以图表的显示倍率。设计以阻力原始单位等权。仅 dual.csv 中的乘子、weights.csv 中的系数与 relaxation.csv 中的 relaxed_mesh 对应正文给出的特定归一化，其中 relaxed_mesh 已换回阻力单位。

## 限制

有效性依赖共同斜率先验、尺度、等端势、固定结构和噪声模型。设计默认允许重复、各实验独立且等成本。确定性噪声的计算单独见正文第 8 节。对任意非线性反演的精确最小最坏风险仍是开放问题。
