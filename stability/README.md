# 界面耗散的稳定性上下界

打开 index.html 可离线查看完整推导，建议使用支持 MathML 的现代浏览器。文章中的两幅图已内嵌。本目录的数值计算不依赖其他章节。重建 HTML 使用仓库根目录的 render.py 和 style.css。

## 计算环境

本次使用 Python 3.12、NumPy 1.26、mpmath 1.3、Matplotlib 3.9 及 Pandoc 3.8。复现计算只需要前两个 Python 库。图形使用 Microsoft YaHei、Noto Sans CJK SC、PingFang SC 或 SimHei 之一。生成 HTML 需要在系统路径中提供 pandoc。

## 在本目录依次运行

1. python check.py 生成下列九份 CSV，并断言关键恒等式、误差约束与模拟检查均通过。不要用 python -O，避免跳过断言。
2. python plot.py 从 CSV 生成 finite、scales 两幅图的 PNG 和 SVG。
3. python ../render.py stability/index.md 从 index.md、style.css 和 SVG 生成 index.html。

## 结果对应关系

| 文件 | 含义 |
|---|---|
| fixed.csv | 第 6 与 8 节，严格单调精确双解和放宽斜率约束的有限噪声双解 |
| brackets.csv | 第 7.1–7.2 节，同一 24 点设计、有界误差半径 0.005 下的最小最坏误差界 |
| gaussian.csv | 第 7.3 节，独立高斯噪声下已知候选对的似然比判别，固定种子 20261216，每档 10 万次 |
| rms.csv | 第 7.3 节，同一设计、标准差比例 0.005 下的最小最坏均方根误差界 |
| matched.csv | 第 8.1 节，连续观测窗共用的八档数据距离阈值，exponent 是负十进对数。三个构造独立选阶，表中是两真值之差 |
| total.csv | 第 2.2 节的零速总阻力下界构造 |
| split.csv | 第 4 节的结构与扩散阻力下界构造 |
| profile.csv | 第 5.2 节的剖面下界构造 |
| filter.csv | 第 3 节有理滤波器的尾项界、离散检查值与权重绝对和。尾项界还要乘以导数能量才是偏差界 |

CSV 采用小数点和科学计数法。极小阈值超出普通双精度浮点数表示范围，读入相关列时请保留为字符串，再用 mpmath.mpf 转换。连续实验的 epsilon 为两份无噪数据的最大标准化差，有限实验的 eta 为单份观测的误差半径。二者相差因子 2，见正文式 (2)。所有参数与数据均为无量纲合成示例。
