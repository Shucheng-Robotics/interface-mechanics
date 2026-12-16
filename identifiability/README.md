# 界面耗散机制的可识别性

**[阅读带公式的研究稿](https://shucheng-robotics.github.io/interface-mechanics/identifiability/)** · [全文 Markdown](index.md) · [前一轮文献核查](../mobility-review/)

等势平层中，力速曲线能否确定平衡浓度、结构阻力和扩散阻力？研究稿给出完整力速响应的等价类、有限个通量测点的反例、理想通量曲线的唯一性、模型尺度不明时的歧义和条件稳定性上下界。所有数据均为合成算例。研究结论限于文中假设，尚未经过材料实验验证。

![力与通量的比较](mirror.png)

## 数值试验

从仓库根目录运行。测试环境为 Python 3.12、NumPy 1.26.4、SciPy 1.13.1 和 Matplotlib 3.9.2。绘图时优先使用本地中文字体，无可用中文字体时使用英文图题。

```sh
python identifiability/invert.py
python identifiability/verify.py
python identifiability/figures.py
python render.py identifiability/index.md
```

最后一步需要 Pandoc 3，已提交的 HTML 可以直接打开。若只复查已提交的数据，可单独执行第二行。含噪结果会随数值库、最小二乘收敛和舍入有细微变化。

![平滑与双峰剖面重建](reconstruction.png)

- [invert.py](invert.py) 用配点边值方程产生真值，直接对两列原始读数加噪。每种真值和噪声使用 200 份数据，每份做 4 次拟合。
- [truth.csv](truth.csv) 为训练和留出速度的无噪声读数。[observed.csv](observed.csv) 保存每种条件的首份含噪读数。其余读数通过程序的固定种子重建。
- [summary.csv](summary.csv) 与 [trials.csv](trials.csv) 分别为误差分位数和逐次结果。50、95 表示百分位。误差值为比例。例如 0.1 表示 10%。profile 按真实浓度波动的 L² 范数归一化。predJ、predF 按参考量程归一化。invalid 记录重建值在网格上超出 [0,1] 的比例或标记。
- [bands.csv](bands.csv) 对应 0.5% 量程噪声的逐点分位数。[singular-values.csv](singular-values.csv) 为通量矩阵奇异值。
- [mirror-test.csv](mirror-test.csv) 和 [hidden-test.csv](hidden-test.csv) 给出等先验、同方差高斯噪声下的两候选最小误判率。[hidden-pair.csv](hidden-pair.csv) 与 [hidden-modes.csv](hidden-modes.csv) 为近乎不可分辨的剖面及模式系数。
- [verify.py](verify.py) 用有理数检验有限观测反例，直接求积核对未知尺度的重复歧义，并从逐次结果重算全部误差分位数。

## 使用边界

速度已知，结构固定，两个端面等扩散势。已知累计阻力坐标与物理坐标的标定时才能把恢复的剖面换回实际厚度。用两端通量差代替独立的通量读数无法实现本研究的反演。
