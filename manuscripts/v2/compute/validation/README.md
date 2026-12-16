# 第二版数值核验 · Numerical checks for the second edition

解压完整源码包，在本目录运行。建议使用 Python 3.12 和独立环境。运行时保留所有断言。脚本只读取主稿的原始权重和图表数据，自动更新此目录中的三张 CSV 表和 results.txt。

Run the following commands in this directory with Python 3.12 in an isolated environment. Keep assertions enabled. The complete source tree is needed. Each script may also be run separately. The tests write three CSV files and results.txt here and leave the archived figures and design files unchanged.

    python -m pip install -r ../design/requirements.txt mpmath==1.3.0
    python run.py

Quantities in the CSV files are dimensionless and unscaled. Multiply the RMSE columns by $10^5$ to compare with tables in units of $10^{-5}$. Fractional improvements in results.txt are reported as fractions of unity. Solver tolerances and floating-point rounding may affect the last displayed digits. All observations are synthetic.

| Script | Calculation and output |
|---|---|
| power.py | Independently integrate the travelling chemical field from the numerically stable end. Compare the derivative of the energy, the dissipated power and the Fourier response at 272 states for each of three quadrature orders. Check the nominal signal scales and force calibration example. |
| simulate.py | Repeat the archived collocation and noise simulations in a temporary directory with the saved weights. Compare the 13 summary rows and 104 individual profile rows in the archived tables. |
| risk.py | Use analytic harmonic responses to obtain the eight-profile mean squared errors and simulation standard errors in analytic.csv. Refit weights on each fixed layout, both with and without simultaneous flux observations, in ablation.csv. |
| piecewise.py | Evaluate both fixed estimators for six piecewise linear profiles at the slope bound. The sign column in piecewise.csv is the sign in $g=\ell\pm h_r$. |
| bounds.py | Use 26 decimal working digits with mpmath.iv to check the affine reference lower bound, the joint upper bound including its spectral tail, and two force-only lower bounds. The interval calculations evaluate explicit formulae and do not depend on the convergence of an optimizer. |
| reversal.py | Construct the high-speed and two-speed indistinguishable pairs, verify the flux by quadrature, and compare the low-noise reference upper bound with the two-speed lower bound. |
| filter.py | Check the partial fractions of the force-only stability filter at selected points. The finite sums and sampled kernel norms are diagnostics. The proof in Appendix B controls the full infinite series. |

## Interpreting the tests

The 24 force readings in each row of ablation.csv have the same noise standard deviation, 0.0009. The number of simultaneous flux readings changes from 0 to 24, with flux noise standard deviation 0.04. All four estimators are refitted with 148 modes and evaluated through mode 4096 with a bound on the remainder. The fixed reference weights in analytic.csv were instead obtained with 104 modes. This accounts for a small difference in the last digits.

For piecewise.csv the two signs have the same quadratic spectrum. If $u=r+1/4$, the positive-sign sine amplitude is $8a[\sin(\omega_k u)-\sin(\omega_k r)]/\omega_k^2$. The script evaluates the linear term with the closed expression for $T_r$ and the quadratic term with the cosine kernel in Appendix D at 50 decimal working digits. At zero speed the latter calculation uses the cosine series of the fourth Bernoulli polynomial. Both responses are checked against 65,536 Fourier modes. The quadratic tail is bounded by $128a^2/[3(2\pi)^4K^3]$ at $K=65536$. The separate tolerances for the Fourier checks include floating-point rounding.

## 结果索引

- analytic.csv 由闭式偏差和观测协方差计算误差，同时列出原模拟值与近似模拟标准误。统计范围固定为八个剖面。模拟误差不衡量模型失配。
- ablation.csv 在布点和力噪声不变时分别拟合纯力与联测权重，四个方案统一采用 148 模。原 12 档归档权重采用 104 模，两种结果末位略有差别。
- piecewise.csv 给出六种斜率达到边界的分段线性剖面的偏差、分项和联合误差。这里沿用既有权重，单个剖面的最坏结果仅指六个样本中的最大值。
- results.txt 汇集反力、模拟、仿射上下界、仅测力稳定性检验与低噪声反例。CSV 中保留原始无量纲数值，正文以 $10^{-5}$ 为单位的误差表需乘以 $10^5$ 后对照。
