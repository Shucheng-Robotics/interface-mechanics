"""Pairs with identical sampled data and a low-noise comparison of layouts."""

import numpy as np
from math import pi
from risk import scale_F, scale_J

P = 22.0
d = 0.1
w = 2 * pi
a = 0.05
lam = (1 + (P / (2 * w)) ** 2) / (1 + (P / w) ** 2)
A = a / (w * (1 + 4 * lam))
u, v = np.polynomial.legendre.leggauss(160)
s = (u + 1) / 2
v /= 2
perturb = A * (np.sin(w * s) - 2 * lam * np.sin(2 * w * s))
g = 0.4 + d * s + np.array([perturb, -perturb])
variance = ((g - 0.45) ** 2) @ v
print("b0 pair", variance, "half gap", abs(np.diff(variance)[0]) / 2)
for p in [-22.0, -4.827, 0.5, 4.827, 22.0]:
    weights = np.exp(p * s) * v
    J = -p * (g @ weights) / weights.sum()
    Delta_b = -4 * d * A / w * (1 / (1 + p * p / w**2) - lam / (1 + p * p / (4 * w**2)))
    assert abs((J[0] - J[1]) + p * p / (2 * d) * Delta_b) < 1e-13
    print("velocity, delta F, delta J", p, p * Delta_b, J[0] - J[1])

print("Blind pair for the recommended layout")
k = np.array([1.0, 2.0, 4.0])
omega = w * k
speeds = np.array([4.827, 22.0])
M = 1 / (omega[None, :] ** 2 + speeds[:, None] ** 2)
coeff = np.cross(M[0], M[1])
coeff *= a / np.sum(np.abs(coeff))
perturb = np.sin(s[:, None] * omega[None, :]) @ (coeff / omega)
g = 0.4 + d * s + np.array([perturb, -perturb])
variance = ((g - 0.45) ** 2) @ v
assert np.max(np.abs(M @ coeff)) < 1e-18
assert abs(variance[0] - variance[1] + 4 * d * np.sum(coeff / omega**2)) < 1e-16
print("b0, minimax lower bound:", variance, abs(variance[1] - variance[0]) / 2)
for p in np.r_[speeds, -speeds]:
    weights = np.exp(p * s) * v
    J = -p * (g @ weights) / weights.sum()
    assert abs(J[0] - J[1]) < 1e-13


floor = 2 * d * abs(np.sum(coeff / omega**2))
# Apply a three-zero filter to the cross-term-free residual on the reference layout.
pp = np.array([3.0, 10.0, 16.0, 22.0])
q = pp**2
nodes = (w * np.arange(1, 4)) ** 2
h = np.array([np.prod(1 + nodes / z) / np.prod(1 - q[q != z] / z) for z in q])
assert abs(h.sum() - 1) < 1e-12
assert np.linalg.norm(h @ (nodes / (q[:, None] + nodes))) < 1e-12
rb = a * a / (2 * (4 * w) ** 2)
rt = d * d * 0.25 * 0.25 / (w**4)
sb2 = (((h * scale_F / pp) ** 2 + (h * 2 * d * scale_J / q) ** 2) / 2).sum()
st2 = 0.5 * scale_F**2 * ((4 / 3 / 0.5) ** 2 + (1 / 3) ** 2)
# B0 uses p=.5,1. Its noise is independent of the beta estimator.
tiny = 1e-5
upper = np.sqrt(rb**2 + (rb + rt) ** 2 + tiny**2 * (2 * sb2 + st2))
print(
    "Reference weights, beta and total bias bounds, scaled sds, joint risk upper",
    h,
    rb,
    rt,
    np.sqrt(sb2),
    np.sqrt(st2),
    upper,
)
assert upper < floor
