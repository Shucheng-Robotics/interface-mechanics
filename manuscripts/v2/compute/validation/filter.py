"""Force-only stability. Finite cutoffs illustrate the kernel estimates.
Frequency sums and differences stop at 16 N, without a fictitious terminal jump.
The sampled cosine series uses 128 N uniform points for the L1 integral.
The partial fractions are separately verified at 25 m working digits.
"""

import numpy as np
import mpmath as mp

P = 22.0
w = 2 * np.pi
print("m   sum(a^2)/N  N sum(delta_a^2)  sampled L1 norm")
for m in [4, 8, 16, 32, 64]:
    N = m * (m + 1)
    k = np.arange(m + 1, 16 * N + 1)
    y = k / N
    q = np.linspace(P * P / 4, P * P, 3 * m)
    R = np.ones_like(y)
    for j in range(1, m + 1):
        R *= 1 - (j / k) ** 2
    for x in q:
        R /= 1 + x / (k * w) ** 2
    ar = y**2 * np.sin(m * np.arcsin((m + 1) / k)) ** 4 * R
    modes = np.r_[np.zeros(m + 1), ar, np.zeros(48 * N)]
    trig = np.fft.irfft(modes) * (len(modes) - 1)
    print(
        m,
        *(
            float(x)
            for x in [
                np.sum(modes**2) / N,
                N * np.sum(np.diff(modes[: 16 * N + 1]) ** 2),
                np.mean(abs(trig)),
            ]
        )
    )

for m in [4, 8, 16]:
    mp.mp.dps = 25 * m
    qs = [mp.mpf(121) * (1 + mp.mpf(3) * k / (3 * m - 1)) for k in range(3 * m)]
    xs = [1 / (2 * mp.pi * j) ** 2 for j in range(1, m + 2)]
    D = xs[-1]

    def Q(x):
        if x == 0:
            return 1
        return (
            mp.fprod(1 - x / t for t in xs[:-1])
            * ((1 - mp.chebyt(m, 1 - 2 * x / D)) / (2 * m * m * x / D)) ** 2
        )

    weights = [Q(-1 / q) / mp.fprod(1 - p / q for p in qs if p != q) for q in qs]
    for t in [0] + xs + [D / (m * m), D / 400, D / 9]:
        direct = Q(t) / mp.fprod(1 + q * t for q in qs)
        value = mp.fsum(u / (1 + q * t) for u, q in zip(weights, qs))
        assert abs(value - direct) < mp.mpf("1e-32")
    print("m", m, "partial fractions: OK")
