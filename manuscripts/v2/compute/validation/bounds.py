"""Interval evaluations of the affine bounds in Appendices C and D.

Treat the saved decimal weights as the estimator actually applied. The error
in its response to a constant structural resistance is explicitly included.
Use 26 decimal working digits and analytical interpolation and tail bounds.
"""

from mpmath import iv
from pathlib import Path
import csv

iv.dps = 26
f = iv.mpf
sigma = f(".005")
sf, sj = f(".18"), f("8")
u = f(".0001")
d, a = f(".1"), f(".05")


def cosh(z):
    return (iv.exp(z) + iv.exp(-z)) / 2


def T(p, r):
    return 2 * d * a / p**2 * (cosh((f(".375") - r) * p) / cosh(p / 8) / cosh(p / 4) - 1)


def t0(r):
    return d * a * ((f(".375") - r) ** 2 - f(5) / 64)


def benchmark_lower():
    r, q = f(".03965"), f(".9405")
    h = [f(".003"), iv.sqrt(q) * t0(r), iv.sqrt(1 - q) * t0(0)]
    M = [[int(k == j) for j in range(3)] for k in range(3)]
    for p in map(f, [".5", 1, 2, 3, 4, 6, 8, 10, 13, 16, 19, 22]):
        v = [h[0], iv.sqrt(q) * T(p, r), iv.sqrt(1 - q) * T(p, 0)]
        for j in range(3):
            for k in range(3):
                M[j][k] += (
                    2
                    * v[j]
                    * v[k]
                    * ((p / sf) ** 2 + int(min(j, k) > 0) * (p**2 / (2 * d * sj)) ** 2)
                    / sigma**2
                )
    (A, B, C), (_, D, E), (_, _, G) = M
    a11 = D * G - E**2
    a22 = A * G - C**2
    a33 = A * D - B**2
    a23 = B * C - A * E
    det = A * a11 - B * (B * G - C * E) + C * (B * E - C * D)
    return iv.sqrt(
        (a11 * h[0] ** 2 + a22 * h[1] ** 2 + a33 * h[2] ** 2 + 2 * a23 * h[1] * h[2]) / det
    )


def output_upper(csvfile):
    with open(csvfile, encoding="utf8") as fp:
        rows = [
            r for r in csv.DictReader(fp) if r["name"] == "joint18" and r["sigma"] == "0.005"
        ]
    assert len(rows) == 2
    assert [(r["p"], r["nF"], r["nJ"]) for r in rows] == [
        ("4.827", "18", "18"),
        ("22.0", "6", "6"),
    ]
    p = [f(r["p"]) for r in rows]
    n = [f(r["nF"]) for r in rows]
    cv, cu = iv.sqrt(8) * d * a / u, a * a / u
    kmax = 4096
    mse = []
    for j, tag in enumerate(("beta", "b0")):
        of = f(rows[0]["intercept_" + tag])
        wf = [f(r[tag + "F"]) for r in rows]
        wj = [f(r[tag + "J"]) for r in rows]
        f0 = [b * z * u / (sigma * sf) for b, z in zip(wf, p)]
        f1 = [-b * z**2 * u / (2 * d * sigma * sj) for b, z in zip(wj, p)]
        err_beta = abs((1 - j) - sum(f0)) * f("0.009") / u
        Le = j + sum(abs(z) for z in f0)
        Lt = Le + sum(abs(z) for z in f1)
        dev_v = (cv * Lt) ** 2 / (3 * (2 * iv.pi) ** 4 * kmax**3)
        dev_u = (abs(of) + cu * Le / (2 * iv.pi * (kmax + 1)) ** 2).b
        for k in range(1, kmax + 1):
            x = 1 / (2 * iv.pi * k) ** 2
            z = [1 / (1 + v * v * x) for v in p]
            eu = j - sum(b * g for b, g in zip(f0, z))
            ev = eu - sum(b * g for b, g in zip(f1, z))
            dev_u = max(dev_u, abs(cu * x * eu - of).b)
            dev_v += (cv * x * ev) ** 2
        variance = sum((b * b + g * g) / v for b, g, v in zip(wf, wj, n))
        mse.append(u**2 * ((iv.sqrt(dev_v) + dev_u + err_beta) ** 2 + variance))
    return iv.sqrt(sum(mse))


def force_only():
    """Apply the two-sign bound on the r=0 profile, using only the force row."""

    def norm(*x):
        return iv.sqrt(sum(a * a for a in x))

    def t(p):
        w = iv.exp(p / 4)
        return (1 - 2 / (w + 1 / w)) / 100 / p**2

    def x(p):
        g = p / f(".18")
        return g * f(".003"), g * t(p)

    u, v = f(".003"), f(".0003125")
    s = f(".005")

    def projected_test(p, n):
        a, b, c = 1, 0, 1
        for z, n0 in zip(p, n):
            g, h = x(f(z))
            a += f(n0) * g**2 / s**2
            b += f(n0) * g * h / s**2
            c += f(n0) * h**2 / s**2
        det = a * c - b**2
        return u * c / det, -v * b / det, -u * b / det, v * a / det

    def fixed(p, n):
        a, b, c, d = projected_test(p, n)
        return iv.sqrt(u * a + v * d)

    def arbitrary():
        a, b, c, d = projected_test(["4.74464", 22], [24 * f(".794826"), 24 * f(".205174")])

        def sens(p):
            g, h = x(p)
            return norm(g * a + h * c, g * b + h * d)

        gap = f(".001")
        # D(0) = 0. The remaining positive grid and the interpolation remainder
        # suffice, since ||D(p)Y|| is even.
        peak = max(sens(i * gap).b for i in range(1, 22001))
        d2 = f(".005") / (2 * iv.pi * f(".18")) * norm(c, d)
        upper = peak + d2 * gap**2 / 8
        return (u * a + v * d) / iv.sqrt(a * a + b * b + c * c + d * d + 24 * upper**2 / s**2)

    return fixed(["4.827", 22], [18, 6]), arbitrary()


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[2] / "figures" / "weights.csv"
    lower, upper = benchmark_lower() * 100000, output_upper(path) * 100000
    fixed, any_speed = [x * 100000 for x in force_only()]
    print("Affine bounds in units of 1e-5")
    print("Reference lower", lower)
    print("Joint 18+6 feasible upper", upper)
    print("Force-only lower, fixed 18+6", fixed)
    print("Force-only lower, any 24 fixed speeds", any_speed)
    print("Guaranteed gain over reference", 1 - upper / lower)
    print("Guaranteed gain over fixed pure force", 1 - upper / fixed)
    print("Guaranteed gain over arbitrary fixed pure force", 1 - upper / any_speed)
    assert lower > f("9.050") and upper < f("7.650") and 1 - upper / lower > f(".154")
    assert fixed > f("8.416") and 1 - upper / fixed > f(".091")
    assert any_speed > f("8.376") and 1 - upper / any_speed > f(".0866")
