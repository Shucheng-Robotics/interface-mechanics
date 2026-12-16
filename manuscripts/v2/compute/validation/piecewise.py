"""Six slope-saturating profiles, evaluated with the archived 24-run weights.

The sign below is for g = ell + sign * h_r. The linear contribution is
-sign * T_r. Quadratic terms are summed with a periodic Green function and
checked against a 65,536-mode Fourier evaluation.
"""

import csv
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "figures"
mp.mp.dps = 50
num = mp.mpf
a, d, beta = map(num, [".05", ".1", ".006"])
U = num(".0001")
K = 65536


def linear(p, r):
    """T_r in the four / eight state prior."""
    if p == 0:
        return d * a * ((num(".375") - r) ** 2 - num(5) / 64)
    ratio = mp.cosh((num(".375") - r) * p) / (mp.cosh(p / 8) * mp.cosh(p / 4))
    return 2 * d * a * (ratio - 1) / p**2


def quadratic(p, r):
    """Evaluate the h_r-only diffusion spectrum via its cosine kernel."""

    def kernel(s):
        k0 = (s * s - s + num(1) / 6) / 4
        if p == 0:
            # Sum_{k>=1} cos(2*pi*k*s)/(2*pi*k)^4 on [0,1].
            return -(s * s * (1 - s) ** 2 - num(1) / 30) / 48
        kp = mp.cosh(p * (s - num(".5"))) / (4 * p * mp.sinh(p / 2)) - 1 / (2 * p * p)
        return (k0 - kp) / p**2

    b = r + num(".25")
    # (sin(w*b)-sin(w*r))^2 = 1 - [cos(2*w*b)+cos(2*w*r)]/2
    #                           - cos(w*(b-r)) + cos(w*(b+r)).
    return (
        32
        * a
        * a
        * (
            kernel(num(0))
            - (kernel(2 * b) + kernel(2 * r)) / 2
            - kernel(b - r)
            + kernel(b + r)
        )
    )


def responses(speeds, r):
    """Returns T, Q at zero and all sampled magnitudes, with Fourier checks."""
    omega = (2 * np.pi) * np.arange(1, K + 1)
    amp = (
        8
        * float(a)
        * (np.sin((float(r) + 0.25) * omega) - np.sin(float(r) * omega))
        / omega**2
    )
    out = {}
    for p in speeds:
        t, q = linear(p, r), quadratic(p, r)
        filt = 1 / (1 + (float(p) / omega) ** 2)
        # h_r has sine amplitudes amp. For ell+h_r the linear term is -T_r.
        assert abs((2 * float(d) * amp / omega) @ filt - float(t)) < 1e-15
        assert abs((amp * amp / 2) @ filt - float(q)) < 1e-17
        out[p] = t, q
    return out


def evaluate(rows, values, sign):
    t0, q0 = values[num(0)]
    b0 = d * d / 12 - sign * t0 + q0
    est = [num(rows[0]["intercept_" + tag]) for tag in ("beta", "b0")]
    variance = [num(0), num(0)]
    for row in rows:
        p = num(row["p"])
        t, q = values[p]
        xf = p * (beta - sign * t + q) / num(".0009")
        xj = sign * p**2 * t / num(".008")
        for i, tag in enumerate(("beta", "b0")):
            wf, wj = num(row[tag + "F"]), num(row[tag + "J"])
            est[i] += wf * xf + wj * xj
            variance[i] += U * U * (wf * wf / int(row["nF"]) + wj * wj / int(row["nJ"]))
    bias = (U * est[0] - beta, U * est[1] + d * d / 12 - b0)
    errors = [mp.sqrt(v + m * m) for v, m in zip(variance, bias)]
    return (b0, *bias, *errors, mp.sqrt(sum(e * e for e in errors)))


def main():
    with (FIG / "weights.csv").open(encoding="utf-8-sig") as stream:
        wt = [row for row in csv.DictReader(stream) if row["sigma"] == "0.005"]
    plans = {
        name: [row for row in wt if row["name"] == name] for name in ("baseline", "joint18")
    }
    speeds = {num(0)} | {num(row["p"]) for plan in plans.values() for row in plan}
    print("Quadratic tail bound", mp.nstr(128 * a * a / (3 * (2 * mp.pi) ** 4 * K**3), 12))
    maxima = {name: num(0) for name in plans}
    with (HERE / "piecewise.csv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            [
                "layout",
                "r",
                "sign",
                "b0",
                "bias_beta",
                "bias_b0",
                "rmse_beta",
                "rmse_b0",
                "rmse_joint",
            ]
        )
        for r in ("0", "0.03965", "0.05276739"):
            values = responses(speeds, num(r))
            for sign in (-1, 1):
                for name, rows in plans.items():
                    vals = evaluate(rows, values, sign)
                    writer.writerow([name, r, sign, *(mp.nstr(x, 18) for x in vals)])
                    maxima[name] = max(maxima[name], vals[-1])
    for name, peak in maxima.items():
        print(name, "max joint RMSE", mp.nstr(peak, 18))


if __name__ == "__main__":
    main()
