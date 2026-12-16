"""Independent force calculation from the configurational derivative.
Integrate the travelling chemical field from the stable endpoint using the
Volterra solution, without the design matrix or the BVP collocation solver.
"""

from risk import sine, cosine, omega, d, beta, linear, quadratic, inputs
import numpy as np
from numpy.polynomial.legendre import leggauss


def speeds():
    vel = {float(r["p"]) for r in inputs("weights")}
    return sorted(vel | {-p for p in vel})


def run(n):
    z, w = leggauss(n)
    z, w = (z + 1) / 2, w / 2
    speeds_list = speeds()
    errors = []
    for p in speeds_list:
        base = 0.0 if p > 0 else 1.0
        dx = z - base
        t = base + dx[:, None] * z
        W = np.exp(-p * (z[:, None] - t)) * w
        ef = np.exp(p * z) * w
        jr = -p * (0.4 + d * (-1 / np.expm1(-p) - 1 / p))
        br = d * d * (0.5 / np.tanh(p / 2) / p - 1 / p**2)
        for j, (B, C) in enumerate(zip(sine, cosine)):

            def g(x):
                y = x[..., None] * omega
                return 0.4 + d * x + np.sin(y) @ B + np.cos(y) @ C

            gp = (
                d
                + np.cos(z[:, None] * omega) @ (B * omega)
                - np.sin(z[:, None] * omega) @ (C * omega)
            )
            mean = (g(z) @ ef) / ef.sum()
            u = -p * dx * np.sum(W * (g(t) - mean), axis=1)
            conc = u + g(z)
            Freaction = beta * p + w @ (u * gp)
            Fpower = beta * p + p * (w @ ((conc - mean) ** 2))
            r = 1 / (1 + (p / omega) ** 2)
            Fspec = p * (beta + br + r @ (linear[j] + quadratic[j]))
            Jspec = jr + np.sum(p**2 * (omega * B - p * C) / (p**2 + omega**2))
            errors.append(
                [
                    abs(Freaction - Fpower),
                    abs(Freaction - Fspec),
                    abs(-p * mean - Jspec),
                    abs((conc @ w) - mean),
                ]
            )
    err = np.max(errors, axis=0)
    print(n, len(errors), err)
    assert max(err) < 1e-10


if __name__ == "__main__":
    print(
        "Nodes, cases, max errors: F_reaction-F_power, F_reaction-F_spectrum, J_integral-J_spectrum, mean"
    )
    for n in [32, 64, 128]:
        run(n)
    # Nominal scales define noise, not clipping.
    for p in [22.0, -22.0]:
        F = p * (0.009 + d * d * (1 / (2 * p * np.tanh(p / 2)) - 1 / p**2))
        J = -p * (0.4 + d * (1 / (-np.expm1(-p)) - 1 / p))
        print("Linear ramp, p, F, J", p, F, J)
    # A residual odd drag calibrated with equal and opposite errors.
    p = np.array(speeds())
    kappa = 4e-5
    assert np.allclose(
        p * (beta + kappa) - p * kappa, p * (beta - kappa) + p * kappa, rtol=0, atol=1e-15
    )
    print("Largest absolute error of an uncalibrated linear force", max(abs(kappa * p)))
