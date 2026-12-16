"""Exact finite-spectrum risk, simulation precision and fixed-layout comparisons."""

import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "figures"
w = 2 * np.pi
sigma = 0.005
scale_F, scale_J = 0.18, 8.0
a, d, U, beta = 0.05, 0.1, 1.0e-4, 0.006
# The eight fixed profiles, same order as in compute/design/validate.py.
lam = (4 * w * w + 22**2) / (4 * (w * w + 22**2))
A = a / w / (1 + 4 * lam)
sine = np.array(
    [
        [0, 0, 0],
        [a / w, 0, 0],
        [-a / w, 0, 0],
        [0.002, -0.0009, 0.00025],
        [0, 0, 0],
        [A, -2 * A * lam, 0],
        [-A, 2 * A * lam, 0],
        [0, 0, a / (3 * w)],
    ]
)
cosine = np.zeros_like(sine)
cosine[3] = [0.001, -0.001, 0]
cosine[4] = [0.0026, -0.0026, 0]
omega = w * np.arange(1, 4)
linear = -2 * d * sine / omega
quadratic = (sine**2 + cosine**2) / 2


def inputs(name):
    with (FIG / (name + ".csv")).open(encoding="utf-8-sig") as stream:
        return [row for row in csv.DictReader(stream) if float(row["sigma"]) == sigma]


def export(name, rows):
    with (HERE / (name + ".csv")).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def risk(p, n, m, wf, wj, intercept, replicates=30000):
    """Use the analytical spectral responses and paired Gaussian covariance."""
    assert np.all(wj[:, m == 0] == 0)
    cov = U**2 * ((wf / n) @ wf.T + (wj / np.maximum(1, m)) @ wj.T)
    r = 1 / (1 + (p[:, None] / omega) ** 2)
    xf = p[:, None] * (beta + r @ (linear + quadratic).T) / (sigma * scale_F)
    xj = -p[:, None] ** 2 * (r @ linear.T) / (2 * d * sigma * scale_J)
    pred = U * (intercept[:, None] + wf @ xf + wj @ xj)
    target = np.stack([np.full(len(sine), beta), (linear + quadratic).sum(axis=1)])
    bias = pred - target
    components = np.sqrt((bias**2).mean(axis=1) + np.diag(cov))
    rmse = np.linalg.norm(components)
    # Propagate the variance of the average squared norm through the square root.
    var_mse = (2 * np.trace(cov @ cov) + 4 * np.trace(bias.T @ cov @ bias) / len(sine)) / (
        len(sine) * replicates
    )
    return components, rmse, np.sqrt(var_mse) / (2 * rmse)


def fixed():
    weights = inputs("weights")
    rows = []
    for sim in inputs("simulation"):
        name = sim["name"]
        plan = [z for z in weights if z["name"] == name]

        def column(key):
            return np.array([float(r[key]) for r in plan])

        p, n, m = map(column, ("p", "nF", "nJ"))
        wf = np.stack([column("betaF"), column("b0F")])
        wj = np.stack([column("betaJ"), column("b0J")])
        offset = np.array([column("intercept_beta")[0], column("intercept_b0")[0]])
        components, rmse, se = risk(p, n, m, wf, wj, offset, int(sim["repeats_per_profile"]))
        assert abs(float(sim["joint_exact"]) - rmse) < 2e-12
        rows.append(
            dict(
                layout=name,
                beta_exact=components[0],
                b0_exact=components[1],
                joint_exact=rmse,
                joint_mc=float(sim["joint_mc"]),
                joint_mc_se=se,
            )
        )
    export("analytic", rows)
    byname = {row["layout"]: row for row in rows}
    ref, new, alt = [byname[key] for key in ("baseline", "joint18", "joint20")]
    gain = [
        1 - new[k] / ref[k] for k in ("beta_exact", "b0_exact", "joint_exact", "joint_mc")
    ]
    print("Fractional gains (beta, b0, joint, simulated joint)", *gain)
    relative_se = np.hypot(*(z["joint_mc_se"] / z["joint_exact"] for z in (new, ref)))
    print(
        "Approximate 95% simulation half-width for the gain",
        1.96 * (1 - gain[2]) * relative_se,
    )
    print(
        "Simulation SE for 18+6 minus 20+4", np.hypot(new["joint_mc_se"], alt["joint_mc_se"])
    )
    plans = {row["name"]: row for row in inputs("designs")}
    sd = np.array([float(plans["baseline"]["sd_" + k]) for k in ("beta", "b0")])
    ub = np.array([float(plans["joint18"]["upper_" + k]) for k in ("beta", "b0")])
    print(
        "Pointwise improvement lower bounds for the two fixed estimators",
        1 - np.r_[ub, np.linalg.norm(ub)] / np.r_[sd, np.linalg.norm(sd)],
    )
    assert np.all(sd > ub)


def ablation():
    """Keep force counts fixed, refit all weights with 148 modes in all four cases."""
    sys.path.insert(0, str(HERE.parent / "design"))
    import design

    rows = []
    for label, p, n in [
        ("ref", design.vel, np.full(12, 2)),
        ("18+6", np.array([4.827, 22.0]), np.array([18, 6])),
    ]:
        for flux in (False, True):
            m = n * int(flux)
            fit = design.make(label, p, n, m, K=148)
            wf, wj = np.split(fit["W"], 2, axis=1)
            components, rmse, _ = risk(p, n, m, wf, wj, fit["offset"])
            assert rmse <= fit["risk"] * U
            rows.append(
                dict(
                    layout=label,
                    flux_count=m.sum(),
                    beta=components[0],
                    b0=components[1],
                    exact_joint=rmse,
                    upper=fit["risk"] * U,
                )
            )
        print(
            "Within-layout flux gain",
            label,
            1 - rows[-1]["exact_joint"] / rows[-2]["exact_joint"],
        )
    export("ablation", rows)


if __name__ == "__main__":
    fixed()
    ablation()
