"""Fresh B-only raw-count Poisson baseline fit; no Coulomb or source fit here."""

from ctypes import c_double, c_int

import numpy as np
import ROOT as R


def deviance(s, m, ratio):
    if np.any(ratio <= 0) or not np.isfinite(ratio).all():
        return 1e30
    total = s + m
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(
            2
            * np.sum(
                np.where(
                    s > 0, s * np.log(np.maximum(s, 1e-300) * (1 + ratio) / (ratio * total)), 0
                )
                + np.where(m > 0, m * np.log(np.maximum(m, 1e-300) * (1 + ratio) / total), 0)
            )
        )


def baseline_mask(q, s, m):
    extent = np.max(abs(q), axis=1)
    return (extent >= 0.08 - 1e-10) & (extent <= 0.20 + 1e-10) & (s + m > 0)


def baseline_prefit(q, s, m, exposure):
    outer = baseline_mask(q, s, m)
    if outer.sum() <= 12:
        raise ValueError("Insufficient baseline bins")
    basis = np.column_stack([q, q * q])
    mu = basis[outer].mean(axis=0)
    basis -= mu

    def baseline(v):
        x, y, z = q.T
        amp = v[7] + (v[11] - v[7]) * x * x / 0.04
        return (v[0] + basis @ v[1:7]) * (
            1 - amp * np.exp(-0.5 * ((y - v[8] * x) / v[9]) ** 2 - 0.5 * (z / v[10]) ** 2)
        )

    def objective(v):
        return deviance(s[outer], m[outer], exposure * baseline(v)[outer])

    def fcn(n, grad, f, par, flag):
        f.value = objective(np.array([par[i] for i in range(12)]))

    minim = R.TMinuit(12)
    minim.SetPrintLevel(-1)
    minim.SetFCN(fcn)
    names = [
        "p0",
        "a_out",
        "a_side",
        "a_long",
        "b_out",
        "b_side",
        "b_long",
        "A0",
        "slope",
        "width_side",
        "width_long",
        "Aedge",
    ]
    seed = [1] + [0] * 6 + [0.01, 0, 0.03, 0.03, 0.003]
    steps = [0.001] + [0.01] * 3 + [0.05] * 3 + [0.001, 0.02, 0.002, 0.002, 0.001]
    bounds = (
        [(0.5, 1.5)] + [(0, 0)] * 6 + [(0, 0.08), (-1, 1), (0.008, 0.08), (0.008, 0.10), (0, 0.08)]
    )
    for i in range(12):
        minim.DefineParameter(i, names[i], seed[i], steps[i], *bounds[i])
    status = c_int()
    minim.mnexcm("MIGRAD", np.array([5000.0, 0.1]), 2, status)
    migrad = status.value
    minim.mnexcm("HESSE", np.array([1000.0]), 1, status)
    hesse = status.value
    attempts = [{"migrad_status": migrad, "hesse_status": hesse}]
    # Retry only failed minimization from its current point and HESSE curvature.
    # Same objective, limits, tolerance and selected data; never accept status != 0.
    if migrad != 0:
        minim.mnexcm("MIGRAD", np.array([10000.0, 0.1]), 2, status)
        migrad = status.value
        minim.mnexcm("HESSE", np.array([1000.0]), 1, status)
        hesse = status.value
        attempts.append({"migrad_status": migrad, "hesse_status": hesse})
    pars = []
    errors = []
    for i in range(12):
        v, e = c_double(), c_double()
        minim.GetParameter(i, v, e)
        pars.append(v.value)
        errors.append(e.value)
    cov = np.zeros(144)
    minim.mnemat(cov, 12)
    return baseline(np.array(pars)), {
        "parameters": pars,
        "errors": errors,
        "names": names,
        "basis_mean": mu.tolist(),
        "covariance": cov.reshape(12, 12).tolist(),
        "PML": objective(np.array(pars)),
        "ndf": int(outer.sum()) - 12,
        "migrad_status": migrad,
        "hesse_status": hesse,
        "minimization_attempts": attempts,
        "outer_range_GeV": [0.08, 0.20],
        "definition": "B-only raw SE/ME prefit; fixed exposure; no Coulomb/QS; polynomial cross terms and long tilt zero",
    }
