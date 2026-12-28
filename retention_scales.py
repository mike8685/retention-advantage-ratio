"""Measures of the spacing advantage across retention intervals.

Vertical measures compare recall at the same delay on three scales:
    log success ratio   l  = ln(P_s / P_m)                (the retention advantage ratio on the log scale)
    log odds ratio      lo = logit(P_s) - logit(P_m)
    log failure ratio   lf = ln((1 - P_m) / (1 - P_s))
The horizontal measure compares delays at the same recall level:
    retention-time multiplier  kappa = t / t_m(P_s(t)),
where t_m(p) is the delay at which the massed curve has fallen to p.

Everything works from cell means and their standard errors, so it runs on published summary data.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DIGITIZING_SD = 0.004  # reading error of a cell mean taken from a figure (proportion units)

# Standard-error imputation constants for cells whose error bar is hidden by its marker (see data file header).
K_RECALL = {7: 0.31, 35: 0.38, 70: 0.38, 350: 0.21}
K_RECOG = 0.33


def logit(p):
    p = np.asarray(p, dtype=float)
    return np.log(p / (1 - p))


def expit(x):
    return 1 / (1 + np.exp(-np.asarray(x, dtype=float)))


# ----------------------------------------------------------------------------------------------- data
def load_cepeda():
    """Cepeda et al. (2008) Figure 3 cell means with a complete set of standard errors."""
    d = pd.read_csv(DATA / "cepeda2008_fig3.csv", comment="#")
    k = d["ri_days"].map(K_RECALL)
    imp = k * np.sqrt(d["recall"] * (1 - d["recall"]) / d["n"])
    d["recall_sem"] = d["recall_sem"].fillna(imp)
    imp = K_RECOG * np.sqrt(d["recog"] * (1 - d["recog"]) / d["n"])
    d["recog_sem"] = d["recog_sem"].fillna(imp)
    return d


def load_other():
    return pd.read_csv(DATA / "other_studies.csv", comment="#")


# ------------------------------------------------------------------------------------ vertical scales
def vertical(ps, ss, pm, sm):
    """Three log contrasts of a spaced cell (ps, ss) against a massed cell (pm, sm), each with its SE.

    Standard errors are first-order (delta method) and assume independent groups.
    """
    ps, ss, pm, sm = (np.asarray(v, dtype=float) for v in (ps, ss, pm, sm))
    out = {
        "l_ratio": np.log(ps / pm),
        "se_ratio": np.sqrt((ss / ps) ** 2 + (sm / pm) ** 2),
        "l_odds": logit(ps) - logit(pm),
        "se_odds": np.sqrt((ss / (ps * (1 - ps))) ** 2 + (sm / (pm * (1 - pm))) ** 2),
        "l_fail": np.log((1 - pm) / (1 - ps)),
        "se_fail": np.sqrt((ss / (1 - ps)) ** 2 + (sm / (1 - pm)) ** 2),
        "ceiling": -np.log(pm),  # the largest log success ratio the massed baseline allows
    }
    return out


# ---------------------------------------------------------------------------------- horizontal measure
def massed_inverse(t_m, p_m, p, scale="logit"):
    """Delay at which the massed curve equals p.

    The massed curve is piecewise linear in ln(t) against logit(p) (or against p when scale="linear"),
    through the tested delays; outside them the nearest segment is extended. Returns (delay, extrapolated).
    """
    t_m = np.asarray(t_m, dtype=float)
    p_m = np.asarray(p_m, dtype=float)
    f = logit if scale == "logit" else (lambda v: np.asarray(v, dtype=float))
    x, y = np.log(t_m), f(np.clip(p_m, 1e-4, 1 - 1e-4))
    yq = f(np.clip(p, 1e-4, 1 - 1e-4))
    yq = np.atleast_1d(yq)
    out = np.empty_like(yq)
    for i, v in enumerate(yq):
        # find the segment whose y-range brackets v (y decreases with x when the curve is monotone)
        j = None
        for s in range(len(x) - 1):
            lo, hi = sorted((y[s], y[s + 1]))
            if lo <= v <= hi and y[s] != y[s + 1]:
                j = s
                break
        if j is None:
            j = 0 if v > y[0] else len(x) - 2
        slope = (y[j + 1] - y[j]) / (x[j + 1] - x[j])
        # a flat segment carries no time information; cap the exponent so draws near a flat curve stay finite
        out[i] = np.exp(np.clip(x[j] + (v - y[j]) / slope, -50, 50)) if slope != 0 else np.nan
    extrap = (np.atleast_1d(p) > p_m.max()) | (np.atleast_1d(p) < p_m.min())
    return out, extrap


def kappa(t, p_spaced, t_m, p_m, scale="logit"):
    """Retention-time multiplier: the spaced condition at delay t performs like the massed one at t / kappa."""
    t0, extrap = massed_inverse(t_m, p_m, p_spaced, scale)
    return np.asarray(t, dtype=float) / t0, extrap


def draw_cells(mean, sem, rng, size):
    """Parametric bootstrap draws of cell means (normal, reading error added, kept inside (0, 1))."""
    mean, sem = np.asarray(mean, dtype=float), np.asarray(sem, dtype=float)
    sd = np.sqrt(sem ** 2 + DIGITIZING_SD ** 2)
    return np.clip(rng.normal(mean, sd, size=(size, len(mean))), 0.004, 0.996)


# ------------------------------------------------------------------------------------- surface models
CEPEDA_PUBLISHED = dict(b=0.011, p=0.760, a=0.017, c=0.092, d=3.453)


def cepeda_surface(t, g, b, p, a, c, d):
    """Cepeda et al. (2008): shared time scale b, gap-specific exponent R(g)."""
    A = p + (1 - p) * np.exp(-a * g)
    R = 1 + c * (np.log(g + 1) - d) ** 2
    return A * (1 + b * t) ** (-R)


def kappa_from_surface(t, g, **par):
    """Retention-time multiplier implied by the Cepeda surface (closed form)."""
    b = par["b"]
    R0 = 1 + par["c"] * par["d"] ** 2
    A = par["p"] + (1 - par["p"]) * np.exp(-par["a"] * g)
    R = 1 + par["c"] * (np.log(g + 1) - par["d"]) ** 2
    # (1 + b t0)^(-R0) = A (1 + b t)^(-R)
    t0 = ((1 + b * t) ** (R / R0) * A ** (-1 / R0) - 1) / b
    return t / t0


def stretch_surface(t, g, b, lam, floor, kmax, rstar, p, a):
    """Time-rescaling surface: spacing divides elapsed time by kappa, which depends only on gap / delay.

        recall(t, g) = A(g) * F(t / kappa(g / t)),   F(u) = floor + (1 - floor) * (1 + b u)^(-lam)
        kappa(r) = 1 + (kmax - 1) * (r / rstar) * exp(1 - r / rstar)

    kappa peaks at kmax when the gap is rstar times the delay and returns to 1 for gaps that are
    very short or very long relative to the delay.
    """
    r = g / t
    k = 1 + (kmax - 1) * (r / rstar) * np.exp(1 - r / rstar)
    A = p + (1 - p) * np.exp(-a * g)
    u = t / k
    return A * (floor + (1 - floor) * (1 + b * u) ** (-lam))
