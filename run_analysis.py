"""Reanalysis of multi-interval spacing data on three vertical scales and one horizontal measure.

    python run_analysis.py

Writes results/results.json and results/*.csv. Every number in the manuscript comes from these files.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import spearmanr
from sklearn.isotonic import IsotonicRegression

import retention_scales as rs

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(exist_ok=True)
SEED = 20261227
NBOOT = 10000
COMMON_GAPS = [1, 7, 21, 105]  # gaps tested at all four retention intervals
RIS = [7, 35, 70, 350]


def pct(a, q):
    return [float(v) for v in np.nanpercentile(a, q)]


def two_sided_p(draws):
    """Bootstrap two-sided p value for a contrast against zero."""
    draws = draws[np.isfinite(draws)]
    return float(2 * min((draws <= 0).mean(), (draws >= 0).mean()))


# ------------------------------------------------------------------------------------------------ A
def check_published_t(d):
    """Pooled-variance t statistics recomputed from the digitized cells, against the published ones."""
    rows = []
    for ri, g, t_pub, pct_pub in [(7, 1, 6.5, 10), (35, 11, 8.9, 59), (70, 21, 8.6, 111), (350, 21, 3.9, 77)]:
        a = d[(d.ri_days == ri) & (d.gap_days == g)].iloc[0]
        m = d[(d.ri_days == ri) & (d.gap_days == 0)].iloc[0]
        sp = np.sqrt(((a.n - 1) * a.recall_sem ** 2 * a.n + (m.n - 1) * m.recall_sem ** 2 * m.n) / (a.n + m.n - 2))
        rows.append(dict(ri=ri, best_gap=g, t_digitized=(a.recall - m.recall) / (sp * np.sqrt(1 / a.n + 1 / m.n)),
                         t_published=t_pub, pct_digitized=100 * (a.recall / m.recall - 1), pct_published=pct_pub))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ B
def vertical_table(d, col):
    M = d[d.gap_days == 0].set_index("ri_days")
    rows = []
    for _, r in d[d.gap_days > 0].iterrows():
        m = M.loc[r.ri_days]
        v = rs.vertical(r[col], r[col + "_sem"], m[col], m[col + "_sem"])
        rows.append(dict(ri=int(r.ri_days), gap=int(r.gap_days), p_spaced=r[col], p_massed=m[col],
                         **{k: float(v[k]) for k in v}))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ C
def bootstrap_cells(d, col, rng, size=NBOOT):
    """Draws of every cell mean; returns dict (ri, gap) -> array of draws."""
    draws = rs.draw_cells(d[col].values, d[col + "_sem"].values, rng, size)
    return {(int(r), int(g)): draws[:, i] for i, (r, g) in enumerate(zip(d.ri_days, d.gap_days))}


def scale_fns():
    return {
        "ratio": lambda ps, pm: np.log(ps / pm),
        "odds": lambda ps, pm: rs.logit(ps) - rs.logit(pm),
        "fail": lambda ps, pm: np.log((1 - pm) / (1 - ps)),
    }


def trend_contrasts(d, B):
    """Change in each vertical measure between retention intervals at the four common gaps."""
    obs = {(int(r), int(g)): v for r, g, v in zip(d.ri_days, d.gap_days, d.recall)}
    rows = []
    for name, fn in scale_fns().items():
        for (t1, t2) in [(7, 70), (70, 350)]:
            per_gap_obs, per_gap_draw = [], []
            for g in COMMON_GAPS:
                o = fn(obs[(t2, g)], obs[(t2, 0)]) - fn(obs[(t1, g)], obs[(t1, 0)])
                dr = fn(B[(t2, g)], B[(t2, 0)]) - fn(B[(t1, g)], B[(t1, 0)])
                per_gap_obs.append(o)
                per_gap_draw.append(dr)
                lo, hi = pct(dr, [2.5, 97.5])
                rows.append(dict(scale=name, span=f"{t1}-{t2}", gap=g, change=float(o), lo=lo, hi=hi,
                                 p=two_sided_p(dr)))
            dr = np.mean(per_gap_draw, axis=0)
            lo, hi = pct(dr, [2.5, 97.5])
            rows.append(dict(scale=name, span=f"{t1}-{t2}", gap="mean", change=float(np.mean(per_gap_obs)),
                             lo=lo, hi=hi, p=two_sided_p(dr)))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ E
def state_trace(d, rng):
    """Is recognition a monotone function of recall across the 26 cells?"""
    x, y = d.recall.values, d.recog.values
    rho = spearmanr(x, y).correlation
    iso = IsotonicRegression(increasing=True).fit(x, y)
    fit = iso.predict(x)
    resid = y - fit
    z = resid / np.sqrt(d.recog_sem.values ** 2 + rs.DIGITIZING_SD ** 2)
    # noise ceiling: Spearman rho expected if recognition were an exact monotone function of true recall
    sims = []
    for _ in range(2000):
        xs = np.clip(rng.normal(x, d.recall_sem.values), 0.004, 0.996)
        ys = np.clip(rng.normal(fit, d.recog_sem.values), 0.004, 0.999)
        sims.append(spearmanr(xs, ys).correlation)
    out = dict(spearman=float(rho), spearman_expected_if_monotone=pct(sims, [2.5, 50, 97.5]),
               rms_resid=float(np.sqrt((resid ** 2).mean())), max_abs_z=float(np.abs(z).max()),
               chi2=float((z ** 2).sum()), n_cells=int(len(x)))
    tab = d[["ri_days", "gap_days", "recall", "recog"]].copy()
    tab["recog_fit"] = fit
    tab["z"] = z
    return out, tab


# ------------------------------------------------------------------------------------------------ F
def kappa_table(d, col, rng, scale="logit", size=NBOOT):
    M = d[d.gap_days == 0].sort_values("ri_days")
    tm, pm, sm = M.ri_days.values.astype(float), M[col].values, M[col + "_sem"].values
    S = d[d.gap_days > 0].reset_index(drop=True)
    k_obs, ex = rs.kappa(S.ri_days.values, S[col].values, tm, pm, scale)
    pm_draw = rs.draw_cells(pm, sm, rng, size)
    ps_draw = rs.draw_cells(S[col].values, S[col + "_sem"].values, rng, size)
    kd = np.empty((size, len(S)))
    for b in range(size):
        pmb = np.minimum.accumulate(pm_draw[b])  # keep each drawn massed curve non-increasing
        kd[b] = rs.kappa(S.ri_days.values, ps_draw[b], tm, pmb, scale)[0]
    lo, hi = np.nanpercentile(kd, [2.5, 97.5], axis=0)
    tab = pd.DataFrame(dict(ri=S.ri_days.astype(int), gap=S.gap_days.astype(int), ratio_gap_ri=S.gap_days / S.ri_days,
                            p_spaced=S[col], kappa=k_obs, lo=lo, hi=hi, extrapolated=ex))
    return tab, kd, S


def kappa_pooled(tab, kd, mask, label):
    """Geometric-mean multiplier over a set of cells, with a bootstrap interval."""
    idx = np.where(mask)[0]
    lk = np.log(kd[:, idx]).mean(axis=1)
    return dict(label=label, n_cells=int(len(idx)), kappa=float(np.exp(np.log(tab.kappa.values[idx]).mean())),
                ci=[float(np.exp(v)) for v in np.nanpercentile(lk, [2.5, 97.5])])


# ------------------------------------------------------------------------------------------------ G
def other_studies(rng, size=NBOOT):
    o = rs.load_other()
    rows = []
    fns = scale_fns()
    for study, base in [("KT2014", "massed"), ("RT2006", "massed"), ("R2015", "blocked"), ("B1993", "14 d interval"),
                        ("E2020", "massed")]:
        if study == "E2020":  # added later; its own stream leaves the draws of everything else unchanged
            rng = np.random.default_rng(SEED + 1)
        s = o[o.study == study]
        m = s[s.condition == base].sort_values("ri_days")
        tm, pm, sm = m.ri_days.values.astype(float), m["mean"].values, m["sem"].values
        pm_draw = rs.draw_cells(pm, sm, rng, size)
        for cond in [c for c in s.condition.unique() if c != base]:
            c = s[s.condition == cond].sort_values("ri_days")
            ps_draw = rs.draw_cells(c["mean"].values, c["sem"].values, rng, size)
            k_obs, ex = rs.kappa(c.ri_days.values, c["mean"].values, tm, pm)
            kd = np.empty((size, len(c)))
            for b in range(size):
                kd[b] = rs.kappa(c.ri_days.values, ps_draw[b], tm, np.minimum.accumulate(pm_draw[b]))[0]
            for i, (_, r) in enumerate(c.iterrows()):
                j = list(tm).index(r.ri_days)
                row = dict(study=study, baseline=base, condition=cond, spacing_days=r.spacing_days, ri=int(r.ri_days),
                           p_spaced=r["mean"], p_base=pm[j])
                for name, fn in fns.items():
                    row["l_" + name] = float(fn(r["mean"], pm[j]))
                    dr = fn(ps_draw[:, i], pm_draw[:, j])
                    row["lo_" + name], row["hi_" + name] = pct(dr, [2.5, 97.5])
                row["kappa"] = float(k_obs[i])
                row["k_lo"], row["k_hi"] = pct(kd[:, i], [2.5, 97.5])
                row["extrapolated"] = bool(ex[i])
                rows.append(row)
    return pd.DataFrame(rows)


def crossover_check(size=NBOOT):
    """Permutation-task studies: advantage at the short and the long delay, their difference, and how often
    both signs of a crossover (massed ahead early, spaced ahead late) appear in the bootstrap."""
    rng = np.random.default_rng(SEED + 2)
    o, rows = rs.load_other(), []
    for study, cond in [("RT2006", "spaced 7 d"), ("E2020", "lag 1 d"), ("E2020", "lag 11 d")]:
        s = o[o.study == study]
        m = s[s.condition == "massed"].sort_values("ri_days")
        c = s[s.condition == cond].sort_values("ri_days")
        pm, ps = (rs.draw_cells(x["mean"].values, x["sem"].values, rng, size) for x in (m, c))
        for name, fn in scale_fns().items():
            dr, ob = fn(ps, pm), fn(c["mean"].values, m["mean"].values)
            row = dict(study=study, condition=cond, scale=name)
            for lab, x, d in (("early", ob[0], dr[:, 0]), ("late", ob[1], dr[:, 1]),
                              ("change", ob[1] - ob[0], dr[:, 1] - dr[:, 0])):
                row[lab] = float(x)
                row[lab + "_lo"], row[lab + "_hi"] = pct(d, [2.5, 97.5])
            row["p_change"] = two_sided_p(dr[:, 1] - dr[:, 0])
            row["share_reversed_early"] = float((dr[:, 0] < 0).mean())
            rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ H
def F(u, b, lam, fl):
    return fl + (1 - fl) * (1 + b * u) ** (-lam)


def A_of(g, p, a):
    return p + (1 - p) * np.exp(-a * g)


def hump(g, dd):
    return 1 - ((np.log1p(g) - dd) / dd) ** 2


def E_model(t, g, b, lam, fl, c, dd, p, a):
    """Spacing lowers the decay exponent (factor exp(-c) at the best gap)."""
    return A_of(g, p, a) * F(t, b, lam * np.exp(-c * hump(g, dd)), fl)


def T_model(t, g, b, lam, fl, s, dd, p, a):
    """Spacing stretches the time scale (factor exp(s) at the best gap), whatever the delay."""
    return A_of(g, p, a) * F(t / np.exp(s * hump(g, dd)), b, lam, fl)


def R_model(t, g, b, lam, fl, kmax, rstar, p, a):
    """Spacing stretches the time scale by a factor that depends on gap / delay."""
    return rs.stretch_surface(t, g, b, lam, fl, kmax, rstar, p, a)


def cepeda_floor(t, g, b, p, a, c, dd, fl):
    return fl + (1 - fl) * rs.cepeda_surface(t, g, b, p, a, c, dd)


def fit_surface(fun, p0, lo, hi, t, g, y, se, nstart=200, seed=1):
    rng = np.random.default_rng(seed)
    best = None
    for i in range(nstart):
        s = np.array(p0, float) if i == 0 else np.array(p0) * np.exp(rng.normal(0, 0.5, len(p0)))
        s = np.clip(s, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
        try:
            r = least_squares(lambda q: (fun(t, g, *q) - y) / se, s, bounds=(lo, hi))
        except ValueError:
            continue
        if best is None or r.cost < best.cost:
            best = r
    return best


def surface_fits(d):
    t, g, y = d.ri_days.values.astype(float), d.gap_days.values.astype(float), d.recall.values
    se = np.sqrt(d.recall_sem.values ** 2 + rs.DIGITIZING_SD ** 2)
    n = len(y)
    specs = [
        ("Published surface (power law, shared scale)", rs.cepeda_surface, None, None, None, 0),
        ("Same form, refitted", rs.cepeda_surface, [.011, .76, .017, .092, 3.453], [1e-4, 0, 0, 0, 0], [5, 1, 2, 3, 8], 5),
        ("Same form plus common floor", cepeda_floor, [.011, .76, .017, .092, 3.453, .05], [1e-4, 0, 0, 0, 0, 0],
         [5, 1, 2, 3, 8, .1249], 6),
        ("Floor; spacing lowers exponent", E_model, [.02, 1.5, .05, .7, 3.0, .8, .01], [1e-5, .02, 0, 0, .2, 0, 0],
         [5, 60, .1249, 5, 8, 1, 2], 7),
        ("Floor; spacing stretches time (by gap)", T_model, [.02, 1.5, .05, 1.0, 3.0, .8, .01],
         [1e-5, .02, 0, 0, .2, 0, 0], [5, 60, .1249, 5, 8, 1, 2], 7),
        ("Floor; spacing stretches time (by gap/delay)", R_model, [.02, 1.5, .05, 3.0, .2, .8, .01],
         [1e-5, .02, 0, 1, .005, 0, 0], [5, 60, .1249, 10, 3, 1, 2], 7),
    ]
    rows, preds, params = [], {}, {}
    for name, fun, p0, lo, hi, k in specs:
        if k == 0:
            q = list(rs.CEPEDA_PUBLISHED.values())
        else:
            q = list(fit_surface(fun, p0, lo, hi, t, g, y, se).x)
        pr = fun(t, g, *q)
        chi2 = float((((pr - y) / se) ** 2).sum())
        sel = lambda ri, gap: float(pr[(t == ri) & (g == gap)][0])
        rows.append(dict(model=name, k=k, chi2=chi2, df=n - k,
                         aicc=chi2 + 2 * k + (2 * k * (k + 1) / (n - k - 1) if k else 0),
                         rms=float(np.sqrt(((pr - y) ** 2).mean())),
                         r2=float(1 - ((y - pr) ** 2).sum() / ((y - y.mean()) ** 2).sum()),
                         massed_350=sel(350, 0), gap21_350=sel(350, 21),
                         l_gap21_70=float(np.log(sel(70, 21) / sel(70, 0))),
                         l_gap21_350=float(np.log(sel(350, 21) / sel(350, 0)))))
        preds[name] = pr.tolist()
        params[name] = [float(v) for v in q]
    return pd.DataFrame(rows), preds, params


# ------------------------------------------------------------------------------------------------ I
def design_simulation(rng, nsim=4000):
    """Precision and bias of the retention-time multiplier for candidate designs.

    Truth: logit massed recall is a smooth (quadratic) function of ln(delay) fitted to the four observed
    massed cells; the spaced condition is that curve with time divided by kappa_true. Each cell mean has
    between-subject SD 0.37 * sqrt(p(1-p)), the typical value in the Cepeda et al. (2008) cells with
    visible error bars. The estimate is the geometric mean of kappa over spaced cells that fall inside
    the range of the massed cells.
    """
    d = rs.load_cepeda()
    M = d[d.gap_days == 0].sort_values("ri_days")
    coef = np.polyfit(np.log(M.ri_days.values.astype(float)), rs.logit(M.recall.values), 2)

    def massed(tq):
        return rs.expit(np.polyval(coef, np.log(tq)))

    rows = []
    for kappa_true in (1.0, 2.5):
        for K in (2, 3, 4, 6, 8):
            ts = np.exp(np.linspace(np.log(7), np.log(350), K))
            for n in (25, 50, 100, 200):
                pm, ps = massed(ts), massed(ts / kappa_true)
                sm, ss = 0.37 * np.sqrt(pm * (1 - pm) / n), 0.37 * np.sqrt(ps * (1 - ps) / n)
                est = np.full(nsim, np.nan)
                for i in range(nsim):
                    a = np.minimum.accumulate(np.clip(rng.normal(pm, sm), 0.004, 0.996))
                    b = np.clip(rng.normal(ps, ss), 0.004, 0.996)
                    k, ex = rs.kappa(ts, b, ts, a)
                    if (~ex).any():
                        est[i] = np.mean(np.log(k[~ex]))
                est = est[np.isfinite(est)]
                rows.append(dict(kappa_true=kappa_true, n_intervals=K, n_per_cell=n,
                                 kappa_median=float(np.exp(np.median(est))), se_log=float(est.std()),
                                 lo=float(np.exp(np.percentile(est, 2.5))), hi=float(np.exp(np.percentile(est, 97.5)))))
    return pd.DataFrame(rows), [float(c) for c in coef]


# ------------------------------------------------------------------------------------------------ main
def main():
    rng = np.random.default_rng(SEED)
    d = rs.load_cepeda()
    res = {}

    tchk = check_published_t(d)
    tchk.to_csv(OUT / "t_check.csv", index=False)
    res["t_check"] = tchk.round(2).to_dict("records")

    vt = vertical_table(d, "recall")
    vt.to_csv(OUT / "vertical_recall.csv", index=False)
    vtr = vertical_table(d, "recog")
    vtr.to_csv(OUT / "vertical_recognition.csv", index=False)

    B = bootstrap_cells(d, "recall", rng)
    tr = trend_contrasts(d, B)
    tr.to_csv(OUT / "trend_contrasts.csv", index=False)
    res["trend_mean"] = tr[tr.gap == "mean"].round(3).to_dict("records")

    # best tested gap at each interval, recall and recognition, on the ratio scale with its ceiling
    best = []
    for col, tab in (("recall", vt), ("recog", vtr)):
        for ri in RIS:
            s = tab[tab.ri == ri]
            r = s.loc[s.p_spaced.idxmax()]
            best.append(dict(measure=col, ri=ri, best_gap=int(r.gap), l_ratio=r.l_ratio, se=r.se_ratio,
                             ceiling=r.ceiling, share_of_ceiling=r.l_ratio / r.ceiling, l_odds=r.l_odds))
    best = pd.DataFrame(best)
    best.to_csv(OUT / "best_gap.csv", index=False)

    st, st_tab = state_trace(d, rng)
    st_tab.to_csv(OUT / "state_trace.csv", index=False)
    res["state_trace"] = st

    kt, kd, S = kappa_table(d, "recall", rng)
    kt["kappa_published_surface"] = rs.kappa_from_surface(kt.ri.values.astype(float), kt.gap.values.astype(float),
                                                          **rs.CEPEDA_PUBLISHED)
    kt_lin, _, _ = kappa_table(d, "recall", rng, scale="linear", size=2000)
    kt["kappa_linear_interp"] = kt_lin.kappa.values
    ktr, kdr, _ = kappa_table(d, "recog", rng)
    kt["kappa_recognition"] = ktr.kappa.values
    kt["recog_lo"], kt["recog_hi"] = ktr.lo.values, ktr.hi.values
    kt["recog_extrapolated"] = ktr.extrapolated.values
    kt.to_csv(OUT / "kappa_cepeda.csv", index=False)

    inside = ~kt.extrapolated.values
    r = kt.ratio_gap_ri.values
    pools = [
        kappa_pooled(kt, kd, inside & (r >= 0.05) & (r <= 0.5), "gap 5 to 50% of delay"),
        kappa_pooled(kt, kd, inside & (r < 0.05), "gap under 5% of delay"),
        kappa_pooled(kt, kd, inside & (r > 0.5), "gap over 50% of delay"),
    ]
    for ri in (35, 70, 350):
        s = kt[(kt.ri == ri)]
        i = s.kappa.idxmax()
        pools.append(dict(label=f"best gap at {ri} d (gap {int(kt.gap[i])} d)", n_cells=1, kappa=float(kt.kappa[i]),
                          ci=[float(kt.lo[i]), float(kt.hi[i])]))
    res["kappa_pooled"] = pools
    # agreement of the two tests on the multiplier, where both are inside the massed range
    both = inside & ~ktr.extrapolated.values
    res["kappa_recall_vs_recognition"] = dict(
        n_cells=int(both.sum()),
        spearman=float(spearmanr(kt.kappa[both], ktr.kappa[both]).correlation),
        geo_mean_ratio_recog_over_recall=float(np.exp(np.mean(np.log(ktr.kappa[both] / kt.kappa[both])))),
        ci=[float(np.exp(v)) for v in np.nanpercentile(
            (np.log(kdr[:, both]) - np.log(kd[:, both])).mean(axis=1), [2.5, 97.5])])

    oth = other_studies(rng)
    oth.to_csv(OUT / "other_studies_results.csv", index=False)

    crossover_check().to_csv(OUT / "crossover_check.csv", index=False)

    sf, preds, params = surface_fits(d)
    sf.to_csv(OUT / "surface_fits.csv", index=False)
    res["surface_params"] = params
    pd.DataFrame(dict(ri=d.ri_days, gap=d.gap_days, observed=d.recall, **preds)).to_csv(
        OUT / "surface_predictions.csv", index=False)

    sim, sim_coef = design_simulation(rng)
    sim.to_csv(OUT / "design_simulation.csv", index=False)
    res["simulation_massed_logit_quadratic"] = sim_coef

    (OUT / "results.json").write_text(json.dumps(res, indent=1))
    return dict(t_check=tchk, vertical=vt, vertical_recog=vtr, trend=tr, best=best, state=st, kappa=kt, pools=pools,
                other=oth, surfaces=sf, sim=sim, res=res)


if __name__ == "__main__":
    out = main()
    pd.set_option("display.width", 200)
    for k in ("t_check", "trend", "best", "kappa", "other", "surfaces", "sim"):
        print(f"\n== {k}\n", out[k].round(3).to_string(index=False))
    print("\n== state trace\n", out["state"])
    print("\n== pooled multipliers\n", json.dumps(out["pools"], indent=1))
    print("\n== recall vs recognition multiplier\n", out["res"]["kappa_recall_vs_recognition"])
