"""LaTeX tables and number macros for the manuscript, written from results/*.csv.

    python make_tables.py        # writes tables/*.tex and tables/numbers.tex

Every number quoted in the manuscript is a macro defined here, so text and analysis cannot drift apart.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import retention_scales as rs

HERE = Path(__file__).resolve().parent
RES, TAB = HERE / "results", HERE / "tables"
TAB.mkdir(exist_ok=True)


def f2(x):
    s = f"{x:.2f}"
    return "0.00" if s == "-0.00" else s


def f1(x):
    return f"{x:.1f}"


def sgn(x):
    return ("$-$" if x < 0 else "") + f2(abs(x))


def ci(lo, hi, f=f2, cap=None):
    hi_s = f"$>${cap:g}" if cap and hi > cap else f(hi)
    return f"{f(lo)} to {hi_s}"


def join(vals, f=f2):
    v = [f(x) for x in vals]
    return ", ".join(v[:-1]) + " and " + v[-1]


def write(name, lines):
    (TAB / name).write_text("\n".join(lines) + "\n")


def main():
    d = rs.load_cepeda()
    v = pd.read_csv(RES / "vertical_recall.csv")
    k = pd.read_csv(RES / "kappa_cepeda.csv")
    tr = pd.read_csv(RES / "trend_contrasts.csv")
    best = pd.read_csv(RES / "best_gap.csv")
    oth = pd.read_csv(RES / "other_studies_results.csv")
    sf = pd.read_csv(RES / "surface_fits.csv")
    sim = pd.read_csv(RES / "design_simulation.csv")
    tchk = pd.read_csv(RES / "t_check.csv")
    res = json.loads((RES / "results.json").read_text())
    M = {}

    # ---------------------------------------------------------------- Table: four common gaps, all measures
    rows = []
    for g in (1, 7, 21, 105):
        for i, ri in enumerate((7, 35, 70, 350)):
            a = v[(v.gap == g) & (v.ri == ri)].iloc[0]
            b = k[(k.gap == g) & (k.ri == ri)].iloc[0]
            kap = f"{f1(b.kappa)} ({ci(b.lo, b.hi, f1)})" + ("\\textsuperscript{a}" if b.extrapolated else "")
            rows.append(f"{g if i == 0 else ''} & {ri} & {f2(a.p_massed)} & {f2(a.p_spaced)} & {sgn(a.l_ratio)} & "
                        f"{sgn(a.l_odds)} & {sgn(a.l_fail)} & {kap} \\\\")
        if g != 105:
            rows.append("\\addlinespace")
    write("tab_scales.tex", rows)

    # ---------------------------------------------------------------- Table: trend contrasts
    names = {"ratio": "Success ratio, $\\ell$", "odds": "Odds ratio, $\\ell_{\\mathrm{o}}$", "fail": "Failure ratio, $\\ell_{\\mathrm{f}}$"}
    rows = []
    for sc in ("ratio", "odds", "fail"):
        cells = []
        for span in ("7-70", "70-350"):
            r = tr[(tr.scale == sc) & (tr.span == span) & (tr.gap == "mean")].iloc[0]
            cells.append(f"{sgn(r.change)} ({sgn(r.lo)} to {sgn(r.hi)})")
            M[f"tr{sc.capitalize()}{'Early' if span == '7-70' else 'Late'}"] = f"{sgn(r.change)} (95\\% CI {sgn(r.lo)} to {sgn(r.hi)})"
        rows.append(f"{names[sc]} & {cells[0]} & {cells[1]} \\\\")
    write("tab_trend.tex", rows)
    r = tr[(tr.scale == "ratio") & (tr.span == "70-350") & (tr.gap == "mean")].iloc[0]
    M["trRatioLateP"] = f"{r.p:.3f}".lstrip("0")
    for gname, g in (("One", "1"), ("Long", "105")):
        r = tr[(tr.scale == "odds") & (tr.span == "7-70") & (tr.gap == g)].iloc[0]
        M[f"trOddsEarlyGap{gname}"] = f"{sgn(r.change)} ({sgn(r.lo)} to {sgn(r.hi)})"
    late = tr[(tr.span == "70-350") & (tr.gap != "mean")]
    M["nLateNegative"] = str(int((late.change < 0).sum()))
    M["nLateTotal"] = str(len(late))

    # ---------------------------------------------------------------- one-day gap in prose
    one = v[v.gap == 1].sort_values("ri")
    M["gapOneRatio"] = join(one.l_ratio)
    M["gapOneOdds"] = join(one.l_odds)
    M["gapOneFail"] = join(one.l_fail)
    M["gapOneKappa"] = join(k[k.gap == 1].sort_values("ri").kappa, f1)
    M["gapTwentyOneKappa"] = join(k[k.gap == 21].sort_values("ri").kappa, f1)

    # ---------------------------------------------------------------- best gap, recall and recognition
    for meas, nm in (("recall", "Recall"), ("recog", "Recog")):
        s = best[best.measure == meas].sort_values("ri")
        M[f"best{nm}Ratio"] = join(s.l_ratio)
        M[f"best{nm}Ceiling"] = join(s.ceiling)
        M[f"best{nm}Share"] = join(100 * s.share_of_ceiling, lambda x: f"{x:.0f}")
        M[f"best{nm}Odds"] = join(s.l_odds)

    # ---------------------------------------------------------------- digitization check
    M["tDigitized"] = join(tchk.t_digitized, f1)
    M["tPublished"] = join(tchk.t_published, f1)
    M["pctDigitized"] = join(tchk.pct_digitized, lambda x: f"{x:.0f}")
    M["pctPublished"] = join(tchk.pct_published, lambda x: f"{x:.0f}")
    M["nBarRecall"] = str(int((pd.read_csv(rs.DATA / "cepeda2008_fig3.csv", comment="#").recall_sem_src == "bar").sum()))
    M["nBarRecog"] = str(int((pd.read_csv(rs.DATA / "cepeda2008_fig3.csv", comment="#").recog_sem_src == "bar").sum()))

    # ---------------------------------------------------------------- state trace
    st = res["state_trace"]
    M["stRho"] = f"{st['spearman']:.3f}".lstrip("0")
    M["stRhoLo"] = f"{st['spearman_expected_if_monotone'][0]:.3f}".lstrip("0")
    M["stRhoHi"] = f"{st['spearman_expected_if_monotone'][2]:.3f}".lstrip("0")
    M["stRms"] = f"{st['rms_resid']:.3f}"

    # ---------------------------------------------------------------- multipliers
    for p, nm in zip(res["kappa_pooled"], ("Mid", "Short", "Long", "BestA", "BestB", "BestC")):
        M[f"k{nm}"] = f"{f1(p['kappa'])} (95\\% CI {ci(*p['ci'], f1)})"
        M[f"k{nm}N"] = str(p["n_cells"])
        M[f"k{nm}Point"] = f1(p["kappa"])
    inside = ~k.extrapolated.values
    r = k.ratio_gap_ri.values
    mid = inside & (r >= 0.05) & (r <= 0.5)
    M["kMidLinear"] = f1(np.exp(np.log(k.kappa_linear_interp[mid]).mean()))
    M["kMidLinearDiff"] = f2(abs(np.exp(np.log(k.kappa_linear_interp[mid]).mean()) - np.exp(np.log(k.kappa[mid]).mean())))
    M["kMidRecog"] = f1(np.exp(np.log(k.kappa_recognition[mid & ~k.recog_extrapolated.values]).mean()))
    M["nExtrap"] = str(int((~inside).sum()))
    M["nInside"] = str(int(inside.sum()))
    kr = res["kappa_recall_vs_recognition"]
    M["krN"] = str(kr["n_cells"])
    M["krRho"] = f2(kr["spearman"])
    M["krRatio"] = f"{f2(kr['geo_mean_ratio_recog_over_recall'])} (95\\% CI {ci(*kr['ci'])})"
    for g, nm in ((21, "A"), (35, "B")):
        b = k[(k.ri == 350) & (k.gap == g)].iloc[0]
        M[f"kRecogLate{nm}"] = f"{f1(b.kappa_recognition)} ({ci(b.recog_lo, b.recog_hi, f1)})"
        M[f"kRecallLate{nm}"] = f"{f1(b.kappa)} ({ci(b.lo, b.hi, f1)})"
    sel = lambda ri, g, col: k[(k.ri == ri) & (k.gap == g)].iloc[0][col]
    M["kSurfEarly"] = f"{f1(sel(35, 7, 'kappa_published_surface'))} and {f1(sel(35, 11, 'kappa_published_surface'))}"
    M["kObsEarly"] = f"{f1(sel(35, 7, 'kappa'))} and {f1(sel(35, 11, 'kappa'))}"
    M["kSurfLate"] = f"{f1(sel(350, 7, 'kappa_published_surface'))} and {f1(sel(350, 105, 'kappa_published_surface'))}"
    M["kObsLate"] = f"{f1(sel(350, 7, 'kappa'))} and {f1(sel(350, 105, 'kappa'))}"

    # ---------------------------------------------------------------- Table: other studies
    label = {"KT2014": "K\\\"upper-Tetzel et al.\\ (2014)", "RT2006": "Rohrer \\& Taylor (2006)",
             "B1993": "Bahrick et al.\\ (1993)\\textsuperscript{b}", "R2015": "Rohrer et al.\\ (2015)\\textsuperscript{c}",
             "E2020": "Ebersbach \\& Barzagar Nazari (2020)"}
    cond = {"lag 1 d": "1-d lag", "lag 10 d": "10-d lag", "lag 11 d": "11-d lag", "spaced 7 d": "7-d gap", "28 d interval": "28 vs.\\ 14 d",
            "56 d interval": "56 vs.\\ 14 d", "interleaved": "interleaved"}
    rows = []
    for study in ("KT2014", "RT2006", "E2020", "B1993", "R2015"):
        s = oth[oth.study == study]
        first = True
        for _, r_ in s.iterrows():
            if r_.extrapolated:
                kap = "above baseline\\textsuperscript{a}"
            else:
                kap = f"{f1(r_.kappa)} ({ci(r_.k_lo, r_.k_hi, f1, cap=20)})"
            ri = f"{int(r_.ri)} d" if r_.ri < 365 else f"{int(round(r_.ri / 365))} yr"
            rows.append(f"{label[study] if first else ''} & {cond[r_.condition]} & {ri} & {f2(r_.p_base)} & {f2(r_.p_spaced)} & "
                        f"{sgn(r_.l_ratio)} & {sgn(r_.l_odds)} & {sgn(r_.l_fail)} & {kap} \\\\")
            first = False
        if study != "R2015":
            rows.append("\\addlinespace")
    write("tab_other.tex", rows)
    g = lambda study, c, ri: oth[(oth.study == study) & (oth.condition == c) & (oth.ri == ri)].iloc[0]
    for nm, (study, c, ri) in dict(KTa=("KT2014", "lag 1 d", 35), KTb=("KT2014", "lag 10 d", 35),
                                   RTlate=("RT2006", "spaced 7 d", 28), RTearly=("RT2006", "spaced 7 d", 7),
                                   Bfive=("B1993", "56 d interval", 1825),
                                   Ea=("E2020", "lag 1 d", 35), Eb=("E2020", "lag 11 d", 35)).items():
        r_ = g(study, c, ri)
        M[f"o{nm}"] = f"{f1(r_.kappa)} ({ci(r_.k_lo, r_.k_hi, f1, cap=20)})"
    b28 = oth[(oth.study == "B1993") & (oth.condition == "28 d interval") & ~oth.extrapolated]
    M["oBmid"] = f"{f1(b28.kappa.min())} to {f1(b28.kappa.max())}"
    rt = oth[oth.study == "RT2006"].sort_values("ri")
    M["rtRatio"] = f"{sgn(rt.l_ratio.values[0])} and {sgn(rt.l_ratio.values[1])}"
    M["rtOdds"] = f"{sgn(rt.l_odds.values[0])} and {sgn(rt.l_odds.values[1])}"
    cx = pd.read_csv(RES / "crossover_check.csv").set_index(["study", "condition", "scale"])
    for nm, key in (("rtEarlyOdds", ("RT2006", "spaced 7 d", "odds")), ("ebEarlyOdds", ("E2020", "lag 11 d", "odds"))):
        r_ = cx.loc[key]
        M[nm] = f"{sgn(r_.early)} (95\\% CI {sgn(r_.early_lo)} to {sgn(r_.early_hi)})"
    r_ = cx.loc[("E2020", "lag 11 d", "odds")]
    M["ebChangeOdds"] = f"{sgn(r_.change)} (95\\% CI {sgn(r_.change_lo)} to {sgn(r_.change_hi)})"
    M["rtFail"] = f"{sgn(rt.l_fail.values[0])} and {sgn(rt.l_fail.values[1])}"

    # ---------------------------------------------------------------- Table: surfaces
    short = ["Published surface", "Same form, refitted", "Same form plus floor", "Floor; lower exponent",
             "Floor; time stretched by gap", "Floor; time stretched by gap/delay"]
    rows = []
    for nm_, (_, r_) in zip(short, sf.iterrows()):
        rows.append(f"{nm_} & {int(r_.k)} & {r_.chi2:.0f} & {r_.rms:.3f} & {r_.massed_350:.3f} & "
                    f"{sgn(r_.l_gap21_70)} & {sgn(r_.l_gap21_350)} \\\\")
    obs = lambda ri, gap: float(d[(d.ri_days == ri) & (d.gap_days == gap)].recall.iloc[0])
    rows.append("\\midrule")
    rows.append(f"Observed & & & & {obs(350, 0):.3f} & {sgn(np.log(obs(70, 21) / obs(70, 0)))} & "
                f"{sgn(np.log(obs(350, 21) / obs(350, 0)))} \\\\")
    write("tab_surfaces.tex", rows)
    t_, g_ = d.ri_days.values.astype(float), d.gap_days.values.astype(float)
    pr_pub = rs.cepeda_surface(t_, g_, **rs.CEPEDA_PUBLISHED)
    M["pubCorrSq"] = f2(np.corrcoef(pr_pub, d.recall.values)[0, 1] ** 2)
    M["pubVarExpl"] = f2(sf.r2[0])
    M["chiPublished"] = f"{sf.chi2[0]:.0f}"
    M["chiRefit"] = f"{sf.chi2[1]:.0f}"
    M["chiFloorLo"] = f"{sf.chi2[3:].min():.0f}"
    M["chiFloorHi"] = f"{sf.chi2[3:].max():.0f}"
    M["massedLatePublished"] = f"{sf.massed_350[0]:.3f}"
    M["massedLateRefit"] = f"{sf.massed_350[1]:.3f}"
    M["massedLateObs"] = f"{obs(350, 0):.3f}"
    from scipy.optimize import minimize_scalar
    pub = rs.CEPEDA_PUBLISHED
    best350 = -minimize_scalar(lambda g_: -rs.cepeda_surface(350.0, g_, **pub), bounds=(0, 500), method="bounded").fun
    M["surfRatioLate"] = f2(best350 / rs.cepeda_surface(350.0, 0.0, **pub))
    M["obsRatioLate"] = f2(obs(350, 21) / obs(350, 0))
    for g_, nm in ((7, "Seven"), (21, "TwentyOne")):
        s_ = k[k.gap == g_].sort_values("ri")
        M[f"kSurfGap{nm}"] = join(s_.kappa_published_surface.values[1:], f1)
        M[f"kObsGap{nm}"] = join(s_.kappa.values[1:], f1)
    floor_par = res["surface_params"]["Floor; spacing lowers exponent"]
    M["floorEst"] = f2(floor_par[2])
    rr = res["surface_params"]["Floor; spacing stretches time (by gap/delay)"]
    M["ruleKmax"], M["ruleRstar"] = f1(rr[3]), f2(rr[4])

    # ---------------------------------------------------------------- Table: design simulation
    rows = []
    s = sim[sim.kappa_true == 2.5]
    for K in sorted(s.n_intervals.unique()):
        cells = []
        for n in (25, 50, 100, 200):
            r_ = s[(s.n_intervals == K) & (s.n_per_cell == n)].iloc[0]
            cells.append(f"{f2(r_.kappa_median)} ({f2(r_.se_log)})")
        rows.append(f"{K} & " + " & ".join(cells) + " \\\\")
    write("tab_sim.tex", rows)
    pick = lambda K, n, col, kt=2.5: float(sim[(sim.kappa_true == kt) & (sim.n_intervals == K) & (sim.n_per_cell == n)][col].iloc[0])
    M["simTwo"], M["simThree"], M["simFour"], M["simSix"] = (f1(pick(K, 100, "kappa_median")) for K in (2, 3, 4, 6))
    M["simBiasFour"] = f"{100 * (1 - pick(4, 100, 'kappa_median') / 2.5):.0f}"
    M["simSeFourFifty"] = f2(pick(4, 50, "se_log"))
    M["simCiFourFifty"] = f"{f1(pick(4, 50, 'lo'))} to {f1(pick(4, 50, 'hi'))}"
    M["simNullCi"] = f"{f2(pick(4, 50, 'lo', 1.0))} to {f2(pick(4, 50, 'hi', 1.0))}"

    # ---------------------------------------------------------------- Appendix table: the 26 cells
    raw = pd.read_csv(rs.DATA / "cepeda2008_fig3.csv", comment="#")
    rows = []
    for i, r_ in d.iterrows():
        src = raw.recall_sem_src[i][0]
        src2 = raw.recog_sem_src[i][0]
        rows.append(f"{int(r_.ri_days)} & {int(r_.gap_days)} & {int(r_.n)} & {r_.recall:.3f} & {r_.recall_sem:.3f}\\,{src} & "
                    f"{r_.recog:.3f} & {r_.recog_sem:.3f}\\,{src2} \\\\")
        if i < len(d) - 1 and d.ri_days[i + 1] != r_.ri_days:
            rows.append("\\addlinespace")
    write("tab_data.tex", rows)

    lines = ["% Generated by make_tables.py. Do not edit."]
    for name, val in M.items():
        assert name.isalpha(), name
        lines.append(f"\\newcommand{{\\{name}}}{{{val}}}")
    write("numbers.tex", lines)
    print(f"wrote {len(M)} macros and 6 tables to {TAB}")
    return M


if __name__ == "__main__":
    for kname, val in main().items():
        print(f"{kname:22s} {val}")
