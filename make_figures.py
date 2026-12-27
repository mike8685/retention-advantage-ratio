"""Figures for the manuscript, drawn from results/*.csv (run run_analysis.py first).

    python make_figures.py        # writes figures/figure1.png ... figure5.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import retention_scales as rs

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
COL, PAGE = 3.28, 6.72  # figure sizes that save at the manuscript column (3.4 in) and page (7.0 in) widths

GAPS = [1, 7, 21, 105]
GAP_COLOR = {1: "#3b0f70", 7: "#8c2981", 21: "#de4968", 105: "#c8741a"}
GAP_MARK = {1: "o", 7: "s", 21: "^", 105: "D"}
RI_COLOR = {7: "#0b3c5d", 35: "#328cc1", 70: "#d9822b", 350: "#7a1f1f"}
RI_MARK = {7: "o", 35: "s", 70: "^", 350: "D"}
GREY = "#6B6B6B"


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight", "figure.dpi": 150,
        "lines.linewidth": 1.3, "lines.markersize": 4.5, "errorbar.capsize": 0,
    })


def ri_axis(ax, label=True):
    ax.set_xscale("log")
    ax.set_xticks([7, 35, 70, 350])
    ax.set_xticklabels(["7", "35", "70", "350"])
    ax.minorticks_off()
    ax.set_xlim(5, 500)
    if label:
        ax.set_xlabel("Retention interval (days)")


def letter(ax, s):
    ax.text(-0.2, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def figure_scales():
    """Three vertical scales and the horizontal measure at the four gaps tested at every interval."""
    v = pd.read_csv(RES / "vertical_recall.csv")
    k = pd.read_csv(RES / "kappa_cepeda.csv")
    fig, axes = plt.subplots(1, 4, figsize=(PAGE, 2.35), layout="constrained")
    panels = [("l_ratio", "se_ratio", "Log success ratio"), ("l_odds", "se_odds", "Log odds ratio"),
              ("l_fail", "se_fail", "Log failure ratio")]
    for ax, (col, se, lab) in zip(axes[:3], panels):
        for j, g in enumerate(GAPS):
            s = v[v.gap == g].sort_values("ri")
            x = s.ri.values * (1 + 0.035 * (j - 1.5))
            ax.errorbar(x, s[col], yerr=1.96 * s[se], color=GAP_COLOR[g], marker=GAP_MARK[g], lw=1.2,
                        elinewidth=0.8, label=f"{g} d")
        ax.axhline(0, color=GREY, lw=0.6, zorder=0)
        ax.set_ylabel(lab)
        ri_axis(ax, label=False)
    ax = axes[3]
    for j, g in enumerate(GAPS):
        s = k[k.gap == g].sort_values("ri")
        x = s.ri.values * (1 + 0.035 * (j - 1.5))
        ax.plot(x, s.kappa, color=GAP_COLOR[g], lw=1.2, zorder=2)
        ax.errorbar(x, s.kappa, yerr=[s.kappa - s.lo, np.minimum(s.hi, 9) - s.kappa], fmt="none",
                    ecolor=GAP_COLOR[g], elinewidth=0.8, zorder=2)
        inside = ~s.extrapolated.values
        ax.plot(x[inside], s.kappa.values[inside], GAP_MARK[g], color=GAP_COLOR[g], zorder=3)
        ax.plot(x[~inside], s.kappa.values[~inside], GAP_MARK[g], mfc="white", mec=GAP_COLOR[g], zorder=3)
    ax.axhline(1, color=GREY, lw=0.6, zorder=0)
    ax.set_yscale("log")
    ax.set_yticks([0.5, 1, 2, 4, 8])
    ax.set_yticklabels(["0.5", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_ylim(0.4, 9.5)
    ax.set_ylabel("Time multiplier")
    ri_axis(ax, label=False)
    fig.supxlabel("Retention interval (days)", fontsize=9)
    for ax, s in zip(axes, "abcd"):
        letter(ax, s)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncols=4, title="Gap between study sessions", title_fontsize=8)
    return fig


def figure_ceiling():
    """The log success ratio at the best tested gap and the ceiling the massed baseline allows."""
    b = pd.read_csv(RES / "best_gap.csv")
    fig, ax = plt.subplots(figsize=(COL, 2.6), layout="constrained")
    for meas, col, mk, name in [("recall", "#1f4e79", "o", "recall"), ("recog", "#b3541e", "s", "recognition")]:
        s = b[b.measure == meas].sort_values("ri")
        ax.errorbar(s.ri, s.l_ratio, yerr=1.96 * s.se, color=col, marker=mk, elinewidth=0.8, label=name)
        ax.plot(s.ri, s.ceiling, color=col, ls=(0, (4, 2)), lw=1.0, label=f"{name} ceiling")
    ax.set_ylabel("Log success ratio, best gap")
    ri_axis(ax)
    ax.set_ylim(-0.05, 2.25)
    fig.legend(loc="outside lower center", ncols=2, columnspacing=1.2)
    return fig


def figure_statetrace():
    """State trace: recognition against recall for the 26 cells."""
    s = pd.read_csv(RES / "state_trace.csv")
    d = rs.load_cepeda()
    fig, ax = plt.subplots(figsize=(COL, 2.9), layout="constrained")
    o = s.sort_values("recall")
    ax.plot(o.recall, o.recog_fit, color=GREY, lw=1.0, zorder=1)
    for ri in (7, 35, 70, 350):
        m = d.ri_days == ri
        ax.errorbar(d.recall[m], d.recog[m], xerr=1.96 * d.recall_sem[m], yerr=1.96 * d.recog_sem[m], fmt=RI_MARK[ri],
                    color=RI_COLOR[ri], elinewidth=0.6, ms=4, label=f"{ri} d", zorder=2)
    ax.set_xlabel("Recall (proportion correct)")
    ax.set_ylabel("Recognition (proportion correct)")
    ax.set_xlim(0.05, 1.02)
    ax.set_ylim(0.36, 1.03)
    ax.legend(title="Retention interval", title_fontsize=8, loc="lower right")
    return fig


def figure_kappa():
    """Retention-time multiplier against gap/delay, and its agreement across the two tests."""
    k = pd.read_csv(RES / "kappa_cepeda.csv")
    par = pd.read_json(RES / "results.json", typ="series")["surface_params"]
    kmax, rstar = par["Floor; spacing stretches time (by gap/delay)"][3:5]
    fig, axes = plt.subplots(1, 2, figsize=(PAGE, 2.9), layout="constrained", width_ratios=[1.45, 1])
    ax = axes[0]
    r = np.logspace(-2.6, 1.25, 200)
    ax.plot(r, 1 + (kmax - 1) * (r / rstar) * np.exp(1 - r / rstar), color=GREY, lw=1.0, zorder=1)
    for ri in (7, 35, 70, 350):
        s = k[k.ri == ri]
        ins = ~s.extrapolated.values
        ax.errorbar(s.ratio_gap_ri, s.kappa, yerr=[s.kappa - s.lo, np.minimum(s.hi, 9) - s.kappa], fmt="none",
                    ecolor=RI_COLOR[ri], elinewidth=0.7, zorder=2)
        ax.plot(s.ratio_gap_ri[ins], s.kappa[ins], RI_MARK[ri], color=RI_COLOR[ri], label=f"{ri} d", zorder=3)
        ax.plot(s.ratio_gap_ri[~ins], s.kappa[~ins], RI_MARK[ri], mfc="white", mec=RI_COLOR[ri], zorder=3)
    ax.axhline(1, color=GREY, lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.01, 0.1, 1, 10])
    ax.set_xticklabels(["0.01", "0.1", "1", "10"])
    ax.set_yticks([0.5, 1, 2, 4, 8])
    ax.set_yticklabels(["0.5", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_ylim(0.4, 9.5)
    ax.set_xlim(0.002, 22)
    ax.set_xlabel("Gap / retention interval")
    ax.set_ylabel("Retention-time multiplier (recall)")
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, title="Retention interval", title_fontsize=8, loc="outside lower center", ncols=4)
    ax = axes[1]
    both = ~k.extrapolated.values & ~k.recog_extrapolated.values
    ax.plot([0.45, 9], [0.45, 9], color=GREY, lw=0.8, zorder=0)
    for ri in (7, 35, 70, 350):
        s = k[both & (k.ri == ri)]
        ax.errorbar(s.kappa, s.kappa_recognition, xerr=[s.kappa - s.lo, np.minimum(s.hi, 9) - s.kappa],
                    yerr=[s.kappa_recognition - s.recog_lo, np.minimum(s.recog_hi, 9) - s.kappa_recognition],
                    fmt=RI_MARK[ri], color=RI_COLOR[ri], elinewidth=0.6, zorder=2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    for a in (ax.xaxis, ax.yaxis):
        a.set_ticks([0.5, 1, 2, 4, 8])
        a.set_ticklabels(["0.5", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_xlim(0.4, 9.5)
    ax.set_ylim(0.4, 9.5)
    ax.set_xlabel("Multiplier from recall")
    ax.set_ylabel("Multiplier from recognition")
    letter(axes[0], "a")
    letter(axes[1], "b")
    return fig


def figure_surfaces():
    """Observed recall against two fitted surfaces, for massed practice and the 21-day gap."""
    p = pd.read_csv(RES / "surface_predictions.csv")
    d = rs.load_cepeda()
    pub, flo = "Published surface (power law, shared scale)", "Floor; spacing lowers exponent"
    fig, ax = plt.subplots(figsize=(COL, 2.8), layout="constrained")
    for g, col, mk, name in [(0, "#1f4e79", "o", "massed"), (21, "#b3541e", "^", "21-day gap")]:
        s = p[p.gap == g].sort_values("ri")
        o = d[d.gap_days == g].sort_values("ri_days")
        ax.plot(s.ri, s[pub], color=col, ls=(0, (4, 2)), lw=1.0)
        ax.plot(s.ri, s[flo], color=col, ls="-", lw=1.0)
        ax.errorbar(o.ri_days, o.recall, yerr=1.96 * o.recall_sem, fmt=mk, color=col, elinewidth=0.8, zorder=3)
        ax.annotate(name, (350, o.recall.values[-1]), xytext=(6, 0), textcoords="offset points", color=col,
                    va="center", fontsize=8)
    ax.plot([], [], color=GREY, ls=(0, (4, 2)), lw=1.0, label="published surface")
    ax.plot([], [], color=GREY, ls="-", lw=1.0, label="with common floor")
    ax.plot([], [], "o", color=GREY, label="observed (95% CI)")
    ax.set_yscale("log")
    ax.set_yticks([0.03, 0.1, 0.3, 1])
    ax.set_yticklabels(["0.03", "0.1", "0.3", "1"])
    ax.minorticks_off()
    ax.set_ylim(0.028, 1.15)
    ax.set_ylabel("Recall (proportion correct)")
    ri_axis(ax)
    ax.set_xlim(5, 1500)
    fig.legend(loc="outside lower center", ncols=2, columnspacing=1.0, handlelength=1.8)
    return fig


# file name -> (function, target figure width in inches); numbered in order of appearance in the manuscript
FIGURES = {"figure1": (figure_scales, PAGE), "figure2": (figure_ceiling, COL), "figure3": (figure_surfaces, COL),
           "figure4": (figure_statetrace, COL), "figure5": (figure_kappa, PAGE)}


def main():
    style()
    FIG.mkdir(exist_ok=True)
    for name, (fn, _) in FIGURES.items():
        fig = fn()
        fig.savefig(FIG / f"{name}.png")
        plt.close(fig)
        print("wrote", FIG / f"{name}.png")


if __name__ == "__main__":
    main()
