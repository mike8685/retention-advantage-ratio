"""Checks on the measures, the digitized data and the manuscript numbers.

    python test_analysis.py        # or: pytest test_analysis.py

The first group needs only retention_scales.py and the data files. The second group reads results/ and
tables/, so run run_analysis.py and make_tables.py first.
"""
import json
import re
from pathlib import Path

import numpy as np

import retention_scales as rs

HERE = Path(__file__).resolve().parent


# ----------------------------------------------------------------------------- measures
def test_identity_odds_is_ratio_plus_failure():
    rng = np.random.default_rng(1)
    ps, pm = rng.uniform(0.02, 0.98, 500), rng.uniform(0.02, 0.98, 500)
    v = rs.vertical(ps, 0.02, pm, 0.02)
    assert np.allclose(v["l_odds"], v["l_ratio"] + v["l_fail"], atol=1e-12)


def test_ratio_never_exceeds_its_ceiling():
    rng = np.random.default_rng(2)
    ps, pm = rng.uniform(0.02, 0.98, 500), rng.uniform(0.02, 0.98, 500)
    v = rs.vertical(ps, 0.02, pm, 0.02)
    assert np.all(v["l_ratio"] <= v["ceiling"] + 1e-12)


def test_kappa_recovers_a_known_time_rescale():
    # massed curve linear in logit P against ln t, so the interpolation is exact
    t_m = np.array([7.0, 35.0, 70.0, 350.0])
    massed = lambda t: rs.expit(4.0 - 1.1 * np.log(t))
    for k0 in (1.0, 1.7, 3.0):
        t = np.array([35.0, 70.0, 350.0])
        k, extrap = rs.kappa(t, massed(t / k0), t_m, massed(t_m))
        assert np.allclose(k, k0, rtol=1e-9), (k0, k)
        assert not extrap.any()


def test_kappa_is_invariant_to_monotone_rescaling_of_performance():
    # with the massed curve known finely, any increasing transform of performance leaves kappa alone
    t_m = np.logspace(0, 3.2, 400)
    massed = lambda t: 0.12 + 0.85 * (1 + 0.05 * t) ** -0.9
    t = np.array([35.0, 70.0, 350.0])
    p_s = massed(t / np.array([3.0, 2.2, 1.4]))
    k_raw, _ = rs.kappa(t, p_s, t_m, massed(t_m), scale="linear")
    assert np.allclose(k_raw, [3.0, 2.2, 1.4], rtol=1e-3)
    for f in (lambda p: p ** 3, np.sqrt, lambda p: 0.2 + 0.5 * p, lambda p: p / (1 - p) / 20):
        k_f, _ = rs.kappa(t, f(p_s), t_m, f(massed(t_m)), scale="linear")
        assert np.allclose(k_f, k_raw, rtol=1e-3), (k_raw, k_f)
    # the vertical contrasts are not invariant: cubing triples the log ratio
    v = rs.vertical(p_s, 0.01, massed(t), 0.01)
    v3 = rs.vertical(p_s ** 3, 0.01, massed(t) ** 3, 0.01)
    assert np.allclose(v3["l_ratio"], 3 * v["l_ratio"])
    # exact when the spaced cell sits on a tested massed delay
    t4, p4 = np.array([7.0, 35.0, 70.0, 350.0]), np.array([0.887, 0.522, 0.295, 0.125])
    for f in (lambda p: p, lambda p: p ** 3):
        k_knot, _ = rs.kappa(np.array([350.0]), f(np.array([0.295])), t4, f(p4), scale="linear")
        assert np.allclose(k_knot, 5.0)


def test_extrapolation_is_flagged():
    t_m = np.array([7.0, 35.0, 70.0, 350.0])
    p_m = np.array([0.887, 0.522, 0.295, 0.125])
    _, extrap = rs.kappa(np.array([7.0, 35.0]), np.array([0.95, 0.70]), t_m, p_m)
    assert extrap.tolist() == [True, False]


def test_published_surface_values():
    par = rs.CEPEDA_PUBLISHED
    # massed recall at one year and the surface's one-year ratio at its own best gap
    assert abs(rs.cepeda_surface(350.0, 0.0, **par) - 0.036) < 0.001
    g = np.linspace(0, 105, 10501)
    ratio = rs.cepeda_surface(350.0, g, **par) / rs.cepeda_surface(350.0, 0.0, **par)
    assert abs(ratio.max() - 5.16) < 0.01
    # closed-form kappa agrees with inverting the massed surface numerically
    t, gap = 70.0, 21.0
    k = rs.kappa_from_surface(t, gap, **par)
    assert abs(rs.cepeda_surface(t / k, 0.0, **par) - rs.cepeda_surface(t, gap, **par)) < 1e-9


def test_shared_scale_power_law_ratio_cannot_fall():
    # the prediction of Equation 4 that the 70 to 350 day data contradict
    t = np.array([7.0, 35.0, 70.0, 350.0])
    for alpha in (0.001, 0.011, 0.1, 1.0):
        l = np.log(0.9 / 1.0) + (0.9 - 0.6) * np.log(1 + alpha * t)
        assert np.all(np.diff(l) > 0)


# ----------------------------------------------------------------------------- data
def test_cepeda_cells():
    d = rs.load_cepeda()
    assert len(d) == 26
    assert sorted(d.ri_days.unique()) == [7, 35, 70, 350]
    for ri in (7, 35, 70, 350):
        gaps = set(d[d.ri_days == ri].gap_days)
        assert {0, 1, 7, 21, 105} <= gaps
    assert d.n.sum() == 1354  # Cepeda et al. (2008), Table 1
    assert ((d.recall > 0) & (d.recall < 1) & (d.recog > 0) & (d.recog < 1)).all()
    assert (d.recall_sem > 0).all() and (d.recog_sem > 0).all()
    assert (d.recog >= d.recall).all()  # recognition followed recall on the same facts


def test_digitized_cells_reproduce_published_statistics():
    import run_analysis as ra

    chk = ra.check_published_t(rs.load_cepeda())
    assert (abs(chk.t_digitized - chk.t_published) < 0.3).all(), chk
    assert (abs(chk.pct_digitized - chk.pct_published) < 3).all(), chk


# ----------------------------------------------------------------------------- results and manuscript
def _results():
    return json.loads((HERE / "results" / "results.json").read_text())


def test_headline_results():
    r = _results()
    tr = {(x["scale"], x["span"]): x for x in r["trend_mean"]}
    # ratio scale rises early; every scale falls late
    assert tr[("ratio", "7-70")]["lo"] > 0
    assert tr[("odds", "7-70")]["lo"] < 0 < tr[("odds", "7-70")]["hi"]
    for scale in ("ratio", "odds", "fail"):
        assert tr[(scale, "70-350")]["hi"] < 0
    mid = r["kappa_pooled"][0]
    assert mid["label"].startswith("gap 5 to 50%")
    assert 2.0 < mid["kappa"] < 2.8 and mid["ci"][0] > 1.5
    assert r["state_trace"]["spearman"] > 0.97
    lo, hi = r["kappa_recall_vs_recognition"]["ci"]
    assert lo < 1 < hi  # recall and recognition multipliers agree


def test_every_macro_in_the_manuscript_is_defined():
    tex = (HERE / "main_rebuilt.tex").read_text()
    numbers = (HERE / "tables" / "numbers.tex").read_text()
    defined = set(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", numbers))
    assert len(defined) > 80
    local = set(re.findall(r"\\newcommand\{\\([A-Za-z]+)\}", tex))
    used = set(re.findall(r"\\((?:tr|gap|best|t[DP]|pct|n[A-Z]|st|k[A-Z]|kr|o[A-Z]|rt|chi|massed|surf|obs|floor|rule|sim|pub)"
                          r"[A-Za-z]*)\b", tex))
    latex = {"trim", "treelike", "obeylines", "stretch", "gap", "pubyear", "tabinput", "simeq", "sim", "surd",
             "chi", "kappa", "ker", "tracking", "tt", "omega", "oplus", "otimes", "over", "kern", "nu", "ne", "neq"}
    missing = {u for u in used if u not in defined and u not in local and u not in latex}
    assert not missing, missing


def test_figures_and_tables_exist():
    for i in range(1, 6):
        assert (HERE / "figures" / f"figure{i}.png").stat().st_size > 10_000
    for name in ("scales", "trend", "other", "surfaces", "sim", "data"):
        assert (HERE / "tables" / f"tab_{name}.tex").exists()


if __name__ == "__main__":
    tests = [(k, v) for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for name, fn in tests:
        fn()
        print("ok  ", name)
    print(f"{len(tests)} checks passed")
