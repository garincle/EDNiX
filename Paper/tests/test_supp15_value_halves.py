"""Supp. Fig. 15 (Clément 2026-12-11): Fig. 4 measures on the profile values used (A) / not used (B) by the run
selection, against random partitions of the values. End to end on the synthetic run maps of test_fig4_maps, and a
unit check that a species signature placed only in B is found in B, not in A, and not in a random half."""
import os

import numpy as np
import pandas as pd
import pytest

from test_fig4_maps import SPECIES, _build


def _mask_half(c, rng):
    n = len(c["common"])
    inv = rng.random(n)
    c["invariance"] = inv
    c["region_mask"] = inv >= np.median(inv)
    return c


def test_paper_supp15(tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    from Paper.analysis import paper_stats as pst
    from Paper.analysis import paper_figures as pfg
    os.makedirs(tmp_path / "data")
    c = _mask_half(_build(str(tmp_path / "data"), monkeypatch), np.random.default_rng(0))
    monkeypatch.setattr(pst, "FIG4_DRAWS", 3)
    monkeypatch.setattr(pst, "FIG4_AMP_DRAWS", 10)
    monkeypatch.setattr(pst, "FIG4_HELDOUT_SPLITS", 3)
    monkeypatch.setattr(pst, "FIG4_HELDOUT_DRAWS", 10)
    monkeypatch.setattr(pst, "SUPP15_RANDOM_HALVES", 40)
    inp = pst.Inputs()
    inp._cache["fmri"] = c
    out = str(tmp_path / "Paper")
    res = pst.run(("supp15",), inp, paper_dir=out)
    figs = pfg.run(res, inp, paper_dir=out)
    assert figs.get("supp15")
    for ext in (".png", ".pdf", "_stats.xlsx", "_stats.txt", "_legend.txt"):
        assert os.path.isfile(os.path.join(out, "Supp_Fig_15", "Supp_Fig_15" + ext)), ext
    v = inp.value_halves()
    nA, nB = len(v["A"]["idx"]), len(v["B"]["idx"])
    assert nA + nB == len(c["common"]) and set(v["A"]["idx"]).isdisjoint(v["B"]["idx"])
    assert set(v["A"]["idx"]) == set(np.flatnonzero(c["region_mask"]))
    t = v["table"]
    assert set(t.half) == {"A", "B", "A - B"}
    k = t[(t.half == "A") & (t.pool == "all runs") & (t.measure == "K_raw")].iloc[0]
    assert 1 / 5040 - 1e-9 <= k.p_species <= 1 and 0 < k.p_vs_random_half <= 1
    assert v["null"]["A"]["gap_res"].shape == (40,)
    sheets = pd.read_excel(os.path.join(out, "Supp_Fig_15", "Supp_Fig_15_stats.xlsx"), sheet_name=None)
    assert {"summary", "values", "fingerprints", "A_residual_similarity_matrix",
            "B_residual_similarity_matrix"} <= set(sheets)
    leg = open(os.path.join(out, "Supp_Fig_15", "Supp_Fig_15_legend.txt")).read()
    assert leg.startswith("Supplementary Figure 15 |") and "by construction" in leg
    txt = open(os.path.join(out, "Supp_Fig_15", "Supp_Fig_15_stats.txt")).read()
    assert "== Supp. 15" in txt and "random partitions" in txt


def _fake_ctx(dev_A, dev_B, rng, n_val=30):
    """10 datasets of the 7 paper species; profile = shared pattern + species deviation (dev_A on the first half
    of the values, dev_B on the second) + dataset noise. The first half is 'used by the selection'."""
    from types import SimpleNamespace
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import stats as fs
    from Paper.analysis.fmri_fingerprints import phylo
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    sp_of_ds = np.array([s for _, s in SPECIES])
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    Dp, Cphy = phylo.phylo_matrices(sps)
    h = n_val // 2
    base = rng.normal(0, 1, n_val)
    dev = {s: np.r_[dev_A * rng.normal(0, 1, h), dev_B * rng.normal(0, 1, n_val - h)] for s in sps}
    P = {d: fs.z(base + dev[s] + rng.normal(0, 0.15, n_val)) for d, s in enumerate(sp_of_ds)}
    common = [f"reg{k // 2}|{'q80' if k % 2 == 0 else 'q20'}" for k in range(n_val)]
    inv = np.r_[np.linspace(1, 0.6, h), np.linspace(0.5, 0, n_val - h)]
    c = dict(common=common, region_mask=np.arange(n_val) < h, invariance=inv,
             species_of_label={l: s for l, s in SPECIES}, divergence=dict(fa.DIVERGENCE_TIME_MYA),
             cfg=dict(INVARIANCE_MODE="top_fraction", INVARIANCE_VALUE=0.5))
    ctx = SimpleNamespace(c=c, log=fa4.Log(), sp_of_ds=sp_of_ds, sps=sps, T=fs.Tests(Dp, Cphy),
                          labels=[l for l, _ in SPECIES], sets=np.arange(len(SPECIES)))
    return ctx, dict(P_all=P, P_sel=P)


def test_species_signature_found_where_it_is():
    from Paper.analysis.fig4_maps import analyses as fa4
    rng = np.random.default_rng(11)
    ctx, ph = _fake_ctx(0.05, 1.5, rng)
    v = fa4.value_halves(ctx, ph, n_random=200)
    t = v["table"].set_index(["half", "pool", "measure"])
    assert v["B"]["all"]["gap_res"] > v["A"]["all"]["gap_res"] + 0.3
    assert t.loc[("A - B", "all runs", "gap_res"), "p_vs_random_half"] < 0.05
    # a random half holds about half of the B values, so B alone is close to a random half: the informative
    # test is A - B against random partitions (above), and A against halves of its size
    assert t.loc[("A", "all runs", "gap_res"), "p_vs_random_half"] < 0.05
    # A, almost only the shared pattern: every species aligned with its LOSO common profile
    assert v["A"]["all"]["r_common"] > v["B"]["all"]["r_common"]


def test_no_difference_when_both_halves_alike():
    """Same species deviation on both halves: A - B is not distinguishable from a random partition."""
    from Paper.analysis.fig4_maps import analyses as fa4
    ctx, ph = _fake_ctx(1.0, 1.0, np.random.default_rng(4))
    v = fa4.value_halves(ctx, ph, n_random=200)
    t = v["table"].set_index(["half", "pool", "measure"])
    assert t.loc[("A - B", "all runs", "gap_res"), "p_vs_random_half"] > 0.05


def test_split_needs_both_halves():
    """Values without an invariance score belong to neither half; fewer than 3 values in a half is an error."""
    from Paper.analysis.fig4_maps import analyses as fa4
    c = dict(common=list("abcdefg"), region_mask=np.ones(7, bool), invariance=np.linspace(1, 0, 7))
    with pytest.raises(RuntimeError):                       # INVARIANCE_VALUE = 1: no B
        fa4.selection_value_split(c)
    c["region_mask"] = np.array([1, 1, 1, 0, 0, 0, 0], bool)
    c["invariance"][6] = np.nan
    A, B, _ = fa4.selection_value_split(c)
    assert list(A) == [0, 1, 2] and list(B) == [3, 4, 5]
    c["invariance"][5] = np.nan
    with pytest.raises(RuntimeError):
        fa4.selection_value_split(c)
