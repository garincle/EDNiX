"""Paper/analysis/validation/run_degradation.py on synthetic residuals in the EDNiX folder layout (those of
test_run_half_selection.py)."""
import os

import numpy as np
import pandas as pd
import pytest

from Paper.analysis.validation import run_degradation as rd
from Paper.analysis.validation import run_half_selection as rh
from Paper.tests.test_run_half_selection import FWHM, _state


def test_degradations_have_the_requested_size():
    rng = np.random.default_rng(0)
    mask = np.zeros((10, 10, 10), bool)
    mask[1:9, 1:9, 1:9] = True
    seed = np.zeros_like(mask)
    seed[2:4, 2:4, 2:4] = True
    data = rng.normal(size=mask.shape + (400,)).astype(np.float32) * 3.0
    run = dict(data=data, brain=data[mask].T.astype(float), ts=data[seed].T.mean(1), mask=mask, seed=seed,
               affine=np.diag([2.0, 2, 2, 1]), n=400)
    c = rd.burst_course(400, rng)
    assert abs(c.mean()) < 1e-12 and c.var() == pytest.approx(1.0)
    f = rd.random_pattern(run, rng)
    assert (f[mask] ** 2).mean() == pytest.approx(1.0) and np.corrcoef(f[1:].ravel(), f[:-1].ravel())[0, 1] > 0.7
    maps = rd.degraded_maps(run, 0.0, (("none", 0.0), ("short", 0.5), ("noise", 1.0), ("artefact", 4.0), ("empty", 1.0),
                                       ("global", 4.0)), ("a",), None)
    m = {k: v.get_fdata()[mask] for k, v in maps.items()}
    assert np.allclose(m[("none", 0.0)], rh.seed_map(run["brain"], run["ts"]), atol=1e-6)
    assert np.allclose(m[("short", 0.5)], rh.seed_map(run["brain"][:200], run["ts"][:200]), atol=1e-6)
    assert np.abs(m[("artefact", 4.0)]).mean() > 3 * np.abs(m[("none", 0.0)]).mean()
    out_of_seed = ~seed[mask]                                     # white data, no smoothing: nothing is left
    assert np.abs(m[("empty", 1.0)][out_of_seed]).max() < 0.25
    assert m[("global", 4.0)][out_of_seed].min() > 0.6            # the whole brain follows the seed
    again = rd.degraded_maps(run, 0.0, (("noise", 1.0),), ("a",), None)[("noise", 1.0)].get_fdata()[mask]
    assert np.array_equal(again, m[("noise", 1.0)])               # reproducible, same run = same noise


def test_summary_randomization_p():
    row = dict(degradation="x", level=1.0, dataset="D", n_runs=20, n_degraded=10, n_kept=6, auc=0.5, mean_score_clean=0.9,
               mean_score_degraded=0.5, recovery_kept=0.8,
               recovery_random=0.6, recovery_oracle=0.9)
    good = pd.DataFrame([dict(row, draw=i, n_kept_degraded=0) for i in range(5)])
    null = pd.DataFrame([dict(row, draw=i, n_kept_degraded=3) for i in range(5)])
    g, _ = rd.summarize(good, 999)
    assert g.loc[0, "p_random"] == pytest.approx(0.001) and g.loc[0, "share_recovered"] == pytest.approx(2 / 3)
    assert rd.summarize(null, 999)[0].loc[0, "p_random"] > 0.3


def test_end_to_end(tmp_path, monkeypatch):
    from Statistics.Group_fMRI.run_selection import selection
    st = _state(str(tmp_path))
    monkeypatch.setattr(rd, "CONDITIONS", (("none", 0.0), ("artefact", 16.0), ("short", 0.5), ("empty", 1.0)))
    prof, table = rh.map_runs(rd._one_run, st, 2, str(FWHM), lambda s: None)
    assert (table["excluded"] == "").all() and table["r_with_step11_map"].min() > 0.9999
    clean = {lab: {k: v[("none", 0.0)]["selection"] for k, v in p.items()} for lab, p in prof.items()}
    st["selection_space"]["profiles_by_label"] = clean
    st["selections_final"] = rh.selection_chain(st["cfg"], clean, st["selection_space"]["common"],
                                                st["species_of_label"])
    monkeypatch.setattr(selection, "load_state", lambda root: st)
    out = str(tmp_path / "out")
    rd.main([str(tmp_path), "--out", out, "--draws", "10", "--jobs", "2", "--smooth", str(FWHM)])
    x = pd.read_excel(os.path.join(out, "run_degradation.xlsx"), sheet_name=None)
    g = x["all_datasets"].set_index("degradation")
    assert len(x["draws"]) == 4 * 10 * 3 and (x["draws"]["n_kept"] == 3).all()
    assert g.loc["none", "kept_degraded"] == pytest.approx(0.5, abs=0.2) and g.loc["none", "p_random"] > 0.01
    assert g.loc["artefact", "kept_degraded"] < 0.25 and g.loc["artefact", "p_random"] < 0.01
    assert g.loc["empty", "mean_score_degraded"] < g.loc["empty", "mean_score_clean"]
    assert g.loc["artefact", "auc"] > 0.75
    assert g.loc["artefact", "recovery_kept"] > g.loc["artefact", "recovery_random"]
