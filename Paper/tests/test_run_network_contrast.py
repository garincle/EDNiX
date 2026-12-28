"""Paper/analysis/validation/run_network_contrast.py: (1) statistics on synthetic contrasts: no gain without a
stable difference between runs, a gain with one; (2) a global signal cancels out; (3) end to end on synthetic
residuals in the EDNiX folder layout, with a species of two datasets and species of one dataset."""
import os

import numpy as np
import pandas as pd
import pytest

from Paper.analysis.validation import run_network_contrast as nc
from Paper.tests import test_run_half_selection as base

SP = {f"D{i}": s for i, s in enumerate(["Dog", "Dog", "Rat", "Mouse", "Human"])}


def _contrasts(rng, stable, n=40):
    out, kept = {}, [{}, {}]
    for lab in SP:
        q = rng.normal(size=n) * (0.1 if stable else 0.0)
        c = 0.2 + q[:, None] + rng.normal(size=(n, 2)) * 0.1
        out[lab] = c
        for h in (0, 1):
            kept[h][lab] = np.argsort(-c[:, h])[:10]          # chosen on half h
    return out, kept


def test_gain_only_with_a_stable_quality():
    p_noise = [nc.evaluate(*_contrasts(np.random.default_rng(s), False), SP, 199)[1]["p_random"] for s in range(40)]
    assert 0.3 < np.mean(p_noise) < 0.7 and np.mean(np.array(p_noise) < 0.05) <= 0.15
    per, s, null, median = nc.evaluate(*_contrasts(np.random.default_rng(0), True), SP, 199)
    assert s["p_random"] <= 0.01 and s["n_datasets_higher"] == 5 and s["n_species"] == 4
    c, _ = _contrasts(np.random.default_rng(0), True)
    m = np.mean([c["D0"][median["D0"][h], 1 - h].mean() for h in (0, 1)])
    assert m == pytest.approx(np.median(null["D0"]))          # the map shown is the median draw


def test_draws_keep_the_overlap_of_the_two_directions():
    """Runs with stable contrasts, chosen on something unrelated: the same runs in both directions."""
    p = []
    for s in range(300):
        rng = np.random.default_rng(s)
        c = {"D0": rng.normal(size=(30, 1)) + rng.normal(size=(30, 2)) * 0.1}
        rows = {"D0": rng.choice(30, 10, replace=False)}
        p.append(nc.evaluate(c, [rows, rows], SP, 99)[1]["p_random"])
    assert np.mean(np.array(p) <= 0.05) < 0.09                 # 0.12 with independent draws per direction


class _M:
    def __init__(self, z):
        self._z, self.keys, self.sel = z, list(range(len(z))), np.arange(z.shape[1])

    def z(self, i, part):
        return self._z[i]


def test_contrast_ignores_a_global_signal_and_sees_the_strength():
    pat = np.r_[np.ones(20), np.zeros(80)]
    z = np.stack([0.3 * pat, 0.3 * pat + 0.2, 0.6 * pat])
    c = nc.run_contrasts(_M(z), (pat, pat))
    assert np.allclose(c, [[0.3, 0.3], [0.3, 0.3], [0.6, 0.6]])


def test_end_to_end(tmp_path, monkeypatch):
    from Statistics.Group_fMRI.run_selection import selection
    monkeypatch.setattr(base, "REGIONS", ["seed area", "PMC", "PFC", "Striate_Cx", "Insula"])
    monkeypatch.setattr(base, "SHAPE", (10, 10, 20))
    monkeypatch.setattr(nc, "MIN_VOXELS", 20)
    st = base._state(str(tmp_path))
    # D1 and R1 become two datasets of one species
    st["bids_configs"][1]["species"] = st["species_of_label"]["R1"] = "Dog"
    monkeypatch.setattr(selection, "load_state", lambda root: st)
    monkeypatch.setattr(nc.rh, "reproduction_check", lambda s: (3, 3, {}))
    out = str(tmp_path / "out")
    args = [str(tmp_path), "--out", out, "--draws", "50", "--jobs", "2", "--smooth", "1.0", "--no-surfaces"]
    monkeypatch.setattr(nc.rh, "MIN_R_REPRODUCED", 0.5)
    for _ in range(2):
        nc.main(args)
    x = pd.read_excel(os.path.join(out, "run_network_contrast.xlsx"), sheet_name=None)
    per = x["per_dataset"].set_index("dataset")
    assert per.loc["D1", "reference"] == "R1" and per.loc["R1", "reference"] == "D1"
    assert per.loc["H1", "reference"] == "own runs, other half" and len(x["runs"]) == 18
    assert (per["contrast_random"] > 0).all()                 # the network is there
    assert os.path.isfile(os.path.join(out, "network_contrast.png"))
    # the contrast of the group map is the mean of the contrasts of its runs
    halves = nc.rh.cached(os.path.join(out, "half_profiles.pkl"), dict(saved="test", smooth="1.0"), False, None,
                          lambda s: None)[0]
    res = nc.analyse(st, halves, os.path.join(out, "maps"), 50, lambda s: None)
    m, img = res["maps"]["H1"], res["images"]["H1"]["kept"]
    ref = nc.references(res["maps"], st["species_of_label"])["H1"]
    net = [nc.network_of(r) for r in ref[:2]]
    z = [m.mean(res["kept"][h]["H1"], ("half2", "half1")[h]) for h in (0, 1)]
    assert np.allclose(np.asarray(img.dataobj).ravel()[m.brain], np.mean(z, axis=0), atol=1e-5)
    c = np.mean([z[h][m.sel][net[1 - h]].mean() - z[h][m.sel][~net[1 - h]].mean() for h in (0, 1)])
    assert c == pytest.approx(res["per"].set_index("dataset").loc["H1", "contrast_kept"], abs=1e-6)
