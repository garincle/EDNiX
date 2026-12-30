"""Paper/analysis/validation/run_grades.py: on synthetic profiles, the norm stops noise with real spatial correlation, a
species with its own pattern is reproducible but far from the others, and a noisy species is neither; then end to end on
the runs.pkl of run_matrix_criterion.py."""
import os

import numpy as np
import pandas as pd

from Paper.analysis.validation import run_grades as rg

R = 15
SP = {"M": "Mouse", "R": "Rat", "Q1": "Macaque", "Q2": "Macaque", "L": "Mouselemur", "H": "Human", "D": "Dog"}


def _smooth(rng, n, length=2.0):
    x = np.arange(R)
    A = np.linalg.cholesky(np.exp(-((x[:, None] - x[None]) / length) ** 2) + 1e-6 * np.eye(R))
    return rng.normal(size=(n, 2, R)) @ A.T


def _data(rng):
    common, own = _smooth(rng, 1)[0], _smooth(rng, 1)[0]
    X, animal = {}, {}
    for lab in SP:
        q = {"D": np.zeros(40)}.get(lab, rng.uniform(0.3, 2.5, 40))
        X[lab] = rg.standard(q[:, None, None] * (own if lab == "H" else common) + _smooth(rng, 40))
        animal[lab] = np.repeat(np.arange(10), 4)
    return X, animal


def test_noise_and_real_difference_are_told_apart():
    noise, good, human = [], [], []
    for s in range(12):
        X, animal = _data(np.random.default_rng(s))
        d = rg.grades(X, animal, SP)[0].set_index("dataset")
        noise.append(d.loc["D", "above_noise_common"])                 # pure noise against a real pattern
        good.append(d.loc[["M", "R", "L"], "above_noise_own"].mean())
        human.append(d.loc["H", ["above_noise_own", "reproducibility", "similarity_corrected"]].astype(float))
        assert d.loc["M", "similarity_corrected"] > d.loc["H", "similarity_corrected"]
        assert d.loc["Q1", "other_datasets"] > 0.7
    assert np.mean(noise) < 0.08 and np.mean(good) > 0.5
    h = pd.DataFrame(human).mean()
    assert h["above_noise_own"] > 0.5 and h["reproducibility"] > 0.8 and h["similarity_corrected"] < 0.5


def test_reference_never_contains_the_animal():
    x = np.stack([np.full((2, R), float(i)) for i in range(4)])
    m = rg.without_animal(x, np.array(["a", "a", "b", "c"]))
    assert m["a"][0, 0] == 2.5 and m["b"][0, 0] == (0.5 + 3) / 2


def test_rodents_count_once():
    rng = np.random.default_rng(0)
    m = {lab: v for lab, v in zip(SP, rg.standard(_smooth(rng, len(SP))))}
    got = rg.species_votes(m, SP, {"Human", "Dog", "Macaque", "Mouselemur"}, rodents_one_vote=True)
    assert np.allclose(got, rg.standard((m["M"] + m["R"]) / 2))


def test_end_to_end(tmp_path):
    from Paper.tests import test_run_matrix_criterion as base
    base.test_end_to_end(tmp_path)
    out = str(tmp_path / "grades")
    rg.main([str(tmp_path / "out" / "runs.pkl"), "--out", out])
    x = pd.read_excel(os.path.join(out, "run_grades.xlsx"), sheet_name=None)
    d = x["datasets"].set_index("dataset")
    assert (d["above_noise_own"] > 0.2).all() and (d["selected_percentile_own"] > 50).all()
    assert set(x["by_state"]["state"]) == {"low", "high"} and x["runs"]["selected"].sum() == d["n_selected"].sum()
    assert "END_RUN_GRADES" in open(os.path.join(out, "run_grades.txt")).read()
    assert os.path.getsize(os.path.join(out, "run_grades.png")) > 0
