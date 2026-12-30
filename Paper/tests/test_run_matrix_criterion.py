"""Paper/analysis/validation/run_matrix_criterion.py: (1) the procedure finds connections that carry the quality of the
runs and nothing when they do not; (2) end to end on files in the EDNiX folder layout."""
import json
import os
import pickle
import time

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from Paper.analysis.validation import run_half_selection as rh
from Paper.analysis.validation import run_matrix_criterion as mc

SP = {"D1": "Dog", "D2": "Dog", "R": "Rat", "M": "Mouse", "H": "Human", "Q": "Macaque"}


def _synthetic(rng, gain, n=40, n_edges=60):
    """Connections 0-3 follow the quality of the run (2 with a negative sign), the others are noise."""
    q = {lab: rng.normal(size=n) for lab in SP}
    sign = np.r_[1, 1, 1, -1, np.zeros(n_edges - 4)]
    Z = {lab: mc.ranked(gain * q[lab][:, None] * sign + rng.normal(size=(n, n_edges))) for lab in SP}
    kept = {lab: np.isin(np.arange(n), np.argsort(-v)[:10]) for lab, v in q.items()}
    notes = {s: {lab: mc.ranked(q[lab][:, None])[:, 0] for lab in SP if SP[lab] != s} for s in set(SP.values())}
    return Z, kept, notes


def test_signal_is_found_and_noise_is_not():
    Z, kept, notes = _synthetic(np.random.default_rng(0), 1.0)
    rec, W = mc.leave_species_out(Z, kept, notes, SP, 20)
    _, k, value = mc.summary(rec, SP)
    assert value > 0.4 and k <= 8
    assert all(set(mc.criterion(Z["R"], w, 4)[1]) == {0, 1, 2, 3} for w in W.values())
    assert value > mc.null(Z, kept, notes, SP, 20, 40).max()
    p = []
    for s in range(30):
        Z, kept, notes = _synthetic(np.random.default_rng(100 + s), 0.0)
        v = mc.summary(mc.leave_species_out(Z, kept, notes, SP, 20)[0], SP)[2]
        p.append((1 + (mc.null(Z, kept, notes, SP, 20, 39, seed=s) >= v).sum()) / 40)
    assert np.mean(np.array(p) <= 0.05) <= 0.17 and 0.3 < np.mean(p) < 0.7


def test_recovery_scale():
    kept = np.arange(20) < 5
    s = np.arange(20)[:, None]
    assert mc.recovery(-s, kept)[0] == 1.0
    assert mc.recovery(s, kept)[0] == pytest.approx(-1.25 / 3.75)
    rng = np.random.default_rng(0)
    assert abs(mc.recovery(rng.normal(size=(20, 4000)), kept).mean()) < 0.02


def test_smallest_k():
    assert mc.smallest_k(np.array([[0.1, 0.5, 0.6, 0.7], [0.0, 0.5, 0.5, 0.4], [0.1, 0.5, 0.4, 0.5]])) == 2


# ── end to end ──────────────────────────────────────────────────────────────────────────────────────────────
BASE = ["Seed area", "Somatosensory cortex", "Motor", "Visual", "Parietal", "Prefrontal", "Insula", "Temporal"]
NAMES = [f"{h}_{b}" for h in "LR" for b in BASE]
PATTERN = np.array([1.2, -0.4, -0.3, 0.1, 0.6, 0.5, -0.2, 0.2])
AFF, SHAPE = np.diag([2.0, 2.0, 2.0, 1.0]), (6, 6, 32)
SEED_NAME = "Seed area"


def _run(rng, bids, sub, q, atlas):
    func = os.path.join(bids, f"sub-{sub}", "ses-1", "func")
    sdir = os.path.join(func, "templates", "EDNiX", "Stats", "SBA", SEED_NAME)
    mdir = os.path.join(func, "acpc-func", "Stats", "Correl_matrix", "EDNIxCSCLR")
    for d in (sdir, os.path.join(mdir, "correlation"), os.path.join(func, "templates", "EDNiX", "labels"),
              os.path.join(func, "acpc-func", "postprocessed_rs")):
        os.makedirs(d, exist_ok=True)
    root = f"sub-{sub}_ses-1_task-rest_run-1_bold"
    res = os.path.join(func, "acpc-func", "postprocessed_rs", root + "_space-acpc-func_desc-fMRI_residual.nii.gz")
    open(res, "w").close()
    os.utime(res, (time.time() - 60,) * 2)
    nib.save(nib.Nifti1Image(atlas.astype(np.int16), AFF),
             os.path.join(func, "templates", "EDNiX", "labels", f"{sub}_seg-EDNIxCSCLR_dseg.nii.gz"))
    val = 0.3 * q * np.tile(PATTERN, 2) + rng.normal(size=16) * 0.08
    m = np.r_[0.0, val][atlas] + rng.normal(size=SHAPE) * 0.05
    nib.save(nib.Nifti1Image(np.where(atlas > 0, m, 0).astype(np.float32), AFF), os.path.join(sdir, root + rh.MAP_SUFFIX))
    c = 0.25 * q * np.outer(np.tile(PATTERN, 2), np.tile(PATTERN, 2)) + 0.2 * rng.normal()
    e = rng.normal(size=(16, 16)) * 0.08
    c = np.clip(c + (e + e.T) / 2, -0.95, 0.95)
    np.fill_diagonal(c, 0)
    pd.DataFrame(c, NAMES, NAMES).to_csv(os.path.join(mdir, "correlation", "EDNIxCSCLR_0_run_0_correlation_matrix.csv"))
    with open(os.path.join(mdir, "EDNIxCSCLR_0_run_0_filtered.json"), "w") as f:
        json.dump({"Sources": ["atlas", res]}, f)
    return (sub, "1", "1", SEED_NAME), res


def test_end_to_end(tmp_path):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import selection
    rng = np.random.default_rng(1)
    atlas = np.repeat(np.arange(1, 17), 2)[None, None, :] * np.ones(SHAPE, int)
    lab_file = str(tmp_path / "labels.txt")
    with open(lab_file, "w") as f:
        f.write('0 0 0 0 0 0 0 "Clear Label"\n')
        f.writelines(f'{i + 1} 255 0 0 1 1 1 "{n}"\n' for i, n in enumerate(NAMES))
    low = [b.lower() for b in BASE]
    sri.set_profile_method("percentiles", 0.2, keep_sketch=False)
    st = dict(bids_configs=[], species_of_label={}, profiles_by_label={}, common=sri.channel_names(low[1:], "percentiles", 0.2),
              anat_common=low[1:], saved="test", selection_space=dict(
                  common=sri.channel_names(low, "percentiles", 0.2), anat_common=low, profiles_by_label={}),
              cfg=dict(UNIT="run", PROFILE_METHOD="percentiles", TAIL_Q=0.2, ATLAS_LEVEL=1, SEED=SEED_NAME,
                       VALUE_COL=sri.profile_value_col("percentiles", 0.2), METRIC="correlation", N_SELECT=10,
                       SMALL_DATASET_SPLIT="floor", INVARIANCE_MODE="top_fraction", INVARIANCE_VALUE=0.8,
                       SIMILARITY="correlation", ZSCORE="scale", LEAVE_ONE_OUT=True, RUN_ROUND2_SELECTION=True,
                       RUN_ITERATIVE_SELECTION=True, N_ITERATIVE_ROUNDS=4, CONSENSUS_SOURCE="all_runs",
                       REFERENCE_METHOD="kcore", K_REF=3, THRESHOLD_ABS=None))
    last = {}
    for lab, sp in SP.items():
        bids = str(tmp_path / lab)
        st["bids_configs"].append(dict(label=lab, species=sp, bids_dir=bids, label_path=lab_file, state=(
            {"from": "subject", "map": [["^0", "low"], ["^1", "high"]]} if lab == "M" else "awake")))
        st["species_of_label"][lab] = sp
        runs = [_run(rng, bids, f"{i:02d}", i / 15, atlas) for i in range(16)]
        st["profiles_by_label"][lab] = {k: None for k, _ in runs}
        last[lab] = runs[-1][1]
    os.utime(last["R"], (time.time() + 60,) * 2)                              # residual recomputed after its matrix
    # saved selection: the profiles of the same files
    labels = rh.read_labels(st["bids_configs"][0])
    for cb in st["bids_configs"]:
        st["selection_space"]["profiles_by_label"][cb["label"]] = {
            k: rh.channel_profile(sri.find_raw_corr_maps_for_run(cb["bids_dir"], k[0], "1", SEED_NAME)[0],
                                  sri.find_atlas_volume_path(cb["bids_dir"], k[0], "1"), labels, st["cfg"],
                                  {"selection": low})["selection"] for k in st["profiles_by_label"][cb["label"]]}
    del st["selection_space"]["profiles_by_label"]["R"][("15", "1", "1", SEED_NAME)]     # same runs as those usable now
    os.makedirs(tmp_path / "root" / "07_state")
    with open(tmp_path / "root" / "07_state" / selection.STATE_FILE, "wb") as f:
        pickle.dump(st, f)
    out = str(tmp_path / "out")
    args = [str(tmp_path / "root"), "--out", out, "--perm", "19", "--quiet", "0", "--since", "2020-01-01"]
    before = {p: os.path.getmtime(p) for d, _, f in os.walk(tmp_path) for p in (os.path.join(d, x) for x in f)}
    mc.main(args)
    mc.main(args)
    assert all(os.path.getmtime(p) == t for p, t in before.items())           # data untouched
    txt = open(os.path.join(out, "run_matrix_criterion.txt")).read()
    assert "run profiles read from" in txt and "END_MATRIX_CRITERION" in txt and "older than the residual" in txt
    x = pd.read_excel(os.path.join(out, "run_matrix_criterion.xlsx"), sheet_name=None)
    d = x["datasets"].set_index(["connections", "dataset"])
    assert d.loc[("all", "R"), "runs"] == 15 and d.loc[("all", "R"), "kept"] == 7 and d.loc[("all", "D1"), "kept"] == 8
    t = x["tests"].set_index("connections")
    assert t.loc["all", "n_connections"] == 36 and t.loc["no_seed", "n_connections"] == 28
    assert (t["recovery"] > 0.5).all() and (t["p"] <= 0.05).all()
    assert not x["panel"].query("connections == 'no_seed'")["connection"].str.contains("seed area").any()
    a = x["agreement"].set_index("dataset")
    assert (a["spearman_scores"] > 0.999).all() and (a["kept_in_both"] == a["kept_now"]).all()
    assert "low: 10 runs" in d.loc[("all", "M"), "by_state"]
    for f in ("matrix_criterion.png", "matrix_criterion_inv80.pdf", "run_matrix_criterion_inv80.xlsx"):
        assert os.path.getsize(os.path.join(out, f)) > 0
