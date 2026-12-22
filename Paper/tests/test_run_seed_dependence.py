"""Paper/analysis/validation/run_seed_dependence.py: (1) agreement of two selections against its exact chance level;
(2) seeds found on disk; (3) end to end on synthetic residuals with several seeds: two seeds that follow the same
signal select the same runs up to the ceiling, a seed whose quality varies independently between runs does not."""
import os

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from Paper.analysis.validation import run_half_selection as rh
from Paper.analysis.validation import run_seed_dependence as sd

SHAPE, FWHM, N_RUNS = (6, 6, 18), 2.0, 14
REGIONS = ["BA_26/29/30_(retrosplenial)", "Prefrontal_cortex_(PFC)", "BA_17_(V1)"] + [f"region {c}" for c in "defghi"]
FOLDERS = {"RSC": "BA_26_29_30__retrosplenial", "PFC": "Prefrontal_cortex__PFC", "V1": "BA_17__V1"}


def test_agreement_with_exact_chance():
    rng = np.random.default_rng(0)
    score = {"D": np.arange(20.0), "R": np.arange(20.0)}
    top = {"D": np.arange(10, 20), "R": np.arange(10, 20)}
    _, same = sd.agreement((top, score), (top, score), 999, rng)
    assert same["overlap"] == 1 and same["overlap_excess"] == pytest.approx(1) and same["p_random"] == 0.001
    assert same["score_rho"] == pytest.approx(1)
    half = {k: np.arange(5, 15) for k in top}
    t, s = sd.agreement((top, score), (half, score), 999, rng)
    assert (t["n_both"] == 5).all() and s["overlap_excess"] == pytest.approx(0) and s["p_random"] > 0.3


def test_seed_folders(tmp_path):
    base = tmp_path / "sub-1" / "ses-1" / "func" / "templates" / "EDNiX" / "Stats" / "SBA"
    for n in ("BA_26_29_30__retrosplenial", "L_BA_26_29_30__retrosplenial", "Prefrontal_cortex__PFC", "Thalamus",
              "Posterior_medial_cortex__PMC", "BA_17__V1", "Motor_and_premotor", "Orbitofrontal_cortex__OFC"):
        (base / n).mkdir(parents=True)
    assert sd.find_seeds(str(tmp_path)) == {
        "RSC": "BA_26_29_30__retrosplenial", "PMC": "Posterior_medial_cortex__PMC", "PFC": "Prefrontal_cortex__PFC",
        "Thalamus": "Thalamus", "V1": "BA_17__V1"}
    (base / "BA_17_striate").mkdir()
    with pytest.raises(RuntimeError, match="several folders"):
        sd.find_seeds(str(tmp_path))


def test_distance_trend_is_removed(tmp_path):
    atlas = np.zeros((4, 4, 20), np.int16)
    for k in range(10):
        atlas[:, :, 2 * k:2 * k + 2] = k + 1
    path = str(tmp_path / "atlas.nii.gz")
    nib.save(nib.Nifti1Image(atlas, np.diag([2.0, 2.0, 2.0, 1.0])), path)
    names = ["seed"] + [f"r{k}" for k in range(1, 10)]
    dist = sd.region_distance(path, pd.DataFrame(dict(label_id=range(1, 11), base_name=names)), "seed", 1)
    assert dist["r1"] == pytest.approx(3.0) and dist["r9"] == pytest.approx(35.0)
    x, rng = np.log([dist[n] for n in names[1:]]), np.random.default_rng(0)
    own = rng.normal(size=9)
    own -= np.polyval(np.polyfit(x, own, 1), x)

    def profile(slope):                                       # two channels, both hemispheres of every region
        t = [dict(base_name=f"{n}|{c}", tail_channel=c, v=slope * x[i] + own[i] * g)
             for c, g in (("q80", 1.0), ("q20", -1.0)) for i, n in enumerate(names[1:]) for _ in range(2)]
        return pd.DataFrame(t)
    a, b = (sd.remove_distance(profile(s), dist, names[1:], "v")["v"].to_numpy() for s in (-5.0, 0.7))
    assert np.allclose(a, b) and np.allclose(a[:18:2], own / own.std())


def _state(tmp, with_v1_everywhere=True):
    """3 species, one dataset each; RSC and PFC follow the same signal, whose strength varies between runs; V1 has
    its own signal, whose strength varies independently."""
    from nilearn.maskers import NiftiLabelsMasker, NiftiMasker
    from Statistics.Group_fMRI.run_selection import profiles as sri
    rng, aff = np.random.default_rng(1), np.diag([2.0, 2.0, 2.0, 1.0])
    atlas = np.repeat(np.arange(1, 10), 2)[None, None, :] * np.ones(SHAPE, int)
    lab_file = os.path.join(tmp, "labels.txt")
    with open(lab_file, "w") as f:
        f.write('0 0 0 0 0 0 0 "Clear Label"\n')
        f.writelines(f'{k + 1} 255 0 0 1 1 1 "L_{r}"\n' for k, r in enumerate(REGIONS))
    sri.set_profile_method("percentiles", 0.2, keep_sketch=False)
    low = [r.lower() for r in REGIONS]
    st = dict(bids_configs=[], species_of_label={}, profiles_by_label={}, saved="test",
              common=sri.channel_names(low[1:], "percentiles", 0.2), anat_common=low[1:],
              selection_space=dict(common=sri.channel_names(low, "percentiles", 0.2), anat_common=low),
              cfg=dict(UNIT="run", PROFILE_METHOD="percentiles", TAIL_Q=0.2, ATLAS_LEVEL=1,
                       VALUE_COL=sri.profile_value_col("percentiles", 0.2), METRIC="correlation", N_SELECT=5,
                       INVARIANCE_MODE="top_fraction", INVARIANCE_VALUE=0.8, SIMILARITY="correlation", ZSCORE="scale",
                       LEAVE_ONE_OUT=True, RUN_ROUND2_SELECTION=True, RUN_ITERATIVE_SELECTION=True,
                       N_ITERATIVE_ROUNDS=4, CONSENSUS_SOURCE="all_runs", REFERENCE_METHOD="kcore", K_REF=3,
                       THRESHOLD_ABS=None))
    shared = np.array([1.0, 1.0, 0.0, 0.8, -0.8, 0.5, -0.5, 0.3, -0.3])
    visual = np.array([0.0, 0.0, 1.0, -0.5, 0.3, 0.8, 0.5, -0.8, -0.3])
    for lab, sp in (("D1", "Dog"), ("R1", "Rat"), ("H1", "Human")):
        bids = os.path.join(tmp, lab)
        st["bids_configs"].append(dict(label=lab, species=sp, bids_dir=bids, label_path=lab_file))
        st["species_of_label"][lab], st["profiles_by_label"][lab] = sp, {}
        qa, qb = (rng.permutation(np.linspace(0.05, 1.2, N_RUNS)) for _ in range(2))
        for i in range(N_RUNS):
            sub, root = f"{i:02d}", f"sub-{i:02d}_ses-1_task-rest_run-1_bold"
            edx = os.path.join(bids, f"sub-{sub}", "ses-1", "func", "templates", "EDNiX")
            sba = os.path.join(edx, "Stats", "SBA")
            for d in ("postprocessed_rs", "preprocessing", "labels", "Stats/SBA"):
                os.makedirs(os.path.join(edx, d), exist_ok=True)
            ta, tb = rng.normal(size=(2, 160))
            data = (qa[i] * shared[atlas - 1][..., None] * ta + qb[i] * visual[atlas - 1][..., None] * tb
                    + rng.normal(size=SHAPE + (160,)))
            data[..., rng.choice(160, 20, replace=False)] = 0
            res = os.path.join(edx, "postprocessed_rs", root + rh.BOLD_SUFFIX)
            nib.save(nib.Nifti1Image(data.astype(np.float32), aff), res)
            nib.save(nib.Nifti1Image(data[..., 0].astype(np.float32), aff),
                     os.path.join(edx, "preprocessing", "BASE_SS_fMRI.nii.gz"))
            nib.save(nib.Nifti1Image(atlas.astype(np.int16), aff),
                     os.path.join(edx, "labels", f"{sub}_seg-EDNIxCSCLR_dseg.nii.gz"))
            mask = os.path.join(sba, "cortical_mask_funcrsp.nii.gz")
            nib.save(nib.Nifti1Image(np.ones(SHAPE, np.int16), aff), mask)
            bm = NiftiMasker(standardize="zscore_sample", smoothing_fwhm=FWHM, mask_img=mask, t_r=2.0)
            b = bm.fit_transform(res)
            for k, (role, name) in enumerate(FOLDERS.items(), 1):
                if role == "V1" and lab == "R1" and not with_v1_everywhere:
                    continue
                os.makedirs(os.path.join(sba, name))
                seed = os.path.join(sba, name, name + "rsp.nii.gz")
                nib.save(nib.Nifti1Image((atlas == k).astype(np.int16), aff), seed)
                s = NiftiLabelsMasker(labels_img=seed, standardize="zscore_sample", resampling_target="data",
                                      smoothing_fwhm=FWHM, t_r=2.0).fit_transform(res)
                bm.inverse_transform((np.dot(b.T, s) / s.shape[0]).T).to_filename(
                    os.path.join(sba, name, root + rh.MAP_SUFFIX))
            st["profiles_by_label"][lab][(sub, "1", "1", FOLDERS["RSC"])] = None
    return st


def test_end_to_end(tmp_path, monkeypatch):
    st = _state(str(tmp_path))
    monkeypatch.setattr(rh, "load_checked", lambda root, log: (str(tmp_path), st))
    out = str(tmp_path / "out")
    args = [str(tmp_path), "--out", out, "--draws", "50", "--jobs", "2", "--smooth", str(FWHM)]
    sd.main(args)
    x = pd.read_excel(os.path.join(out, "run_seed_dependence.xlsx"), sheet_name=None)
    assert x["runs"]["r_with_step11_map"].min() > rh.MIN_R_REPRODUCED
    assert sorted(x["seed_regions"]["region"].unique()) == sorted(r.lower() for r in REGIONS[:3])
    p = x["A_pairs"].set_index(["seed_a", "seed_b"])
    assert p.loc[("RSC", "RSC"), "halves_overlap_excess"] > 0.4                    # the ceiling
    near, far = p.loc[("RSC", "PFC")], p.loc[("PFC", "V1")]
    assert near["whole_overlap"] > 0.75 and near["whole_p_random"] < 0.01 and near["ratio_to_ceiling"] > 0.6
    assert far["halves_overlap_excess"] < near["halves_overlap_excess"] - 0.2
    assert far["whole_score_rho"] < 0.5 < near["whole_score_rho"]
    t = x["A_transfer"].set_index(["selected_with", "measured_on", "measure"])
    assert len(t) == 3 * 3 * 2 and t.loc[("PFC", "RSC", "rel"), "gain_other_half"] > 0
    assert t.loc[("PFC", "RSC", "rel"), "p_random"] < 0.05
    sd.main(args + ["--drop-seed-regions"])
    assert os.path.isfile(os.path.join(out, "run_seed_dependence_no_seed_regions.xlsx"))
    sd.main(args + ["--no-distance"])
    d = pd.read_excel(os.path.join(out, "run_seed_dependence_no_distance.xlsx"), sheet_name="D_vs_paper_selection")
    assert d["seed"].tolist() == ["RSC", "PFC", "V1"] and d["overlap"].between(0, 1).all()
    assert "run profiles read from" in open(os.path.join(out, "run_seed_dependence_no_seed_regions.txt")).read()


def test_seed_absent_in_one_species(tmp_path, monkeypatch):
    st = _state(str(tmp_path), with_v1_everywhere=False)
    monkeypatch.setattr(rh, "load_checked", lambda root, log: (str(tmp_path), st))
    out = str(tmp_path / "out")
    sd.main([str(tmp_path), "--out", out, "--draws", "20", "--jobs", "2", "--smooth", str(FWHM)])
    txt = open(os.path.join(out, "run_seed_dependence.txt")).read()
    assert "ABSENT: ['PMC', 'Thalamus', 'V1']" in txt and "['RSC', 'PFC']" in txt
