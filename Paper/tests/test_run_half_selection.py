"""Paper/analysis/validation/run_half_selection.py: selection on one temporal half of the runs, evaluation on the
other. (1) statistics on synthetic profiles: noise gives a large circular gain and none on the other half, a
stable difference between runs is kept; (2) end to end on synthetic residuals in the EDNiX folder layout, with
the seed maps of the whole runs written by the masker calls of step 11."""
import os

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from Paper.analysis.validation import run_half_selection as rh

SPECIES = ["Dog", "Macaque", "Macaque", "Rat", "Mouse", "Marmoset", "Human"]


def _halves(rng, stable, n_runs=30, n_val=24):
    """Profiles of two halves: shared pattern x quality of the run + noise that is smooth over the values."""
    x = np.arange(n_val)
    A = np.linalg.cholesky(np.exp(-((x[:, None] - x[None]) / 5.0) ** 2) + 1e-6 * np.eye(n_val))
    base = A @ rng.normal(size=n_val)
    ds = np.repeat(np.arange(len(SPECIES)), n_runs)
    q = (np.linspace(0.0, 4.0, n_runs)[np.tile(np.arange(n_runs), len(SPECIES))] if stable
         else np.zeros(ds.size))
    # species 1..n carry the pattern, so that a target exists; dataset 0 is what is tested when stable = False
    if not stable:
        q = np.where(ds == 0, 0.0, 1.0)
    return ds, tuple(q[:, None] * base + (A @ rng.normal(size=(n_val, ds.size))).T for _ in range(2))


def _pick(vecs, ds, n=8):
    """One LOSO round on each half."""
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import stats as fs
    sp, sets, out = np.array(SPECIES), np.unique(ds), []
    for v in vecs:
        t = fa4._loso_targets(v, ds, sp, sets)
        kept = {}
        for d in sets:
            rows = np.flatnonzero(ds == d)
            kept[d] = rows[np.argsort([-fs.corr(v[i], t[d]) for i in rows])[:n]]
        out.append(kept)
    return out


def test_noise_dataset_gains_only_on_the_half_that_chose_it():
    same, other = [], []
    for seed in range(12):
        ds, vecs = _halves(np.random.default_rng(seed), stable=False)
        per, _ = rh.evaluate(vecs, ds, SPECIES, _pick(vecs, ds), n_draws=40, seed=seed)
        r = per.iloc[0]
        same.append(r.conv_kept_same_half - r.conv_random)
        other.append(r.conv_kept_other_half - r.conv_random)
    assert np.mean(same) > 0.4                      # the circular gain
    assert abs(np.mean(other)) < 0.2 < np.mean(same) / 2


def test_stable_quality_is_kept_on_the_other_half():
    ds, vecs = _halves(np.random.default_rng(3), stable=True)
    per, glob = rh.evaluate(vecs, ds, SPECIES, _pick(vecs, ds), n_draws=99)
    g = glob.set_index("measure")
    for m in rh.MEASURES:
        assert g.loc[m, "p_random"] <= 0.02 and g.loc[m, "gain_other_half"] > 0
        assert g.loc[m, "p_species"] <= 0.05 and g.loc[m, "n_species"] == 6
    assert per["stability"].median() > 0.3


def test_signflip_is_exact():
    assert rh.signflip_p([1, 1, 1]) == pytest.approx(1 / 8)
    assert rh.signflip_p([-1, -1, -1]) == 1.0


# ── end to end ───────────────────────────────────────────────────────────────────────────────────────────────
SHAPE, SEED_NAME, FWHM = (8, 8, 10), "seed_region", 3.0
REGIONS = ["seed area", "region b", "region c", "region d", "region e"]


def _write_run(rng, tmp, bids, sub, coupling, atlas, aff):
    from nilearn.maskers import NiftiLabelsMasker, NiftiMasker
    edx = os.path.join(bids, f"sub-{sub}", "ses-1", "func", "templates", "EDNiX")
    sba = os.path.join(edx, "Stats", "SBA")
    sdir = os.path.join(sba, SEED_NAME)
    for d in (sdir, os.path.join(edx, "postprocessed_rs"), os.path.join(edx, "preprocessing"),
              os.path.join(edx, "labels")):
        os.makedirs(d, exist_ok=True)
    root = f"sub-{sub}_ses-1_task-rest_run-1_bold"
    n_t = 160
    ts = rng.normal(size=n_t)
    gain = np.r_[0.0, coupling][atlas]
    data = gain[..., None] * ts + rng.normal(size=SHAPE + (n_t,))
    data[..., rng.choice(n_t, 20, replace=False)] = 0           # censored volumes (3dTproject -cenmode ZERO)
    res = os.path.join(edx, "postprocessed_rs", root + rh.BOLD_SUFFIX)
    nib.save(nib.Nifti1Image(data.astype(np.float32), aff), res)
    nib.save(nib.Nifti1Image(data[..., 0].astype(np.float32), aff),
             os.path.join(edx, "preprocessing", "BASE_SS_fMRI.nii.gz"))
    nib.save(nib.Nifti1Image(atlas.astype(np.int16), aff),
             os.path.join(edx, "labels", f"{sub}_seg-EDNIxCSCLR_dseg.nii.gz"))
    mask = os.path.join(sba, "cortical_mask_funcrsp.nii.gz")
    nib.save(nib.Nifti1Image((atlas > 0).astype(np.int16), aff), mask)
    seed = os.path.join(sdir, f"{SEED_NAME}rsp.nii.gz")
    nib.save(nib.Nifti1Image((atlas == 1).astype(np.int16), aff), seed)
    # step 11 (_11_Seed_base_many_regionsatlas.SBA)
    bm = NiftiMasker(standardize="zscore_sample", smoothing_fwhm=FWHM, mask_img=mask, t_r=2.0)
    b = bm.fit_transform(res)
    s = NiftiLabelsMasker(labels_img=seed, standardize="zscore_sample", resampling_target="data",
                          smoothing_fwhm=FWHM, t_r=2.0).fit_transform(res)
    bm.inverse_transform((np.dot(b.T, s) / s.shape[0]).T).to_filename(os.path.join(sdir, root + rh.MAP_SUFFIX))
    return (str(sub), "1", "1", SEED_NAME)


def _state(tmp):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    rng = np.random.default_rng(0)
    aff = np.diag([2.0, 2.0, 2.0, 1.0])
    atlas = np.zeros(SHAPE, int)
    for k in range(5):
        atlas[:, :, 2 * k:2 * k + 2] = k + 1
    lab_file = os.path.join(tmp, "labels.txt")
    with open(lab_file, "w") as f:
        f.write('0 0 0 0 0 0 0 "Clear Label"\n')
        f.writelines(f'{k + 1} 255 0 0 1 1 1 "L_{r}"\n' for k, r in enumerate(REGIONS))
    sri.set_profile_method("percentiles", 0.2, keep_sketch=False)
    chan = sri.channel_names(REGIONS, "percentiles", 0.2)
    chan_ana = sri.channel_names(REGIONS[1:], "percentiles", 0.2)
    st = dict(bids_configs=[], species_of_label={}, profiles_by_label={}, common=chan_ana, anat_common=REGIONS[1:],
              selection_space=dict(common=chan, anat_common=list(REGIONS)), saved="test",
              cfg=dict(UNIT="run", PROFILE_METHOD="percentiles", TAIL_Q=0.2, ATLAS_LEVEL=1,
                       VALUE_COL=sri.profile_value_col("percentiles", 0.2), METRIC="correlation", N_SELECT=3,
                       INVARIANCE_MODE="top_fraction", INVARIANCE_VALUE=0.8, SIMILARITY="correlation",
                       ZSCORE="scale", LEAVE_ONE_OUT=True, RUN_ROUND2_SELECTION=True,
                       RUN_ITERATIVE_SELECTION=True, N_ITERATIVE_ROUNDS=4, CONSENSUS_SOURCE="all_runs",
                       REFERENCE_METHOD="kcore", K_REF=3, THRESHOLD_ABS=None))
    for lab, sp in (("D1", "Dog"), ("R1", "Rat"), ("H1", "Human")):
        bids = os.path.join(tmp, lab)
        st["bids_configs"].append(dict(label=lab, species=sp, bids_dir=bids, label_path=lab_file))
        st["species_of_label"][lab] = sp
        st["profiles_by_label"][lab] = {
            _write_run(rng, tmp, bids, f"{i:02d}", np.array([1.0, 0.6, 0.2, -0.2, -0.5]) * (0.2 + 0.2 * i), atlas,
                       aff): None for i in range(6)}
    return st


def test_end_to_end(tmp_path, monkeypatch):
    from Statistics.Group_fMRI.run_selection import selection
    st = _state(str(tmp_path))
    halves, table = rh.compute_half_profiles(st, jobs=2, smooth=str(FWHM), log=lambda s: None)
    assert (table["excluded"] == "").all() and (table["n_volumes"] == 140).all()
    assert table["r_with_step11_map"].min() > 0.9999
    with pytest.raises(RuntimeError, match="differs from the map of step 11"):
        rh.compute_half_profiles(st, jobs=2, smooth="0", log=lambda s: None)
    # command line, cache included; the saved selection is the one of the chain on half 1
    ss = st["selection_space"]
    ss["profiles_by_label"] = {lab: {k: v[0]["selection"] for k, v in d.items()} for lab, d in halves.items()}
    st["selections_final"] = rh.selection_chain(st["cfg"], ss["profiles_by_label"], ss["common"],
                                                st["species_of_label"])
    assert {len(v) for v in st["selections_final"].values()} == {3}
    assert rh.reproduction_check(st) == (3, 3, {})
    monkeypatch.setattr(selection, "load_state", lambda root: st)
    out = str(tmp_path / "out")
    for _ in range(2):
        rh.main([str(tmp_path), "--out", out, "--draws", "20", "--jobs", "2", "--smooth", str(FWHM)])
    x = pd.read_excel(os.path.join(out, "run_half_selection.xlsx"), sheet_name=None)
    assert len(x["per_dataset"]) == 3 and (x["per_dataset"]["n_kept"] == 3).all() and len(x["runs"]) == 18
    assert np.isfinite(x["all_datasets"]["gain_other_half"]).all()
    txt = open(os.path.join(out, "run_half_selection.txt")).read()
    assert "run profiles read from" in txt and "3/3 saved selections" in txt


def test_run_files_of_a_second_processing(tmp_path, monkeypatch):
    """PROCESSING reads the map, the seed, the mask and the residual of the suffixed folders, and nothing of the main ones."""
    edx = tmp_path / "sub-1" / "ses-1" / "func" / "templates" / "EDNiX"
    root = "sub-1_ses-1_task-rest_run-1_bold"
    names = ["labels/1_seg-EDNIxCSCLR_dseg.nii.gz", "preprocessing/BASE_SS_fMRI.nii.gz"]
    for suffix in ("", "_other"):
        names += [f"Stats{suffix}/SBA/s/{root}{rh.MAP_SUFFIX}", f"Stats{suffix}/SBA/s/srsp.nii.gz",
                  f"Stats{suffix}/SBA/cortical_mask_funcrsp.nii.gz", f"postprocessed_rs{suffix}/{root}{rh.BOLD_SUFFIX}"]
    for n in names:
        (edx / n).parent.mkdir(parents=True, exist_ok=True)
        (edx / n).touch()
    key = ("1", "1", "1", "s")
    assert not any("_other" in p for p in rh.run_files(str(tmp_path), key).values())
    monkeypatch.setattr(rh, "PROCESSING", "other")
    f = rh.run_files(str(tmp_path), key)
    assert all("_other/" in f[k] for k in ("map", "seed", "mask", "residual"))
    os.remove(f["residual"])
    with pytest.raises(FileNotFoundError):
        rh.run_files(str(tmp_path), key)
