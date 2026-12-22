"""Paper Figure 4 and Supp. Fig. 14 (paper_stats / paper_figures sections figure4, supp14,
computed by Paper/analysis/fig4_maps) end to end on synthetic run maps: real
profiling (profiles.compute_region_profile, percentiles P80/P20), real statistics and
drawing, no AFNI / wb_command. 10 datasets of the 7 paper species, 14 runs each."""
import os

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

SPECIES = [("Dog", "Dog"), ("Macaque_BenHamed", "Macaque"), ("Macaque_ZhuGarin", "Macaque"),
           ("Rat", "Rat"), ("Mouse", "Mouse"), ("Marmoset_Tian", "Marmoset"),
           ("Marmoset_Hori", "Marmoset"), ("Mouselemur", "Mouselemur"),
           ("Human_Castrillon", "Human"), ("Human_Babayan", "Human")]
SHAPE = (8, 8, 16)
N_RUNS, N_SEL = 14, 5


def _build(tmp, monkeypatch):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import units as fu
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    rng = np.random.default_rng(3)
    regions = list(ff.REGION_SHORT)[:8]
    # atlas: 16 labels (L/R x 8 regions), one slab of 8 x 8 x 1 voxels each
    atlas = np.zeros(SHAPE, np.int16)
    lines = ['0 0 0 0 0 0 0 "Clear Label"']
    for k, r in enumerate(regions):
        for h, side in enumerate(("L", "R")):
            lid = 2 * k + h + 1
            atlas[:, :, 2 * k + h] = lid
            lines.append(f'{lid} 255 0 0 1 1 1 "{side}_{r}"')
    aff = np.diag([2.0, 2.0, 2.0, 1.0])
    atlas_path = os.path.join(tmp, "atlas.nii.gz")
    nib.save(nib.Nifti1Image(atlas, aff), atlas_path)
    label_path = os.path.join(tmp, "labels.txt")
    with open(label_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    monkeypatch.setattr(fu, "find_matching_atlas_volume", lambda *a, **k: atlas_path)
    sri.set_profile_method("percentiles", 0.2, keep_sketch=False)
    sri.set_tail_reference(regions)
    value_col = sri.profile_value_col("percentiles", 0.2)
    common = sri.channel_names(regions, "percentiles", 0.2)
    label_df = sri.parse_itk_snap_label_file(label_path)

    base = rng.normal(0, 0.3, len(regions))
    sp_pat = {s: base + rng.normal(0, 0.15, len(regions)) for s in sorted({s for _, s in SPECIES})}
    vox_reg = (atlas - 1) // 2
    c = dict(cfg=dict(VALUE_COL=value_col, ZSCORE="scale", ATLAS_LEVEL=3,
                      REFERENCE_SPECIES="Human", SURFACE_COMMON_PCT=90.0,
                      N_PERM_PHYLOGENY=200),
             species_of_label={l: s for l, s in SPECIES}, common=common,
             divergence=dict(fa.DIVERGENCE_TIME_MYA), region_mask=np.ones(len(common), bool),
             profiles_by_label={}, members_by_label={}, selected_units={}, final_criterion={},
             group_map_profiles={"all": {}, "kept_final": {}}, bids_configs=[],
             ana_species_profiles={}, final_round=10)
    idx_rows = []
    for d, (lab, sp) in enumerate(SPECIES):
        gain = 0.6 + 0.8 * rng.random()                    # dataset amplitude (protocol)
        mdir = os.path.join(tmp, lab, "all")
        os.makedirs(os.path.join(mdir, "input_runs"))
        map_all = os.path.join(mdir, f"{lab}_ttest-stat_fisher_cmap.nii.gz")
        maps, profs, noise = [], {}, []
        for i in range(N_RUNS):
            sd = 0.05 + 0.25 * i / N_RUNS                  # later runs noisier
            vol = gain * sp_pat[sp][vox_reg] + rng.normal(0, sd, SHAPE)
            vol[atlas == 0] = 0
            sub = f"{d:02d}{i:02d}" if sp != "Dog" else f"dog{i}"
            ses = "1"
            p = os.path.join(mdir, "input_runs", f"{i + 1:02d}_sub-{sub}_ses-{ses}_run-1.nii.gz")
            nib.save(nib.Nifti1Image(vol.astype(np.float32), aff), p)
            maps.append(vol)
            key = (sub, ses if sp != "Dog" else "1", "1", "seed")
            profs[key] = sri.compute_region_profile(p, atlas_path, label_df, atlas_level=3)
            noise.append(sd)
        mean = np.mean(maps, axis=0).astype(np.float32)
        nib.save(nib.Nifti1Image(mean, aff), map_all)
        nib.save(nib.Nifti1Image((atlas > 0).astype(np.int8), aff),
                 os.path.join(mdir, "group_mask_rs.nii.gz"))
        keys = list(profs)
        sel = [keys[j] for j in np.argsort(noise)[:N_SEL]]
        c["profiles_by_label"][lab] = profs
        c["members_by_label"][lab] = {k: [k] for k in keys}
        c["selected_units"][lab] = {k: profs[k] for k in sel}
        c["final_criterion"][lab] = sri.compute_region_profile(map_all, atlas_path, label_df,
                                                               atlas_level=3)
        c["group_map_profiles"]["all"][lab] = c["final_criterion"][lab]
        c["bids_configs"].append(dict(label=lab, species=sp, bids_dir=tmp, label_path=label_path))
        idx_rows.append(dict(label=lab, group="all", found=True, map_path=map_all))
    c["all_units_index"] = pd.DataFrame(idx_rows)
    c["map_index_final"] = pd.DataFrame(columns=["label", "group", "found", "map_path"])
    return c


def test_paper_figure4_and_supp14(tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    from Paper.analysis import paper_stats as pst
    from Paper.analysis import paper_figures as pfg
    os.makedirs(tmp_path / "data")
    c = _build(str(tmp_path / "data"), monkeypatch)
    monkeypatch.setattr(pst, "FIG4_DRAWS", 4)
    monkeypatch.setattr(pst, "FIG4_AMP_DRAWS", 20)
    monkeypatch.setattr(pst, "FIG4_HELDOUT_SPLITS", 6)
    monkeypatch.setattr(pst, "FIG4_HELDOUT_DRAWS", 30)
    inp = pst.Inputs()
    inp._cache["fmri"] = c
    out = str(tmp_path / "Paper")
    res = pst.run(("figure4", "supp14"), inp, paper_dir=out)
    figs = pfg.run(res, inp, paper_dir=out)
    for sec, folder in (("figure4", "Figure_4"), ("supp14", "Supp_Fig_14")):
        assert figs.get(sec), sec
        for ext in (".png", ".pdf", "_stats.xlsx", "_stats.txt"):
            assert os.path.isfile(os.path.join(out, folder, folder + ext)), (folder, ext)
    for p in ("ab_datasets_and_phylogenetic_signal", "c_common_profile_and_similarity",
              "de_heldout_and_species_gap"):
        assert os.path.isfile(os.path.join(out, "Figure_4", "panels", p + ".png")), p
    f = inp.fig4()
    t = f["ph"]["table"]
    a = t[(t.analysis == "3D maps") & (t.group == "all runs")].set_index("measure")
    assert a.loc["K_raw", "p_species"] >= 1 / 5040 - 1e-9
    # the all-runs profile rebuilt from the run maps is the stored all-runs map profile
    assert "r = 1.0000" in "\n".join(f["ctx"].log.lines)
    s = f["sib"]["sibling"][("all runs", "res")]
    assert s["n_sibling"] == 6 and 0 < s["p_hits"] <= 1 and len(s["null_hits"]) == 9999
    dk = f["dk"]["res"][("resLOSO", 1.0)]
    assert np.isfinite(dk["all"][0]) and dk["random"].shape == (4,)
    assert np.isfinite(f["am"]["ratio"]["selected"])
    sheets = pd.read_excel(os.path.join(out, "Figure_4", "Figure_4_stats.xlsx"), sheet_name=None)
    assert {"b_phylogeny", "a_distances", "e_sibling", "d_heldout_per_dataset", "e_site_similarity",
            "amplitude_ratio"} <= set(sheets)
    # e: the numbers no longer drawn (random-run gap, erosion P) are in the stats text
    txt = open(os.path.join(out, "Figure_4", "Figure_4_stats.txt")).read()
    assert "Panel e (bars)" in txt and "erosion P_low" in txt and "P(species labels)" in txt
    # f / g: same-species gap of the all-runs profiles equals the sibling-test gap (same statistic)
    ss = f["ss"]
    for kind in ("raw", "res"):
        s_, b_ = ss["all runs"][kind]
        assert abs((s_ - b_) - f["sib"]["sibling"][("all runs", kind)]["gap"]) < 1e-9
        assert ss[("random", kind)]["gap"].shape == (4,)
    assert all(v.shape == (30, 2) for v in f["ho"]["random_draws"].values())
    # held-out split-half: runs chosen on half of the regions (P80+P20 together), measured
    # on the other half. The synthetic selection = least noisy runs, and the LOSO score on
    # half A also prefers them, so the within-dataset agreement on half B must rise.
    ho = f["ho"]
    assert ho["n_regions"] == 8 and set(ho["n_keep"].values()) == {N_SEL}
    pdt = ho["per_dataset"]
    assert len(pdt) == len(SPECIES) and (pdt.n_selected == N_SEL).all()
    assert ho["rel"]["null"].shape == (30,) and np.isfinite(pdt.conv_selected).all()


def test_heldout_split_rewards_signal_not_noise():
    """Run vectors = species pattern + run noise of increasing SD. Runs are chosen on half
    of the regions only; on the other half the chosen runs must agree more with each other
    and with the other species than random runs of the same number. With pure noise
    (no shared pattern) the choice on half A must buy nothing on half B."""
    from types import SimpleNamespace
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import data as fd
    rng = np.random.default_rng(5)
    regions = [f"reg{k}" for k in range(12)]
    common = [f"{r}|{q}" for r in regions for q in ("q80", "q20")]
    sp_of_ds = np.array([s for _, s in SPECIES])

    def ctx_for(signal):
        base = rng.normal(0, 1, len(common))
        vecs, ds = [], []
        for d, sp in enumerate(sp_of_ds):
            pat = signal * (base + 0.3 * rng.normal(0, 1, len(common)))
            for i in range(20):
                vecs.append(pat + rng.normal(0, 0.3 + 2.0 * rng.random(), len(common)))
                ds.append(d)
        vecs, ds = np.vstack(vecs), np.array(ds)
        sel = np.zeros(len(ds), bool)
        for d in range(len(SPECIES)):
            sel[np.flatnonzero(ds == d)[:6]] = True
        rt = SimpleNamespace(vecs=vecs, ds=ds, selected=sel,
                             rows=lambda d, ds=ds: np.flatnonzero(ds == d))
        return SimpleNamespace(rt=rt, sp_of_ds=sp_of_ds, sets=np.arange(len(SPECIES)),
                               labels=[l for l, _ in SPECIES], c=dict(common=common),
                               log=fa4.Log())

    assert fd.regions_of_common(common) == regions
    ho = fa4.heldout_split(ctx_for(1.0), n_splits=10, n_draws=50)
    for m in ("rel", "conv"):
        assert ho[m]["n_improved"] >= 9 and ho[m]["p_size"] <= 0.05, (m, ho[m]["n_improved"])
    ho0 = fa4.heldout_split(ctx_for(0.0), n_splits=10, n_draws=50)
    assert ho0["conv"]["p_size"] > 0.05 and ho0["rel"]["p_size"] > 0.05


def test_sibling_test_null():
    """Strong species structure: every dataset's nearest is its sibling, P small; no
    structure: P large."""
    from Paper.analysis.fig4_maps import stats as fs
    rng = np.random.default_rng(1)
    sp = {d: s for d, s in enumerate([0, 0, 1, 1, 2, 2, 3, 4, 5, 6])}
    base = {s: rng.normal(0, 1, 30) for s in range(7)}
    prof = {d: base[s] + rng.normal(0, 0.2, 30) for d, s in sp.items()}
    r = fs.sibling_test(prof, sp, 2000, rng)
    assert r["hits"] == 6 and r["p_hits"] < 0.01 and r["gap"] > 0.5
    noise = {d: rng.normal(0, 1, 30) for d in sp}
    assert fs.sibling_test(noise, sp, 2000, rng)["p_hits"] > 0.05


def _no_structure(rng, sp, n_val=30):
    """Dataset profiles = one common profile + independent noise: NO species structure."""
    from Paper.analysis.fig4_maps import stats as fs
    C = rng.normal(size=n_val)
    return {d: fs.z(0.72 * C + rng.normal(size=n_val)) for d in sp}


def test_loso_residuals_match_fixed_reference():
    from Paper.analysis.fig4_maps import stats as fs
    rng = np.random.default_rng(4)
    sp = {d: s for d, s in enumerate("AABBCCCDEFG")}
    sps = sorted(set(sp.values()))
    P, S = _no_structure(rng, sp), _no_structure(rng, sp)
    _, Cs = fs.commons(P, sp, sps)
    R = fs.loso_residuals(S, P, sp, sps)
    for d in sp:
        assert np.allclose(R[d], fs.resid(S[d], Cs[sp[d]]))


def test_residual_sibling_test_is_calibrated():
    """No species structure: P <= 0.05 must occur in about 5 % of the data sets on the residuals. With the
    residuals of the true labels kept fixed (test before 2026-12-22) it occurs in about half of them."""
    from Paper.analysis.fig4_maps import stats as fs
    rng = np.random.default_rng(11)
    sp = {d: s for d, s in enumerate("AABBCCCDDEFG")}
    sps = sorted(set(sp.values()))
    n, fixed, redone = 100, 0, 0
    for _ in range(n):
        P = _no_structure(rng, sp)
        _, Cs = fs.commons(P, sp, sps)
        fixed += fs.sibling_test({d: fs.resid(P[d], Cs[sp[d]]) for d in P}, sp, 99, rng)["p_gap"] <= 0.05
        redone += fs.sibling_test(P, sp, 99, rng, resid_ref=P)["p_gap"] <= 0.05
    assert redone <= 11, redone              # binomial(100, 0.05): P(> 11) = 0.004
    assert fixed >= 25, fixed


def test_residual_sibling_test_keeps_power():
    from Paper.analysis.fig4_maps import stats as fs
    rng = np.random.default_rng(12)
    sp = {d: s for d, s in enumerate("AABBCCCDDEFG")}
    C = rng.normal(size=30)
    pat = {s: rng.normal(size=30) for s in set(sp.values())}
    P = {d: fs.z(C + pat[s] + 0.3 * rng.normal(size=30)) for d, s in sp.items()}
    r = fs.sibling_test(P, sp, 999, rng, resid_ref=P)
    assert r["p_gap"] < 0.01 and r["p_hits"] < 0.01 and r["hits"] == r["n_sibling"] == 9


def test_dataset_tip_k_rewards_agreement():
    """K with the datasets as tips is higher when the datasets of a species agree."""
    from Paper.analysis.fig4_maps import stats as fs
    from Paper.analysis.fmri_fingerprints import phylo
    sps = phylo.order_species(["Dog", "Macaque", "Rat", "Mouse", "Marmoset", "Mouselemur",
                               "Human"])
    _, C = phylo.phylo_matrices(sps)
    tips = sps + ["Macaque", "Marmoset", "Human"]
    Ct = fs.dataset_cov(tips, sps, C, 1.0)
    rng = np.random.default_rng(0)
    L = np.linalg.cholesky(C)
    Ysp = L @ rng.normal(0, 1, (len(sps), 20))
    Y = np.vstack([Ysp[sps.index(s)] for s in tips])
    k_agree = fs.kmult_cov(Y + rng.normal(0, 0.5, Y.shape), Ct)
    k_noisy = fs.kmult_cov(Y + rng.normal(0, 8.0, Y.shape), Ct)
    assert k_agree > k_noisy


def test_selected_option(tmp_path, monkeypatch):
    from Paper.analysis.fig4_maps import analyses as fa4
    os.makedirs(tmp_path / "data")
    c = _build(str(tmp_path / "data"), monkeypatch)
    ctx = fa4.Context(c, n_bins=3)
    ph = fa4.phylogeny(ctx, 2)
    pr_all, pr_sel = fa4.profiles(ctx, ph, "all"), fa4.profiles(ctx, ph, "selected")
    lab = SPECIES[0][0]
    assert not np.allclose(pr_all["vecs"][lab], pr_sel["vecs"][lab])


def test_surface_maps_resolve_to_their_own_file(tmp_path, monkeypatch):
    """supp_surfaces must hand render_common_scale one distinct file per group (the
    renderer resolves a path to the first '*_oversampled' map of its folder)."""
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import figures as ff4
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    os.makedirs(tmp_path / "data")
    c = _build(str(tmp_path / "data"), monkeypatch)
    ctx = fa4.Context(c, n_bins=3)
    ph = fa4.phylogeny(ctx, 1)
    seen = {}

    def fake_render(sri, out_dir, maps, species_of_label, pct=90.0):
        for lab, groups in maps.items():
            seen[lab] = {g: nib.load(srf._oversampled(p)).get_fdata() for g, p in groups.items()}
        return {}, {}
    monkeypatch.setattr(srf, "render_common_scale", fake_render)
    ff4.supp_surfaces(ctx, ph, {"P_bins": []}, str(tmp_path / "out"))
    lab = SPECIES[0][0]
    assert set(seen[lab]) == {"all", "selected", "bin1", "bin2", "bin3"}
    assert not np.allclose(seen[lab]["selected"], seen[lab]["all"])
    assert not np.allclose(seen[lab]["bin1"], seen[lab]["bin3"])


def test_all_runs_surfaces_montage(tmp_path):
    """Supp. Fig. 11 (2026-12-07): one image per dataset, the 'all' render of Figure 5."""
    import matplotlib.pyplot as plt
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    sol = {"Mouse": "Mouse", "Rat": "Rat", "Human_Babayan": "Human"}
    pics, maps = {}, {}
    for k, lab in enumerate(sol):
        p = str(tmp_path / f"{lab}_all.png")
        im = np.ones((200, 500, 3))
        im[50:150, 60 + 10 * k:420, :] = np.random.default_rng(k).uniform(0, 1, (100, 360 - 10 * k, 3))
        plt.imsave(p, im)
        pics[(lab, "all")] = p
        maps[lab] = {"all": str(tmp_path / f"{lab}_all.nii.gz")}
    out = str(tmp_path / "supp11")
    assert fpp.all_runs_surfaces(out, {}, maps, pics, {l: 0.5 for l in sol}, list(sol), sol, ("",)) == out
    assert os.path.isfile(out + ".png") and "all runs" in open(out + ".txt").read()
