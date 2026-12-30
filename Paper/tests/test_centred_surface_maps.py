"""Centred seed maps of Fig. 5: one mask definition for every dataset, mean removed before the colour range, files of the
group statistics unchanged, legends that say so only when the maps are centred."""
import os
from types import SimpleNamespace

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from Statistics.Group_fMRI.run_selection import surfaces as srf


def _dataset(tmp_path):
    """Map on a 2x finer grid than the atlas; regions a (1), b (2), seed (3), unlabelled tissue (0, with data)."""
    at = np.zeros((6, 6, 6, 4), np.float32)
    at[1:3, 1:5, 1:5, 2], at[3:5, 1:5, 1:3, 2], at[3:5, 1:5, 3:5, 2] = 1, 2, 3
    at[..., 0] = 9                                                               # another level must not be read
    A = np.diag([2.0, 2, 2, 1])
    nib.save(nib.Nifti1Image(at, A), tmp_path / "atlas.nii.gz")
    lab = at[..., 2].repeat(2, 0).repeat(2, 1).repeat(2, 2)
    B = np.diag([1.0, 1, 1, 1])
    B[:3, 3] = -0.5
    v = np.random.default_rng(0).normal(0.2, 0.05, lab.shape)
    v[lab == 3] = 2.0                                                            # strong around the seed
    v[:1] = 0                                                                    # no data
    maps = {}
    for g, shift in (("all", 0.0), ("kept_final", 0.3)):
        d = tmp_path / g
        d.mkdir()
        nib.save(nib.Nifti1Image(np.where(v != 0, v + shift, 0).astype(np.float32), B), d / "map.nii.gz")
        maps[g] = str(d / "map.nii.gz")
    inside = np.isin(lab, (1, 2)) & (v != 0)
    sri = SimpleNamespace(
        parse_itk_snap_label_file=lambda p: pd.DataFrame(dict(label_id=[1, 2, 3], base_name=["A", "b", "seed"])),
        pick_representative_atlas_volume=lambda d: str(tmp_path / "atlas.nii.gz"),
        fig5=SimpleNamespace(ATLAS_LIB="lib", SING_WB="", build_species_cfg=lambda s: dict(species_fragment="x")))
    return sri, {"D": maps}, [dict(label="D", label_path="l", bids_dir="b")], inside, v


def test_mean_level_and_centred_render(tmp_path, monkeypatch):
    from Tools import niftotoWBsurface
    sri, maps, cbs, inside, v = _dataset(tmp_path)
    levels = srf.mean_levels(sri, maps, cbs, ["a", "B"], 3)
    assert levels["D", "all"] == pytest.approx(v[inside].mean(), abs=1e-5)
    assert levels["D", "kept_final"] == pytest.approx(v[inside].mean() + 0.3, abs=1e-5)

    drawn = {}

    def fake(nifti_path, output_dir, map_prefix, **k):
        drawn[map_prefix] = (nib.load(nifti_path).get_fdata(), k["pos_max"])
        return None, []
    monkeypatch.setattr(niftotoWBsurface, "nifti_to_surface_wb", fake)
    before = open(maps["D"]["all"], "rb").read()
    _, ranges = srf.render_common_scale(sri, str(tmp_path / "out"), maps, {"D": "Mouse"}, levels=levels)
    x, limit = drawn["D__all"]
    assert abs(x[inside].mean()) < 1e-5 and (x[v == 0] == 0).all()
    np.testing.assert_allclose(x, drawn["D__kept_final"][0], atol=1e-5)          # the two maps differed by a shift only
    assert limit == ranges["D"] == pytest.approx(np.percentile(np.abs(x[v != 0]), 90), abs=1e-3)
    assert open(maps["D"]["all"], "rb").read() == before
    # without levels: previous behaviour
    srf.render_common_scale(sri, str(tmp_path / "out2"), maps, {"D": "Mouse"})
    np.testing.assert_allclose(drawn["D__all"][0], v, atol=1e-5)


def test_missing_region_or_atlas_is_an_error(tmp_path):
    sri, maps, cbs, _, _ = _dataset(tmp_path)
    with pytest.raises(ValueError):
        srf.mean_levels(sri, maps, cbs, ["absent"], 3)
    sri.pick_representative_atlas_volume = lambda d: None
    with pytest.raises(FileNotFoundError):
        srf.mean_levels(sri, maps, cbs, ["a"], 3)


def test_legend_and_fallback(tmp_path, monkeypatch):
    """An uncentred per-map render must not be drawn in a centred figure."""
    import matplotlib.pyplot as plt
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    p = str(tmp_path / "a.png")
    im = np.ones((100, 200, 3))
    im[20:80, 30:170] = np.random.default_rng(0).uniform(0, 1, (60, 140, 3))
    plt.imsave(p, im)
    asked = []
    monkeypatch.setattr(fpp, "_surface_png", lambda *a: asked.append(a) or p)
    sol = {"Mouse": "Mouse", "Rat": "Rat"}
    maps = {k: {"kept_final": f"{k}.nii.gz", "not_kept_final": f"{k}2.nii.gz", "all": f"{k}3.nii.gz"} for k in sol}
    pics = {("Mouse", g): p for g in maps["Mouse"]}
    for levels, calls in (({("Mouse", "all"): 0.1}, 0), (None, 4)):
        asked.clear()
        out = str(tmp_path / f"f{calls}")
        fpp.fig5a_surfaces(out, {}, maps, pics, {}, list(sol), sol, ("",), levels=levels)
        fpp.all_runs_surfaces(out + "s", {}, maps, pics, {}, list(sol), sol, ("",), levels=levels)
        assert len(asked) == calls
        for f in (out, out + "s"):
            assert os.path.isfile(f + ".png")
            assert ("not an anticorrelation" in open(f + ".txt").read()) == bool(levels)
