"""
Surface renders of the group maps (all runs / kept / not kept) on one colour scale.

Moved VERBATIM from Exemples/Study_EDNiX/analysis/Fig5/fig5_paper.py (2026-10-27);
fig5_paper imports these names back.
"""
import os
import math
import re
import glob
import shutil
import itertools

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats as st



opj = os.path.join


def _oversampled(map_path, stat="ttest-stat_fisher_cmap_oversampled"):
    hits = sorted(glob.glob(opj(os.path.dirname(map_path), f"*{stat}.nii.gz")))
    return hits[0] if hits else map_path


def surface_maps_for_5a(all_units_index, map_index_final):
    """{label: {group: map path}} for the three groups of 5a / S5a: every run
    ('all'), kept by the final round ('kept_final'), the same number not kept
    ('not_kept_final')."""
    maps = map_paths_by_dataset(all_units_index, map_index_final)
    groups3 = ("all", "kept_final", "not_kept_final")
    maps = {lab: {g: p for g, p in gs.items() if g in groups3} for lab, gs in maps.items()}
    return {lab: gs for lab, gs in maps.items() if gs}


def map_paths_by_dataset(all_units_index, map_index_final):
    out = {}
    for idx, groups in ((all_units_index, ("all",)),
                        (map_index_final, ("kept_final", "not_kept_final"))):
        if idx is None or idx.empty:
            continue
        for r in idx[idx["group"].isin(groups) & idx["found"]].itertuples():
            out.setdefault(r.label, {})[r.group] = r.map_path
    return out


def map_level(map_path, atlas_path, ids, level):
    """Mean of a group map over the voxels of the regions `ids` (level `level`, 0-based, of the EDNiX atlas) that
    have data. The atlas is put on the grid of the map (nearest neighbour)."""
    import nibabel as nib
    from nilearn.image import resample_to_img
    img, atlas = nib.load(map_path), nib.load(atlas_path)
    v = np.squeeze(img.get_fdata())
    at = np.squeeze(np.asarray(atlas.dataobj))
    at = np.rint(at[..., level] if at.ndim == 4 else at).astype(np.int32)
    if at.shape != v.shape or not np.allclose(atlas.affine, img.affine, atol=1e-3):
        at = np.rint(np.asarray(resample_to_img(
            nib.Nifti1Image(at, atlas.affine), nib.Nifti1Image(v, img.affine),
            interpolation="nearest").dataobj)).astype(int)
    m = np.isin(at, list(ids)) & np.isfinite(v) & (v != 0)
    if not m.any():
        raise ValueError(f"no voxel of {map_path} in the regions of the atlas")
    return float(v[m].mean())


def mean_levels(sri, maps, bids_configs, regions, atlas_level):
    """{(label, group): mean Fisher z} of every group map over ONE mask, defined in the same way for every dataset:
    the voxels of the EDNiX atlas in `regions` (common regions of the analysis, seed region left out). An error stops
    the figure: a centred map next to an uncentred one would be misread."""
    names = {str(r).lower().strip() for r in regions}
    cbs, out = {cb["label"]: cb for cb in bids_configs}, {}
    for lab, groups in maps.items():
        cb = cbs[lab]
        table = sri.parse_itk_snap_label_file(cb["label_path"])
        ids = [int(r.label_id) for r in table.itertuples()
               if str(r.base_name).lower().strip() in names]
        atlas = sri.pick_representative_atlas_volume(cb["bids_dir"])
        if atlas is None:
            raise FileNotFoundError(f"{lab}: no EDNiX atlas in template space under {cb['bids_dir']}")
        for g, p in groups.items():
            if p:
                out[(lab, g)] = map_level(_oversampled(p), atlas, ids, atlas_level - 1)
    return out


def render_common_scale(sri, out_dir, maps, species_of_label, pct=90.0, levels=None):
    """Re-render every group map of a dataset (all runs, kept, not kept) with
    ONE fixed symmetric colour range: +/- the pct-th percentile of |value|
    over the non-zero voxels of all of that dataset's maps. Same wb_command
    call as SBA_Region_Profile_Index.rerun_balanced_by_run, except
    colorbar_mode='fixed' instead of a per-map 'abs_pct'.
    levels {(label, group): mean} (mean_levels): each map is centred, its mean is
    subtracted from every non-zero voxel, before the range and the render. The
    maps on disk are not changed: a centred copy is written in out_dir.
    Returns {(label, group): png path} and {label: range}."""
    import nibabel as nib
    from Tools import niftotoWBsurface
    fig5 = sri.fig5
    pngs, ranges = {}, {}
    for lab, groups in maps.items():
        try:
            src = {g: _oversampled(p) for g, p in groups.items() if p}
            if levels is not None:
                for g, p in src.items():
                    img = nib.load(p)
                    v = np.nan_to_num(img.get_fdata())
                    d = opj(out_dir, "centred", f"{lab}__{g}")
                    os.makedirs(d, exist_ok=True)
                    src[g] = opj(d, f"{lab}__{g}_centred.nii.gz")
                    nib.save(nib.Nifti1Image(np.where(v != 0, v - levels[(lab, g)], 0).astype(np.float32),
                                             img.affine), src[g])
            vals = []
            for p in src.values():
                d = np.asarray(nib.load(p).get_fdata()).ravel()
                vals.append(np.abs(d[np.isfinite(d) & (d != 0)]))
            vals = np.concatenate(vals) if vals else np.array([])
            if not vals.size:
                continue
            rng_ = float(np.percentile(vals, pct))
            ranges[lab] = rng_
            species = species_of_label[lab]
            scfg = fig5.build_species_cfg(species)
            atlas_ednix = opj(fig5.ATLAS_LIB, scfg["species_fragment"], "EDNiX")
            surface_cfg = dict(
                species_name=species, atlas_lib_path=fig5.ATLAS_LIB,
                species_fragment=scfg["species_fragment"], sing_wb=fig5.SING_WB,
                surface_type="inflated", palette_name="RY-BC-BL", pos_max=rng_,
                neg_max=-rng_, colorbar_mode="fixed",
                scene_template=opj(atlas_ednix, "surfaces", "Native_resol",
                                   f"{species}_thickness.scene"),
                scene_label="New Scene 1", display_zero=False)
            for k in ("projection", "delete_surf_file"):
                if scfg.get(k) is not None:
                    surface_cfg[k] = scfg[k]
            for g, p in src.items():
                d = opj(out_dir, f"{lab}__{g}")
                os.makedirs(d, exist_ok=True)
                _, out_pngs = niftotoWBsurface.nifti_to_surface_wb(
                    nifti_path=p, output_dir=d, map_prefix=f"{lab}__{g}", **surface_cfg)
                if out_pngs:
                    pngs[(lab, g)] = out_pngs[0]
            print(f"  [5a] {lab}: {sorted(src)} rendered with a common range +/-{rng_:.3g}")
        except Exception as e:
            print(f"  [5a] [WARN] {lab}: common-scale render failed ({e}) -- per-map renders "
                  f"kept for this dataset")
    return pngs, ranges
