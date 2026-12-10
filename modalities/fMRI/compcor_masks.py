"""
aCompCor tissue masks at the functional resolution.

The white-matter and ventricle masks come from the anatomical segmentation, eroded by one
ANATOMICAL voxel (anat/freesurfer/preFS.py), then resampled to the functional grid with nearest
neighbour (steps 3 and 5). At the functional resolution that margin is gone: in the awake macaque
and dog data, 60-90 % of the "white-matter" voxels touch grey matter, so the aCompCor components
carry cortical signal and the regression removes it (V1 homotopic correlation 0.74 -> 0.12 in one
macaque run; 0.62 when the mask keeps away from grey matter).

`refine` keeps the voxels of a tissue mask that lie at least `min_distance` functional voxels from
the grey matter (Euclidean distance on the functional grid, in units of the in-plane voxel size),
the same idea as fMRIPrep, which removes a dilated grey-matter mask from its CompCor masks
(Esteban et al. 2019, Nat Methods; Behzadi et al. 2007, NeuroImage). When too few voxels are left,
the distance is relaxed by steps of 0.5 voxel down to 1.5, then the mask is used as it is; the
distance actually used is returned so that it can be reported.
"""
import numpy as np
import nibabel as nib
from scipy import ndimage

DEFAULT_DISTANCE = 2.0      # functional voxels between a CompCor voxel and the nearest grey-matter voxel
MIN_VOXELS = 10             # same floor as MIN_TISSUE_VOXELS in _7_post_TTT


def resolve(min_distance):
    """None, 0, False, 'none' -> None (masks used as given); otherwise a positive float (voxels)."""
    if min_distance is None or min_distance is False:
        return None
    if isinstance(min_distance, str):
        if min_distance.strip().lower() in ('none', '', '0'):
            return None
        min_distance = float(min_distance)
    min_distance = float(min_distance)
    if min_distance <= 0:
        return None
    return min_distance


def voxel_unit(zooms):
    """In-plane functional voxel size (mean of the two smallest dimensions), mm."""
    z = sorted(float(v) for v in zooms[:3])
    return 0.5 * (z[0] + z[1])


def distance_to_gm(gm, zooms):
    """Distance (in in-plane voxels) from every voxel to the nearest grey-matter voxel; 0 inside grey matter."""
    gm = np.asarray(gm, bool)
    if not gm.any():
        return np.full(gm.shape, np.inf)
    d_mm = ndimage.distance_transform_edt(~gm, sampling=[float(v) for v in zooms[:3]])
    return d_mm / voxel_unit(zooms)


def candidate_distances(min_distance):
    """min_distance, then 0.5-voxel steps down to 1.5, then None (mask as given)."""
    out = [min_distance]
    d = min_distance - 0.5
    while d >= 1.5 - 1e-9:
        out.append(round(d, 3))
        d -= 0.5
    return out + [None]


def refine(tissue, gm, zooms, min_distance=DEFAULT_DISTANCE, min_voxels=MIN_VOXELS):
    """
    tissue, gm: boolean arrays on the functional grid. Returns (mask, report) where report gives
    voxels_before, voxels_after, the distance used (None = mask as given) and the fraction of the
    original voxels within one voxel of grey matter.
    """
    tissue = np.asarray(tissue, bool)
    n0 = int(tissue.sum())
    dist = distance_to_gm(gm, zooms)
    near = float((dist[tissue] <= 1.0 + 1e-6).mean()) if n0 else 0.0
    report = dict(voxels_before=n0, requested_distance=min_distance, distance=None,
                  voxels_after=n0, fraction_within_1_voxel_of_gm=round(near, 3))
    min_distance = resolve(min_distance)
    if min_distance is None or n0 == 0 or not np.asarray(gm, bool).any():
        return tissue, report
    for d in candidate_distances(min_distance):
        if d is None:
            return tissue, report
        kept = tissue & (dist >= d - 1e-6)
        if kept.sum() >= min_voxels:
            report.update(distance=d, voxels_after=int(kept.sum()))
            return kept, report
    return tissue, report


def refine_file(tissue_path, gm_paths, out_path, min_distance=DEFAULT_DISTANCE, min_voxels=MIN_VOXELS):
    """
    File version of `refine`. gm_paths: grey-matter masks on the same grid (their union is used;
    missing files are skipped by the caller). Writes out_path and returns the report.
    """
    img = nib.load(tissue_path)
    tissue = np.asarray(img.dataobj) > 0
    gm = np.zeros(tissue.shape, bool)
    for p in gm_paths:
        g = nib.load(p)
        if g.shape[:3] != tissue.shape:
            raise ValueError(f'{p} {g.shape[:3]} is not on the grid of {tissue_path} {tissue.shape}')
        gm |= np.asarray(g.dataobj) > 0
    mask, report = refine(tissue, gm, img.header.get_zooms(), min_distance, min_voxels)
    hdr = img.header.copy()
    hdr.set_data_dtype(np.uint8)
    nib.save(nib.Nifti1Image(mask.astype(np.uint8), img.affine, hdr), out_path)
    report['gm_masks'] = [str(p) for p in gm_paths]
    return report
