"""
Erosion of the atlas regions before their time series are extracted (step 10 matrices, step 11 seeds).

Why erode: at the functional resolution a region shares its border voxels with its neighbours and with the
white matter or the CSF (partial volume, residual misregistration). Removing the border keeps the voxels
that belong to the region only.

Why a relative rule: the cortex is 1-3 functional voxels thick. A fixed erosion (the previous step 10 rule:
2 iterations kept as soon as one voxel was left) reduces a cortical region to a skeleton of a few voxels,
whose mean time series is dominated by noise: the matrices of step 10 then fell to r ~ 0 in every species
(2026-12 diagnosis: 1647 voxels left for 60 regions in a macaque, mean r 0.009 against 0.080 without
erosion).

Rule (roi_erosion = f, default 0.5): for each region, the largest number of iterations k <= max_iter
(6-connected binary erosion) that keeps at least f of its voxels AND at least min_voxels voxels; k = 0
(region kept whole) when even one iteration removes more. Large subcortical regions lose their border,
thin cortical regions are left whole. roi_erosion None / 'none' / 0 / False: no erosion.
"""
import math

import numpy as np
import scipy.ndimage as ndimage

DEFAULT_FRACTION = 0.5
MIN_VOXELS = 10
MAX_ITER = 2


def resolve(roi_erosion):
    """Minimum fraction of voxels to keep (float in (0, 1]) or None (no erosion)."""
    if roi_erosion is None or roi_erosion is False:
        return None
    if isinstance(roi_erosion, str):
        if roi_erosion.strip().lower() in ('none', 'no', 'off', 'false', '0', ''):
            return None
        roi_erosion = float(roi_erosion)
    value = float(roi_erosion)
    if value == 0:
        return None
    if not 0 < value <= 1:
        raise ValueError(f'roi_erosion must be a fraction in (0, 1] or None (got {roi_erosion!r})')
    return value


def erode_labels(atlas_data, roi_erosion=DEFAULT_FRACTION, min_voxels=MIN_VOXELS, max_iter=MAX_ITER):
    """
    Erode every label of `atlas_data` by the relative rule (see the module docstring).

    Each label is eroded inside its bounding box padded by max_iter + 1 voxels (clipped to the volume), which
    gives the same voxels as eroding the whole volume (binary_erosion only looks max_iter voxels away, and
    the volume border is treated as background in both cases) at a fraction of the cost for atlases of
    hundreds of labels.

    Returns (eroded atlas with the dtype of atlas_data,
             {label: {'iterations': k, 'voxels_before': n0, 'voxels_after': n}}).
    """
    fraction = resolve(roi_erosion)
    atlas_int = np.rint(atlas_data).astype(np.int64)
    out = np.zeros_like(atlas_int)
    report = {}
    labels = [int(l) for l in np.unique(atlas_int) if l > 0]
    boxes = ndimage.find_objects(atlas_int.clip(min=0)) if labels else []
    pad = int(max_iter) + 1
    for label in np.unique(atlas_int):
        if label == 0:
            continue
        if label > 0:
            box = boxes[label - 1]
            box = tuple(slice(max(sl.start - pad, 0), min(sl.stop + pad, n)) for sl, n in zip(box, atlas_int.shape))
        else:  # negative labels (not expected): whole volume, as before
            box = tuple(slice(0, n) for n in atlas_int.shape)
        region = atlas_int[box] == label
        n0 = int(region.sum())
        kept, applied = region, 0
        if fraction is not None:
            needed = max(int(math.ceil(fraction * n0)), int(min_voxels))
            for it in range(int(max_iter), 0, -1):
                eroded = ndimage.binary_erosion(region, iterations=it)
                if int(eroded.sum()) >= needed:
                    kept, applied = eroded, it
                    break
        out[box][kept] = label
        report[int(label)] = dict(iterations=applied, voxels_before=n0, voxels_after=int(kept.sum()))
    return out.astype(atlas_data.dtype), report


def summary(report):
    """One line for the diary: how many regions were eroded and how many voxels were kept."""
    if not report:
        return 'no region'
    before = sum(r['voxels_before'] for r in report.values())
    after = sum(r['voxels_after'] for r in report.values())
    n_by_k = {}
    for r in report.values():
        n_by_k[r['iterations']] = n_by_k.get(r['iterations'], 0) + 1
    kept = [r['voxels_after'] for r in report.values()]
    return (f'{len(report)} regions, eroded by ' + ', '.join(f'{k} voxel(s): {n}' for k, n in sorted(n_by_k.items()))
            + f'; voxels kept {after}/{before} ({100.0 * after / max(before, 1):.0f} %), '
              f'per region median {int(np.median(kept))}, min {min(kept)}')
