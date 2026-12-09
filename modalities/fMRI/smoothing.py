"""
Spatial smoothing kernel of the functional pipeline (step 7 'blur', step 11 'smoothSBA').

'auto' sets the FWHM from the voxel size of the data and the brain size of the species:

    FWHM = max(K_VOXEL * v, K_BRAIN * r), rounded to ROUND_MM

    v : in-plane voxel size (mm) = geometric mean of the two smallest voxel dimensions. With thick slices
        the through-plane resolution cannot be recovered by smoothing; a kernel set on the geometric mean of
        the three dimensions would over-smooth in plane (rat 0.4 x 0.4 x 1.1 mm: 0.85 instead of 0.6 mm).
    r : radius (mm) of the sphere of the brain volume of the species, as for the FD censoring
        (fd_censor.fd_radius_mm: 50 mm for a human brain, scaled by the cube root of the volume ratio).
    K_VOXEL * v : the kernel is larger than the sampling (about twice the voxel is the usual rule of thumb;
        1.5 is kept as the floor because the group statistics use the ACF of the residuals, not random-field
        theory, which would need about 3 voxels).
    K_BRAIN * r : the same fraction of the brain as a 4 mm kernel in a human (matched-filter argument: the
        size of the expected signal scales with the brain), so that no species is smoothed less than humans
        relative to its brain size.

A number is used as it is (mm, manual override); 0, False or None: no smoothing.
"""
import math

import nibabel as nib

from Tools import run_cmd
from modalities.fMRI import fd_censor

K_VOXEL = 1.5
K_BRAIN = 0.08
ROUND_MM = 0.05


def is_auto(value):
    return isinstance(value, str) and value.strip().lower() == 'auto'


def inplane_voxel_mm(zooms):
    """Geometric mean of the two smallest voxel dimensions (mm)."""
    z = sorted(abs(float(x)) for x in list(zooms)[:3])
    if len(z) < 2 or z[0] <= 0:
        raise ValueError(f'invalid voxel size {zooms}')
    return math.sqrt(z[0] * z[1])


def round_mm(x, step=ROUND_MM):
    """Round half up to a multiple of step (1.875 -> 1.9 with 0.05: no banker's rounding)."""
    n = math.floor(x / step + 0.5 + 1e-9)
    return round(n * step, 6)


def auto_fwhm(zooms, brain_volume_mm3=None, k_voxel=K_VOXEL, k_brain=K_BRAIN):
    """
    Dict with v (in-plane voxel, mm), r (brain radius, mm or None), A = k_voxel * v, B = k_brain * r
    (None without a brain volume) and fwhm = max(A, B) rounded to ROUND_MM.
    """
    v = inplane_voxel_mm(zooms)
    a = k_voxel * v
    if brain_volume_mm3 is not None and brain_volume_mm3 > 0:
        r = fd_censor.fd_radius_mm(brain_volume_mm3)
        b = k_brain * r
    else:
        r, b = None, None
    fwhm = round_mm(max(a, b) if b is not None else a)
    return dict(v=v, r=r, A=a, B=b, fwhm=fwhm)


def resolve_fwhm(value, name, image, species, fd_brain_volume_cm3='auto', diary_file=None):
    """
    FWHM in mm (float, 0.0 = no smoothing) for the launcher parameter `name` ('blur' or 'smoothSBA').

    value 'auto': auto_fwhm() on the voxel size of `image` (the grid that is smoothed) and the brain
    volume of `species` (fd_censor.resolve_brain_volume: fd_brain_volume_cm3, else the species table);
    without a brain volume, the voxel term only (with a warning). A number: used as it is.
    The value and how it was obtained are written in the diary.
    """
    if value is None or value is False or (isinstance(value, str) and value.strip().lower() in ('', 'none', 'false')):
        fwhm = 0.0
        _log(f'INFO: {name} = 0 (no spatial smoothing)', diary_file)
        return fwhm
    if not is_auto(value):
        fwhm = float(value)
        if fwhm < 0:
            raise ValueError(f'{name} must be >= 0 mm or "auto" (got {value})')
        _log(f'INFO: {name} = {fwhm:g} mm (value of the launcher)', diary_file)
        return fwhm

    zooms = nib.load(image).header.get_zooms()[:3]
    try:
        vol, source = fd_censor.resolve_brain_volume(species, fd_brain_volume_cm3)
    except ValueError:
        vol, source = None, None
    res = auto_fwhm(zooms, vol)
    vox = 'x'.join(f'{abs(float(z)):.4g}' for z in zooms)
    if res['B'] is None:
        _log(f'WARNING: {name} auto: no brain volume for species {species!r} (give fd_brain_volume_cm3); '
             f'voxel term only', diary_file, 'WARNING')
        detail = f"A = {K_VOXEL} x {res['v']:.3f} = {res['A']:.3f}"
    else:
        detail = (f"A = {K_VOXEL} x v = {K_VOXEL} x {res['v']:.3f} = {res['A']:.3f} mm, "
                  f"B = {K_BRAIN} x r = {K_BRAIN} x {res['r']:.2f} = {res['B']:.3f} mm "
                  f"(r from the brain volume, {source}: {vol / 1000.0:g} cm3)")
    _log(f'INFO: {name} auto = {res["fwhm"]:g} mm FWHM = max(A, B) rounded to {ROUND_MM} mm; '
         f'voxel {vox} mm ({image}), in-plane v = {res["v"]:.3f} mm; {detail}', diary_file)
    return res['fwhm']


def _log(nl, diary_file, level='OKGREEN'):
    if diary_file is None:
        print(nl)
    else:
        run_cmd.msg(nl, diary_file, level)
