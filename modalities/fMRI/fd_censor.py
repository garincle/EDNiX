"""
Framewise displacement (FD) and censoring threshold, scaled to the brain size of the species.

FD (Power et al. 2012, NeuroImage 59:2142): FD_t = sum over the 6 parameters of |delta_t| (L1 norm),
the 3 rotations converted to mm as the arc length on a sphere of radius r. For a human, r = 50 mm (Power
2012; also the fMRIPrep default), and the fMRIPrep threshold is 0.5 mm (Esteban et al. 2019, Nat Methods
16:111): with a human brain EDNiX reproduces exactly this FD and this threshold.

Other species: r is scaled by the linear size of the brain, r = 50 * (V / V_human) ** (1/3), and so is the
threshold, threshold = human threshold * r / 50: the criterion is the same RELATIVE displacement in every
species. 3 levels of human threshold: strict 0.2 mm (Power et al. 2014), medium 0.3 mm, loose 0.5 mm
(default, Power et al. 2012 / fMRIPrep); a macaque (87 g, r = 19.3 mm): 0.077 / 0.116 / 0.193 mm.

Changes from the previous version: (1) FD was the Euclidean (L2) norm of the 6 deltas, always <= the L1
norm of Power, i.e. compared to the 0.5 mm of fMRIPrep it was more lenient; (2) r was the radius of the
sphere of volume V (65.9 mm for a human instead of 50); (3) the threshold was scaled by
(r / 65.9) ** 0.5 and clipped to [0.10, 0.50] mm, 1.5 times more lenient in a macaque than in a human.

Censored volumes: by default only the volume that ends a displacement above the threshold (FD_t > threshold
censors volume t; "LN" in the Dec 2026 tests). censor_prev=True also censors the volume before it (Power et al.
2012; fMRIPrep's flag for the next volumes is not used). Censoring the previous volume nearly doubles the
censoring of the runs that move, and the connectivity computed from fewer volumes is noisier in proportion to
the motion: between-run QC-FC (edges with P < 0.05, Spearman FC vs mean FD; Parkes et al. 2018, NeuroImage
171:415) went from 13.3 % to 8.0 % in the awake macaques without it, and was unchanged in the dogs (3.2 % vs
3.6 %). censor_prev=True is kept as a sensitivity analysis.

The only floor left is the precision of the motion estimate, 0.1 voxel (smallest voxel dimension): a
threshold below it would censor estimation noise.

Order of priority
-----------------
threshold : user value (fd_threshold, mm) > rule above.
radius    : user brain volume (fd_brain_volume_cm3) > table of the species below > volume of the motion
            mask (motion_mask) > voxels of the mean EPI above 15 % of its mean (last resort: it includes the
            skull and the muscles and overestimates the brain, e.g. ~ 510 cm3 instead of ~ 87 cm3 for a
            macaque).
"""
import json
import numpy as np

# Human thresholds (Power FD, r = 50 mm) of the 3 levels, scaled to the other species.
FD_LEVELS_HUMAN_MM = {
    'strict': 0.2,                    # Power et al. 2014 (NeuroImage 84:320), Ciric et al. 2017
    'medium': 0.3,
    'loose':  0.5,                    # Power et al. 2012; fMRIPrep default (Esteban et al. 2019, Nat Methods)
}
FD_DEFAULT_LEVEL = 'loose'
FD_CENSOR_PREV_DEFAULT = False       # censor only the volume after the displacement (see the module docstring)
FD_REF_HUMAN_MM = FD_LEVELS_HUMAN_MM[FD_DEFAULT_LEVEL]
R_HUMAN_MM = 50.0                     # Power et al. 2012 / fMRIPrep radius for a human head
FD_FLOOR_VOXEL_FRACTION = 0.1         # precision of the rigid motion estimate (fraction of a voxel)

# Adult whole-brain mass (g; ~ cm3, density ~ 1.04) of the species of EDNiX. Only ratios to the human value
# are used (r = 50 mm * (V / V_human) ** (1/3)), so the masses come, where possible, from one method (isotropic
# fractionator, fixed brains, Herculano-Houzel lab). (species: (mass in g, source)).
SPECIES_BRAIN_MASS = {
    'human':      (1508.91, 'Azevedo et al. 2009 J Comp Neurol 513:532, in Herculano-Houzel 2009 Front Hum Neurosci 3:31'),
    'chimpanzee': (381.7,   'Herndon et al. 1999 J Comp Neurol 409:567 (adults, Yerkes); to verify'),
    'baboon':     (170.0,   'APPROXIMATE (Papio anubis, no primary source verified): give fd_brain_volume_cm3'),
    'macaque':    (87.346,  'Herculano-Houzel et al. 2007 PNAS 104:3562, Table 1 (Macaca fascicularis)'),
    'marmoset':   (7.780,   'Herculano-Houzel et al. 2007 PNAS 104:3562, Table 1 (Callithrix jacchus)'),
    'mouselemur': (1.7,     'APPROXIMATE (Microcebus murinus ~1.7 g, no primary source verified)'),
    'dog':        (86.45,   'Jardim-Messeder et al. 2017 Front Neuroanat 11:118 (mean of a 58.4 g mixed-breed and '
                            'a 114.5 g golden retriever): give fd_brain_volume_cm3 for a known breed'),
    'cat':        (34.8,    'Jardim-Messeder et al. 2017 Front Neuroanat 11:118'),
    'pig':        (57.758,  'Kazu et al. 2014 Front Neuroanat 8:128 (Sus scrofa, young; adult domestic pigs are larger)'),
    'rat':        (1.802,   'Herculano-Houzel et al. 2006 PNAS 103:12138, Table 1 (Wistar)'),
    'mouse':      (0.416,   'Herculano-Houzel et al. 2006 PNAS 103:12138, Table 1 (Swiss)'),
    'bat':        (1.09,    'Kwiecinski 2006 Mammalian Species 801 (Phyllostomus discolor, n = 15)'),
}
SPECIES_BRAIN_VOLUME_CM3 = {k: v[0] for k, v in SPECIES_BRAIN_MASS.items()}
BRAIN_VOLUME_HUMAN_CM3 = SPECIES_BRAIN_VOLUME_CM3['human']


def fd_radius_mm(volume_mm3):
    """Radius (mm) for the rotations: 50 mm for a human brain, scaled by the cube root of the brain volume ratio."""
    return float(R_HUMAN_MM * (float(volume_mm3) / (BRAIN_VOLUME_HUMAN_CM3 * 1000.0)) ** (1.0 / 3.0))


def _is_auto(value):
    return value is None or str(value).strip().lower() in ('', 'auto', 'none', 'default')


def resolve_brain_volume(species, fd_brain_volume_cm3='auto', mask_volume_mm3=None, epi_volume_mm3=None):
    """
    Brain volume (mm3) used to convert the rotations to mm and to scale the threshold, and its source.

    Returns (volume_mm3, source) with source in 'user', 'species table', 'motion mask', 'mean EPI'.
    Raises ValueError when no volume is available.
    """
    if not _is_auto(fd_brain_volume_cm3):
        v = float(fd_brain_volume_cm3)
        if v <= 0:
            raise ValueError(f'fd_brain_volume_cm3 must be > 0 (got {fd_brain_volume_cm3})')
        return v * 1000.0, 'user'
    key = str(species).strip().lower().replace(' ', '').replace('_', '')
    if key in SPECIES_BRAIN_VOLUME_CM3:
        return SPECIES_BRAIN_VOLUME_CM3[key] * 1000.0, 'species table'
    if mask_volume_mm3 is not None and mask_volume_mm3 > 0:
        return float(mask_volume_mm3), 'motion mask'
    if epi_volume_mm3 is not None and epi_volume_mm3 > 0:
        return float(epi_volume_mm3), 'mean EPI'
    raise ValueError(f'no brain volume for species {species!r}: give fd_brain_volume_cm3 in the launcher')


def fd_threshold_mm(r_mm, voxel_min_mm, fd_threshold='auto', fd_level=FD_DEFAULT_LEVEL):
    """
    Censoring threshold (mm) and its source.

    fd_threshold 'auto': human threshold of fd_level ('strict' 0.2, 'medium' 0.3, 'loose' 0.5 mm) * r_mm / 50,
    not below FD_FLOOR_VOXEL_FRACTION * voxel_min_mm. A number: used as is (mm), whatever the species.
    """
    if not _is_auto(fd_threshold):
        thr = float(fd_threshold)
        if thr <= 0:
            raise ValueError(f'fd_threshold must be > 0 mm (got {fd_threshold})')
        return thr, 'user'
    level = str(fd_level).strip().lower()
    if level not in FD_LEVELS_HUMAN_MM:
        raise ValueError(f"fd_level must be one of {sorted(FD_LEVELS_HUMAN_MM)} (got {fd_level!r})")
    thr = FD_LEVELS_HUMAN_MM[level] * float(r_mm) / R_HUMAN_MM
    floor = FD_FLOOR_VOXEL_FRACTION * float(voxel_min_mm)
    if thr < floor:
        return floor, f'{level} level, raised to the floor of {FD_FLOOR_VOXEL_FRACTION} voxel'
    return thr, f'{level} level'


def framewise_displacement(motion_params, r_mm):
    """
    FD (mm) between consecutive volumes, shape (N_vols - 1,).

    motion_params : (N_vols, 6) array, columns dx dy dz (mm) rx ry rz (degrees).
    The rotations are converted to mm at the radius r_mm; FD is the sum of the absolute deltas (Power 2012).
    """
    mp = np.atleast_2d(np.asarray(motion_params, dtype=float))
    d = np.diff(mp, axis=0)
    trans_mm = np.abs(d[:, :3])
    rot_mm = np.abs(np.deg2rad(d[:, 3:])) * float(r_mm)
    return trans_mm.sum(axis=1) + rot_mm.sum(axis=1)


def censor_vector(fd, threshold, censor_prev=FD_CENSOR_PREV_DEFAULT):
    """
    AFNI censor vector (1 = keep, 0 = censor), shape (len(fd) + 1,), from the FD between consecutive volumes
    (shape (N_vols - 1,), as framewise_displacement). FD_t > threshold censors volume t (the one after the
    displacement); censor_prev=True also censors volume t - 1.
    """
    fd = np.asarray(fd, dtype=float)
    keep = np.ones(fd.size + 1, dtype=int)
    bad = np.where(fd > float(threshold))[0] + 1   # the derivative shifts the index by 1
    keep[bad] = 0
    if censor_prev:
        keep[bad - 1] = 0
    return keep


def write_fd_files(fd, info, fd_1d, fd_json):
    """
    Write the FD of step 1 (one value per volume, 0 for the first one) and the parameters of the censoring
    (threshold, radius, sources, rule), read back by the QC of step 12.
    """
    np.savetxt(fd_1d, np.concatenate([[0.0], np.asarray(fd, dtype=float)]), fmt='%.6f')
    with open(fd_json, 'w') as fh:
        json.dump({k: (float(v) if isinstance(v, (np.floating, np.integer)) else v) for k, v in info.items()},
                  fh, indent=2)


def read_fd_files(fd_1d, fd_json):
    """(fd array with a 0 for the first volume, info dict) written by write_fd_files, or (None, None)."""
    try:
        fd = np.atleast_1d(np.loadtxt(fd_1d))
        with open(fd_json) as fh:
            info = json.load(fh)
        return fd, info
    except (OSError, ValueError):
        return None, None


def run_exclusion(info, tr_s, max_censored_fraction=0.5, min_kept_minutes=5.0):
    """
    (excluded, reason) for a run from the FD file of step 1.

    A run is excluded when more than max_censored_fraction of its volumes are censored, or when it lasted
    at least min_kept_minutes but fewer than min_kept_minutes remain after censoring (Power et al. 2014,
    NeuroImage 84:320, ~5 min of clean data). A run shorter than min_kept_minutes by design is judged on
    the fraction only. None disables a criterion.
    """
    n_vol, n_cens = info.get('n_volumes'), info.get('n_censored')
    if not n_vol or n_cens is None:
        return False, ''
    frac = n_cens / float(n_vol)
    if max_censored_fraction is not None and frac > float(max_censored_fraction):
        return True, f'{100 * frac:.1f} % of the volumes censored (> {100 * float(max_censored_fraction):.0f} %)'
    if min_kept_minutes is not None and tr_s:
        total_min = n_vol * float(tr_s) / 60.0
        kept_min = (n_vol - n_cens) * float(tr_s) / 60.0
        if total_min >= float(min_kept_minutes) > kept_min:
            return True, f'{kept_min:.1f} min left after censoring (< {float(min_kept_minutes):g} min)'
    return False, ''


def header_scale_ratio(epi_volume_mm3, species):
    """
    Linear size ratio (header brain / table brain) = (V_EPI / V_table) ** (1/3), or None.

    V_EPI (voxels above 15 % of the mean EPI) includes skull and muscles: ~1.2 - 2 for a header in real mm.
    A value above HEADER_SCALE_WARN (or below 1 / HEADER_SCALE_WARN) means the voxel size of the header is
    not in real mm (e.g. x10 for small animals), so FD and every other size in mm are wrong.
    """
    key = str(species).strip().lower().replace(' ', '').replace('_', '')
    if key not in SPECIES_BRAIN_VOLUME_CM3 or not epi_volume_mm3:
        return None
    return float((epi_volume_mm3 / (SPECIES_BRAIN_VOLUME_CM3[key] * 1000.0)) ** (1.0 / 3.0))


HEADER_SCALE_WARN = 4.0
