"""
Figure 6 -- Multimodal, multi-species imaging approaches to build an intersectional brain function profile.

 Layout (Clément 2026-11-15, second macaque FDG dataset):
 a  group-mean brain ratio of FDG uptake (bratio) of the two human datasets (Merida = CERMEP-IDB-MRXFDG, static frame;
    Castrillon = simultaneous PET/MR, late frames 20-45 min) on the inflated human surface, one shared colour scale
    (Statistics/Group_PET: pet_group.run_group_mean + pet_surface.render_pet_surfaces, ribbon projection);
 b  (right of a) reproducibility of the human datasets: regional group means of one against the other (identity line;
    Pearson r, Lin's concordance, disattenuated r with the split-half reliabilities);
 c  group-mean bratio of the macaque datasets on the macaque surface, same scale as a;
 d  (right of c) the same agreement between the two macaque datasets (only when PET_DATASETS holds two macaques);
 e  regional bratio of every dataset (bars from 0 = the values of the maps), every subject as a dot; stars = difference
    of each human dataset with the macaque datasets pooled (permutation test, BH-FDR across regions within a dataset);
 f  regional difference human - macaque (mean of the human dataset means minus mean of the macaque dataset means, per
    homologous EDNiX region; sign human - macaque since 2026-12-02, Clément: the map is on a human brain) painted on
    the human atlas and surface, symmetric scale +/- DIFF_RANGE, same colour map as a and c (jet); only the regions
    significant in e (F_SIGNIFICANT, Clément 2026-11-23);
 g  (right of f) multimodal fingerprint of each species (radar): volume, positive coupling to the retrosplenial seed
    and FDG, each z-scored across the regions within each subject, mean +- SEM. PANEL_D = 'summary': heatmap + forest
    plot instead, full width.
 Supplementary Figure 17 (draw_supp_pair_differences, Clément 2026-12-02): the difference map of f for every pair of
    FDG datasets (each human vs each macaque dataset, and the two datasets of each species), same scale as f.
 Retired (section fdg_pairs, runnable by name; draw_supp_pairs): Pearson r between the regional profiles of pairs of
    subjects by class (same subject eyes open / closed, within a dataset, between the human datasets, human vs macaque).
Regions grouped by lobe in the order of the atlas sunburst of Figure 1 (Atlas_nomenclature.atlas_order), radars
counter-clockwise from the top as the sunburst, lobe colours of Figure 1 on the rim and under the bars.

Data, units and level conventions: multimodal_profiles.py, pet_datasets.py. Colours: species colour of the article
(paper_style.py); the datasets of a species differ by marker (paper_style.dataset_marker) and, for the bars, by hatching.
  figure6_stats()        every table and test (paper_stats.figure6, paper_stats.supp17)
  draw_figure6()         surface renders + the figure + its legend (paper_figures.figure6)
  pair_differences()     difference + test of every pair of FDG datasets (paper_stats.supp17)
  draw_supp_pair_differences()  Supplementary Figure 17 (paper_figures.supp17)
  draw_supp_pairs()      retired pair-similarity figure (paper_figures.fdg_pairs)
A second macaque dataset is added by one line in PET_DATASETS: c, d, e and f follow (with one macaque, d is left out).
"""
import os
import sys
import glob
import textwrap

opj = os.path.join
opb = os.path.basename
opd = os.path.dirname
MAIN_PATH = '/home/cgarin/PycharmProjects/EDNiX/'
sys.path.insert(1, MAIN_PATH)

import numpy as np
import pandas as pd
import nibabel as nib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from Paper.analysis.library import multimodal_profiles as MP
from Paper.analysis.library import pet_datasets as PD
from Tools.ednix_bids_tools import PAPER_RC
from Paper.analysis import paper_style as PS
from Plotting import Plot_interspecies_regional_profiles as PIRP

# ═══════════════════════════════════════════════════════════════════════════════════════════════════ CONFIG
ATLAS_LIB = opj(MAIN_PATH, 'Atlases_library')
ATLAS = 'EDNIxCSCLR'
LEVEL = 3                                   # hierarchy level (1-4, 1-based) of the Figure 4 connectivity fingerprints
                                            # (run_selection ATLAS_LEVEL=3) = volume 2 of the 4D atlases, the FC
                                            # matrices <atlas>_2_run_* of Figure_2_anat (CORR_ATLAS_LEVEL=2, 0-based)
CORTICAL_ONLY = False                       # False: every brain region of LEVEL (cortical + subcortical: striatum, thalamus...)
REGIONS = None                              # None: every region of LEVEL (see CORTICAL_ONLY) present in all modalities and
                                            # species (fingerprint names = label base names); or a list of names
SPECIES = ['Human', 'Macaque']              # order of the radars of d (conservation = SPECIES[0] vs SPECIES[1])
DESC = ('bratio', 'bratio-mean')            # static run / dynamic run (late-frame window SUV_window of the launcher)
OUT_DIR = '/scratch2/EDNiX/results/EDNiX_Figures/Figure_XX_multimodal'

# FDG datasets of panels a-c: (label, species, BIDS). Label = paper_style.DATASETS label (colour + marker).
PET_DATASETS = [
    ('Human_Merida', 'Human', '/scratch2/EDNiX/Human/BIDS_Merida'),
    ('Human_Castrillon', 'Human', '/scratch2/EDNiX/Human/BIDS_Castrillon'),
    ('Macaque_Tremblay', 'Macaque', '/scratch2/EDNiX/Macaque/BIDS_Tremblay'),
    ('Macaque_Garin', 'Macaque', '/scratch2/EDNiX/Macaque/BIDS_Macaque_FDG_Garin'),
]
SESSION_RULE = {'Macaque_Garin': 'first'}   # sessions kept before averaging: BIDS_Macaque_FDG_Garin = basal-forebrain
                                            # stimulation study (Pennington et al.), the later sessions follow electrode
                                            # implantation / stimulation -> baseline (earliest ses-YYYYMMDD) only
REFERENCE_SPECIES = 'Macaque'               # stars of e: each human dataset vs the datasets of this species pooled;
                                            # f: this species - the other one
POOLED = 'Macaque (pooled)'                 # label of the pooled reference in the tables
HUMAN_DATASETS = ('Human_Merida', 'Human_Castrillon')   # the pair of panel b
SESSION_PREFER = {'Human_Castrillon': 'open'}   # panel c, between-subject classes: ONE session per subject (eyes open,
                                            # as most resting PET); the other session gives the same-subject class

SOURCES = {
    'morphometry': {
        'Human': ['/scratch2/EDNiX/Human/BIDS_Merida',
                  '/scratch2/EDNiX/Human/BIDS_Castrillon', '/scratch2/EDNiX/Human/BIDS_Babayan'],
        'Macaque': ['/scratch2/EDNiX/Macaque/BIDS_Tremblay', '/scratch2/EDNiX/Macaque/BIDS_BenHamed',
                    '/scratch2/EDNiX/Macaque/BIDS_Zhu_Garin'],
    },
    'FC': {
        'Human': ['/scratch2/EDNiX/Human/BIDS_Castrillon',
                  '/scratch2/EDNiX/Human/BIDS_Babayan'],
        'Macaque': ['/scratch2/EDNiX/Macaque/BIDS_BenHamed', '/scratch2/EDNiX/Macaque/BIDS_Zhu_Garin',],
    },
    'metabolism': {                         # d: the two human FDG datasets pooled (first = map of fig6_energetic_cost)
        'Human': ['/scratch2/EDNiX/Human/BIDS_Merida', '/scratch2/EDNiX/Human/BIDS_Castrillon'],
        'Macaque': ['/scratch2/EDNiX/Macaque/BIDS_Tremblay', '/scratch2/EDNiX/Macaque/BIDS_Macaque_FDG_Garin'],
    },
}
FIT_KIND = 'correlation'
PANEL_D = 'radar'                           # 'radar': one multimodal fingerprint per species; 'summary': heatmap of the
                                            # profiles + conservation / superior-inferior forest plot (former c-d)
D_MODALITIES = ('morphometry', 'pos', 'metabolism')   # radar lines of d ('neg' ~ mirror of 'pos', r ~ -0.8: left out)
FC_SOURCE = 'sba'                           # connectivity of panel d: 'sba' = retrosplenial seed Q80/Q20 of the runs kept by the
                                            # Figure 4 selection (10 per dataset); 'matrix' = strength from the correlation matrices
SBA_INDEX = 'tails'                         # 'tails': positive / negative tail of the seed map in r units ('pos' / 'neg');
                                            # 'z': Q80 / Q20 standardised across regions (nearly identical profiles)
SBA_WHICH = 'selected'                      # 'selected' (kept runs) | 'all' (every run) for FC_SOURCE = 'sba'
FC_STRENGTH = 'positive'                    # 'positive' | 'absolute' | 'signed' (MP.STRENGTHS); the others go to the sensitivity sheet
MIN_VOXELS = 10                             # PET voxels per hemisphere label, every subject

# panel a
RUN_SURFACES = True                         # False: reuse the PNGs of a previous run
SURFACE_TEMPLATE = 'EDNiX'                  # `reference` of the PET launchers (pet/templates/EDNiX)
SPECIES_FRAGMENT = {'Human': 'atlas/mammals/primates/Human', 'Macaque': 'atlas/mammals/primates/Macaque'}
BRATIO_RANGE = None                         # (low, high) shared scale; None = 1st-99th percentile of all the maps
DIFF_RANGE = 0.2                            # +/- colour range of the difference maps (Clément 2026-11-05: -0.2..0.2,
                                            # saturated beyond); None = max |difference| over the regions
SURF_DIR = 'surfaces_figure6_jet'           # sub-folder of each group-mean result (renders of _shifted_map)
DIFF_DIR = 'Grp_PET_regional_difference_Human_minus_Macaque'   # in <bids>/Results/ of the first human dataset (new
#                                           folder with the new sign, 2026-12-02: no render of the old sign is reused)
PAIR_DIR = 'Grp_PET_regional_difference_{a}_minus_{b}'          # Supp. 17, in <bids>/Results/ of the host dataset
SUPP15_SIGNIFICANT = False                  # Supp. 17: False = every region painted (descriptive: with n = 2 macaques
#                                           (Tremblay) a pair test can hardly reach q < 0.05); True = q < ALPHA only, as f
F_WIDTH, G_GAP = 64.0, 1.5                  # f surface width (mm; was 52) and gap between the two radars of g (was 3):
#                                           larger brain, radars closer (Clément 2026-12-02)
G_SHORT_NAMES = True                        # g: Figure 4 abbreviations on the spokes (PFC, Motor, MT/IT/TP...); False:
#                                           full names wrapped (overlapped at print size, Clément 2026-12-02)
F_SIGNIFICANT = 'all'                       # regions painted in f (Clément 2026-11-23: significant differences only):
                                            # 'all' = BH q < ALPHA vs the pooled macaques (stars of e) in EVERY human
                                            # dataset, with the sign of the f difference; 'any' = in at least one human
                                            # dataset; None = every region

# statistics of panels a-c
TEST, N_PERM, ALPHA = 'permutation', 10000, 0.05

# colours of the article figures
from Paper.analysis.paper_style import SPECIES_COLORS  # noqa: E402

MM = 1 / 25.4
FIG_W = 183 * MM                            # Nature double column


def ds_name(label):
    """'Human_Castrillon' -> 'Human, Castrillon', 'Macaque_Garin' (BIDS_Macaque_FDG_Garin) -> 'Macaque, Garin' (figure
    text: the species and the modality are not repeated in the dataset name)."""
    sp = next((s for l_, s, _ in PET_DATASETS if l_ == label), None)
    if not sp:
        return label
    short = PS.dataset_short(label, sp)
    for pre in (f'{sp}_', 'FDG_'):
        short = short[len(pre):] if short.startswith(pre) else short
    return f'{sp}, {short}'


def ds_species(label):
    return next((s for l_, s, _ in PET_DATASETS if l_ == label), label.split('_')[0])


def ds_style(label):
    """(colour, marker, hatch): species colour, marker of paper_style, hatch for the second dataset of a species."""
    sp = ds_species(label)
    same = [l_ for l_, s, _ in PET_DATASETS if s == sp]
    return (SPECIES_COLORS.get(sp, 'black'), PS.dataset_marker(label, sp),
            '//////' if same.index(label) % 2 else None)


def macaque_datasets():
    """Labels of the datasets of REFERENCE_SPECIES, in the order of PET_DATASETS (c, d)."""
    return [l_ for l_, s_, _ in PET_DATASETS if s_ == REFERENCE_SPECIES]


def human_datasets():
    return [l_ for l_, s_, _ in PET_DATASETS if s_ != REFERENCE_SPECIES]


# ═════════════════════════════════════════════════════════════════════════════════════════════════ panel a
def session_keep_list(label, bids):
    """(subject, session) tuples of the sessions kept by SESSION_RULE[label] (None: every session), from the
    sub-*/ses-* folders of the BIDS directory; the same rule as PD.keep_sessions for the regional tables."""
    rule = SESSION_RULE.get(label)
    if rule is None:
        return None
    ses = pd.DataFrame([dict(subject=opb(opd(d))[4:], session=opb(d)[4:])
                        for d in sorted(glob.glob(opj(bids, 'sub-*', 'ses-*'))) if os.path.isdir(d)],
                       columns=['subject', 'session'])
    ses = PD.keep_sessions(ses, rule)
    return list(ses.itertuples(index=False, name=None))


def _group_mean(label, sp, bids):
    from Statistics.Group_PET import pet_group
    atlas_ednix = opj(ATLAS_LIB, SPECIES_FRAGMENT[sp], 'EDNiX')
    if RUN_SURFACES:
        return pet_group.run_group_mean(
            bids, SURFACE_TEMPLATE, 'bratio', rel_threshold=0,
            tissue_mask=opj(atlas_ednix, 'volumes', 'masks', sp + '_desc-Whole_Brain_Gray_mask.nii.gz'),
            background=opj(atlas_ednix, 'volumes', sp + '_space-acpc_desc-SS_T1w.nii.gz'),
            list_to_keep=session_keep_list(label, bids),
            output_suffix=f'ses-{SESSION_RULE[label]}' if label in SESSION_RULE else None)
    pat = f'Grp_PET_mean_desc-bratio*ses-{SESSION_RULE[label]}*' if label in SESSION_RULE else 'Grp_PET_mean_desc-bratio*'
    found = sorted(glob.glob(opj(bids, 'Results', pat, 'group-all_mean.nii.gz')))
    if not found:
        raise FileNotFoundError(f'{label}: no Results/{pat}/group-all_mean.nii.gz (RUN_SURFACES = True the first time)')
    out = os.path.dirname(found[0])
    return {'output_dir': out, 'maps': {'mean_all': found[0]}}


def _shifted_map(path, low, high, out_dir):
    """Copy of the map where low -> ~0 and high -> high - low (non-zero voxels only, clipped to the range); zero voxels
    stay 0 (= not displayed: outside the brain, or regions left out of f). Workbench JET256 is defined on [0, 1] only and
    niftotoWBsurface maps 0..pos_max (-pos-user 0 pos_max): rendering the shifted copy with pos_max = high - low gives
    exactly matplotlib 'jet' on [low, high], so one matplotlib colour bar describes the renders (before 2026-11-23 the
    renders spanned 0..high while the shared bar said low..high, and Workbench has no symmetric JET for f)."""
    img = nib.load(path)
    d = np.asarray(img.dataobj, float)
    keep = np.isfinite(d) & (d != 0)
    span = float(high - low)
    out = np.zeros(d.shape, np.float32)
    out[keep] = np.clip(d[keep] - low, span * 1e-4, span)
    os.makedirs(out_dir, exist_ok=True)
    dst = opj(out_dir, opb(path).replace('.nii.gz', '') + '_jet.nii.gz')
    nib.save(nib.Nifti1Image(out, img.affine), dst)
    return dst


def _render(result, key, sp, rng, out):
    """PNG of map `key` of a pet_group-like result on the surfaces of sp, colour map jet on rng = (low, high), no colour
    bar in the render (one shared matplotlib bar in the figure); or the PNG of a previous run."""
    stamp = opj(out, 'render_range.json')                 # colour range of the PNG in this folder (2026-12-02)
    if not RUN_SURFACES:
        found = sorted(glob.glob(opj(out, '*.png')))
        if found:
            import json
            old = json.load(open(stamp)) if os.path.isfile(stamp) else None
            if old is None or not np.allclose(old, rng, atol=5e-4):
                print(f'  [WARN] {out}: reused render drawn on range {old}, colour bar says {tuple(rng)} '
                      f'(RUN_SURFACES = True to redraw it)')
        return found[0] if found else None
    from Statistics.Group_PET import pet_surface
    from Tools import Load_EDNiX_requirement
    bids = result['bids']
    sing_wb = Load_EDNiX_requirement.load_requirement(MAIN_PATH, ATLAS_LIB, bids, 'yes')[4]
    atlas_ednix = opj(ATLAS_LIB, SPECIES_FRAGMENT[sp], 'EDNiX')
    shifted = {'output_dir': out, 'bids': bids,
               'maps': {'mean_all': _shifted_map(result['maps'][key], rng[0], rng[1], out)}}
    done = pet_surface.render_pet_surfaces(        # 'mean_all' = JET256, positive only, 0..high - low
        shifted, sp, ATLAS_LIB, SPECIES_FRAGMENT[sp], sing_wb,
        scene_template=opj(atlas_ednix, 'surfaces', 'Native_resol', sp + '_thickness.scene'),
        maps=['mean_all'], projection='ribbon', surface_type='inflated', output_dir=out,
        ranges={'mean_all': (0.0, rng[1] - rng[0])}, show_colorbar=False)
    if 'mean_all' not in done:
        return None
    import json
    with open(stamp, 'w') as fh:
        json.dump([float(rng[0]), float(rng[1])], fh)
    return done['mean_all'].replace('.dscalar.nii', '.png')


def difference_volume(mean_result, diff, sp, out_dir):
    """Regional difference (Series region -> human - macaque bratio) painted into the template atlas of the human
    dataset, on the grid and inside the mask (non-zero voxels) of its group-mean map. Returns the NIfTI path."""
    from Statistics.Group_PET import pet_group
    from Tools.atlas_labels import parse_label_file, get_atlas_label_path, find_species_path
    ref = nib.load(mean_result['maps']['mean_all'])
    m = np.asarray(ref.dataobj, float)
    images = pet_group.collect_images(mean_result['bids'], SURFACE_TEMPLATE, 'bratio')
    atlas_file = pet_group.template_files(images)['atlases'].get(ATLAS)
    if not atlas_file:
        raise FileNotFoundError(f'no {ATLAS} atlas next to the template-space PET images of {mean_result["bids"]}')
    label_df = parse_label_file(get_atlas_label_path(ATLAS_LIB, find_species_path(ATLAS_LIB, sp), ATLAS))
    img = PD.paint_regions(diff, atlas_file, LEVEL - 1, ref, label_df, mask=np.isfinite(m) & (m != 0))
    os.makedirs(out_dir, exist_ok=True)
    path = opj(out_dir, 'regional_difference.nii.gz')
    nib.save(img, path)
    return path


_MEANS = {}                                     # group-mean results of this run, shared by Figure 6 and Supp. 17


def _group_means():
    """{dataset: pet_group result + bids} of every dataset of PET_DATASETS, computed once per run (_MEANS)."""
    for label, sp, bids in PET_DATASETS:
        if label not in _MEANS:
            _MEANS[label] = dict(_group_mean(label, sp, bids), bids=bids)
    return {label: _MEANS[label] for label, _, _ in PET_DATASETS}


def surface_pngs(diffs=None):
    """Group mean bratio of every dataset of PET_DATASETS in its template space, rendered on the surfaces of its
    species with one shared scale, and (diffs = {'species': Series region -> human - macaque}) the regional difference
    painted on the atlas of the first human dataset and rendered on the human surface (symmetric scale).
    Returns ({dataset: png}, (low, high), {'species': png}, (-d, d))."""
    means = _group_means()
    rng = BRATIO_RANGE
    if rng is None:
        vals = []
        for m in means.values():
            d = np.asarray(nib.load(m['maps']['mean_all']).dataobj, float)
            vals.append(d[np.isfinite(d) & (d != 0)])
        v = np.concatenate(vals)
        rng = (float(np.percentile(v, 1)), float(np.percentile(v, 99)))
    pngs = {label: _render(means[label], 'mean_all', sp, rng, opj(means[label]['output_dir'], SURF_DIR))
            for label, sp, _ in PET_DATASETS}
    dpngs, drng = {}, None
    if diffs:
        dmax = DIFF_RANGE or float(max(np.nanmax(np.abs(s_.values)) for s_ in diffs.values()))
        drng = (-dmax, dmax)
        host = human_datasets()[0]
        sp, bids = next((s_, b_) for l_, s_, b_ in PET_DATASETS if l_ == host)
        out = opj(bids, 'Results', DIFF_DIR)
        for key, diff in diffs.items():
            if RUN_SURFACES:
                path = difference_volume(means[host], diff, sp, out)
                res = {'output_dir': out, 'bids': bids, 'maps': {'regional_difference': path}}
            else:
                res = {'output_dir': out, 'bids': bids, 'maps': {}}
            dpngs[key] = _render(res, 'regional_difference', sp, drng, opj(out, SURF_DIR))
    return pngs, rng, dpngs, drng


# ═════════════════════════════════════════════════════════════════════════════════════════════════ panel B
def select_regions(tables):
    """REGIONS, or every region of LEVEL found in the tables (cortical only if CORTICAL_ONLY) (Atlas_nomenclature order)."""
    if REGIONS:
        return list(REGIONS)
    names = pd.concat([t['region'] for t in tables.values()]).unique()
    return MP.cortical_regions(names, LEVEL) if CORTICAL_ONLY else MP.brain_regions(names, LEVEL)


def metabolism_stats(met, regions):
    """Subjects x regions bratio (regions present in every subject of both species) and the species comparison of
    Plot_interspecies_regional_profiles."""
    regions, cov = MP.complete_regions(met, regions, SPECIES, 'metabolism')
    if len(regions) < 3:
        raise ValueError(f'metabolism: only {len(regions)} region(s) with a value in every subject; see the coverage '
                         f'table (MIN_VOXELS = {MIN_VOXELS}, LEVEL = {LEVEL})')
    w = MP.subject_matrix(met, regions).reindex(SPECIES, level=0)
    stats = PIRP.compare_species(w, SPECIES[0], TEST, N_PERM)
    return w, stats, cov


# ═════════════════════════════════════════════════════════════════════════════════════ panels b-c (datasets)
def pooled_reference(w):
    """w with the datasets of REFERENCE_SPECIES merged under POOLED (subjects keep their dataset in the key)."""
    mac = set(macaque_datasets())
    idx = [(POOLED, f'{d}:{s_}') if d in mac else (d, s_) for d, s_ in w.index]
    out = w.copy()
    out.index = pd.MultiIndex.from_tuples(idx, names=w.index.names)
    return out


def species_difference(w):
    """Series region -> mean of the dataset means of the human (non-reference) species minus mean of the dataset means
    of REFERENCE_SPECIES (each dataset weighs once, whatever its n): f. Sign human - macaque since 2026-12-02 (was
    macaque - human): f is painted on the human brain, and it is the sign of the stars of e."""
    means = w.groupby(level=0, sort=False).mean()
    mac = [d for d in macaque_datasets() if d in means.index]
    hum = [d for d in human_datasets() if d in means.index]
    return means.loc[hum].mean() - means.loc[mac].mean()


def pet_dataset_stats(regions=None):
    """Every table of panels a-f from the ROI tables of PET_DATASETS:
      w          subjects (sessions averaged) x regions, index (dataset, subject)
      stats      each human dataset vs the macaque datasets pooled, per region (difference, Hedges g, P, BH q): e
      between    Castrillon vs Merida, per region (systematic difference between the human datasets)
      agree      agreement of the regional group means of the two human datasets: b
      agree_mac  the same for the two macaque datasets (None with one macaque): d
      species_diff  human - macaque per region (dataset means averaged within species): f
      pairs / ptest   pairwise subject-profile similarity and the label-permutation test (one session per subject)
      sessions   the session used for every subject in the pair classes."""
    df = PD.dataset_table(PET_DATASETS, ATLAS, LEVEL, DESC, MIN_VOXELS, sessions=False, session_rule=SESSION_RULE)
    dfs = PD.dataset_table(PET_DATASETS, ATLAS, LEVEL, DESC, MIN_VOXELS, sessions=True, session_rule=SESSION_RULE)
    labels = [l_ for l_, _, _ in PET_DATASETS]
    if regions is None:
        regions = select_regions({'metabolism': df})
    regions, cov = PD.complete_regions(dfs, regions, 'metabolism (datasets)')
    if len(regions) < 3:
        raise ValueError(f'metabolism: only {len(regions)} region(s) with a value in every session of every dataset')
    w = PD.dataset_matrix(df, regions, labels)
    stats = PD.compare_to_reference(pooled_reference(w), POOLED, TEST, N_PERM)
    a, b = HUMAN_DATASETS
    between = PD.compare_to_reference(w.loc[[a, b]], a, TEST, N_PERM)
    agree = PD.agreement(w, a, b)
    mac = [d for d in macaque_datasets() if d in w.index.get_level_values(0)]
    agree_mac = PD.agreement(w, mac[0], mac[1]) if len(mac) >= 2 else None
    ws = PD.session_matrix(dfs, regions, labels)
    one, chosen = PD.one_session(ws, SESSION_PREFER)
    multi = ws[[ds in SESSION_PREFER for ds in ws.index.get_level_values(0)]]
    pairs, ptest = PD.pair_similarity(one, multi, humans=HUMAN_DATASETS, reference=tuple(mac), n_perm=N_PERM)
    return dict(w=w, stats=stats, between=between, agree=agree, agree_mac=agree_mac,
                species_diff=species_difference(w), pairs=pairs, ptest=ptest, sessions=chosen, coverage=cov,
                regions=regions, labels=labels)


def significant_regions(pet, rule=None):
    """Regions of f kept by F_SIGNIFICANT (rule overrides it): the stars of e (each human dataset vs the pooled macaques,
    BH q < ALPHA) in every ('all') or at least one ('any') human dataset, with the same sign as the f difference
    (human - macaque = difference of the stats table, dataset - pooled macaques). None: every region."""
    rule = F_SIGNIFICANT if rule is None else rule
    diff = pet['species_diff']
    if not rule:
        return list(diff.index)
    st = pet['stats']
    st = st[st['dataset'].isin(human_datasets())].copy()
    st['ok'] = (st['q_fdr'] < ALPHA) & (np.sign(st['difference']) == np.sign(st['region'].map(diff)))
    per = st.groupby('region')['ok']
    keep = per.all() if rule == 'all' else per.any()
    return [r for r in diff.index if keep.get(r, False)]


def regional_differences(pet):
    """{'species': Series region -> human - macaque} (difference map of f), only the regions of significant_regions
    (the others are NaN -> 0 in the painted volume -> not displayed)."""
    d = pet['species_diff'].copy()
    d[~d.index.isin(significant_regions(pet))] = np.nan
    return {'species': d}


# ═════════════════════════════════════════════════════════════════════════════════ Supplementary Figure 17
def pair_list():
    """Every pair of FDG datasets as (a, b, host species), difference a - b painted on the surface of the host species:
    each human dataset minus each macaque dataset (sign of f), then, within each species, the second dataset of
    PET_DATASETS minus the first (Castrillon - Merida, Garin - Tremblay). 2 humans x 2 macaques: 6 pairs."""
    hum, mac = human_datasets(), macaque_datasets()
    out = [(h, m, ds_species(h)) for h in hum for m in mac]
    for grp in (hum, mac):
        out += [(grp[j], grp[i], ds_species(grp[i])) for i in range(len(grp)) for j in range(i + 1, len(grp))]
    return out


def pair_differences(pet):
    """Supp. 17: regional difference of the group means a - b of every pair of pair_list and the region-wise test of a
    vs b (TEST, N_PERM; BH-FDR across the regions, within the pair). Rows: pair, a, b, host, region, difference
    (= mean a - mean b), hedges_g, p, q_fdr, n_a, n_b."""
    w = pet['w']
    present = set(w.index.get_level_values(0))
    out = []
    for a, b, host in pair_list():
        if a not in present or b not in present:
            continue
        st = PD.compare_to_reference(w.loc[[a, b]], b, TEST, N_PERM)
        st = st[st['dataset'] == a]
        out.append(pd.DataFrame(dict(pair=f'{a} - {b}', a=a, b=b, host=host, region=st['region'].values,
                                     difference=st['difference'].values, hedges_g=st['hedges_g'].values,
                                     p=st['p'].values, q_fdr=st['q_fdr'].values, n_a=st['n_dataset'].values,
                                     n_b=st['n_ref'].values)))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=['pair', 'a', 'b', 'host', 'region', 'difference', 'hedges_g', 'p', 'q_fdr', 'n_a', 'n_b'])


def pair_pngs(pairs, drng):
    """One render per pair (difference a - b painted on the atlas of the first dataset of the host species, rendered on
    its surface, jet on drng = the scale of f), each in its own folder <bids>/Results/PAIR_DIR. {pair: png}."""
    means = _group_means() if RUN_SURFACES else {}
    out = {}
    for pair, g in pairs.groupby('pair', sort=False):
        host = g['host'].iloc[0]
        lab = next(l_ for l_, s_, _ in PET_DATASETS if s_ == host)
        bids = next(b_ for l_, _, b_ in PET_DATASETS if l_ == lab)
        diff = g.set_index('region')['difference'].copy()
        if SUPP15_SIGNIFICANT:
            diff[g.set_index('region')['q_fdr'] >= ALPHA] = np.nan
        d_out = opj(bids, 'Results', PAIR_DIR.format(a=g['a'].iloc[0], b=g['b'].iloc[0]))
        if RUN_SURFACES:
            path = difference_volume(means[lab], diff, host, d_out)
            res = {'output_dir': d_out, 'bids': bids, 'maps': {'regional_difference': path}}
        else:
            res = {'output_dir': d_out, 'bids': bids, 'maps': {}}
        out[pair] = _render(res, 'regional_difference', host, drng, opj(d_out, SURF_DIR))
    return out


def build_supp_pair_differences(pairs, pngs, drng):
    """Supp. 17 layout (183 mm): rows = human datasets x columns = macaque datasets (human - macaque, as f), then one
    row with the pair of each species; title = pair, n and the regions with q < ALPHA; one jet colour bar."""
    hum, mac = human_datasets(), macaque_datasets()
    cross = [[f'{h} - {m}' for m in mac] for h in hum]
    within = [p_ for p_ in pairs['pair'].unique() if p_ not in sum(cross, [])]
    grid = cross + [within[i:i + len(mac)] for i in range(0, len(within), max(1, len(mac)))]
    ncol = max(len(r) for r in grid)
    imgs = {k: (MP.autocrop(plt.imread(v)) if v and os.path.isfile(v) else None) for k, v in pngs.items()}
    aspect = max([im.shape[1] / im.shape[0] for im in imgs.values() if im is not None] or [2.3])
    W = FIG_W / MM
    L, R, GAP, title_h, row_gap = 4.0, 2.0, 6.0, 8.0, 3.0
    cw = (W - L - R - GAP * (ncol - 1)) / ncol
    hs = cw / aspect
    head = 5.0                                              # 'Human - macaque' / 'Within species' row headers
    H = 2 + head + len(cross) * (title_h + hs + row_gap) + head + (len(grid) - len(cross)) * (title_h + hs + row_gap) + 10
    by = {p_: g for p_, g in pairs.groupby('pair', sort=False)}
    letters = iter('abcdefghijkl')
    with plt.rc_context(PAPER_RC):
        fig = plt.figure(figsize=(FIG_W, H * MM))
        top = 2.0
        for i, row_ in enumerate(grid):
            if i == 0 or i == len(cross):
                fig.text(L / W, 1 - top / H, 'Human - Macaque' if i == 0 else 'Within species',
                         fontsize=7, fontweight='bold', va='top')
                top += head
            for j, pair in enumerate(row_):
                g = by.get(pair)
                if g is None:
                    continue
                a, b = g['a'].iloc[0], g['b'].iloc[0]
                nq = int((g['q_fdr'] < ALPHA).sum())
                title = (f'{ds_name(a)} (n = {int(g.n_a.iloc[0])}) - {ds_name(b)} (n = {int(g.n_b.iloc[0])})\n'
                         f'q < {ALPHA:g}: {nq}/{len(g)} regions')
                x = L + j * (cw + GAP)
                _surface_axes(fig, x, top + title_h, cw, hs, imgs.get(pair), title, '0.15', fontsize=5.5, bold=False)
                fig.text((x - 2.5) / W, 1 - (top + 1.0) / H, next(letters), fontsize=8, fontweight='bold', va='top')
            top += title_h + hs + row_gap
        if drng is not None:
            _colorbar(fig, W / 2 - 20, top + 0.5, 40, drng, 'bratio difference (first - second dataset)', 'jet')
        return fig


def supp_pair_differences_legend(pairs, drng):
    n_pairs = pairs['pair'].nunique()
    per = '; '.join(f'{ds_name(g.a.iloc[0])} - {ds_name(g.b.iloc[0])}: {int((g.q_fdr < ALPHA).sum())} of {len(g)}'
                    for _, g in pairs.groupby('pair', sort=False))
    return (f'Supplementary Figure 17 | Regional difference of FDG uptake for every pair of datasets. Difference of the '
            f'group-mean brain ratio (bratio) between the two datasets of each pair (first - second; {n_pairs} pairs; '
            f'homologous EDNiX regions of level {LEVEL}, sessions as in Figure 6), painted on the atlas and inflated '
            f'surface of the species of the first dataset. Top, each human dataset minus each macaque dataset (sign '
            f'and scale of Figure 6f); bottom, the two datasets of each species. '
            + ('Every region is shown (descriptive)' if not SUPP15_SIGNIFICANT else
               f'Only the regions with q < {ALPHA:g} are shown')
            + f'; colour scale {drng[0]:+.2f} to {drng[1]:+.2f} (jet, saturated beyond). Region-wise {TEST} test '
            f'between the two datasets, Benjamini-Hochberg across regions within each pair; regions with q < {ALPHA:g}: '
            f'{per}. With n = 2 macaques (Tremblay) the smallest attainable P is coarse and these tests have little '
            f'power.')


def draw_supp_pair_differences(pairs, pre, drng=None):
    """Supplementary Figure 17 (<pre>.png/.svg/.pdf, <pre>_legend.txt): difference maps of every pair of datasets."""
    os.makedirs(os.path.dirname(pre), exist_ok=True)
    if drng is None:                                    # the scale of f: DIFF_RANGE, else the largest |difference|
        dmax = DIFF_RANGE or float(np.nanmax(np.abs(pairs['difference'].values)))
        drng = (-dmax, dmax)
    fig = build_supp_pair_differences(pairs, pair_pngs(pairs, drng), drng)
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(f'{pre}.{ext}', dpi=300 if ext == 'png' else None, bbox_inches='tight')
    plt.close(fig)
    with open(pre + '_legend.txt', 'w') as f:
        f.write(textwrap.fill(supp_pair_differences_legend(pairs, drng), 110) + '\n')
    print(f'  [FIG] {pre}.png')
    return pre


PAIR_ORDER = ['same subject, other session', 'within {a}', 'within {b}', 'between human datasets', 'human vs macaque']


def _draw_bars(ax, w, stats, regions, fontsize=5.5):
    """Grouped bars (mean +- SEM, from 0), one per dataset of PET_DATASETS; dots = subjects (marker of the dataset);
    stars above the bar of each human dataset = its difference with the datasets of REFERENCE_SPECIES pooled (BH q)."""
    labels = [l_ for l_ in (x for x, _, _ in PET_DATASETS) if l_ in w.index.get_level_values(0)]
    nd = len(labels)
    bw = 0.8 / nd
    x = np.arange(len(regions))
    st = stats.set_index(['dataset', 'region'])
    rng = np.random.default_rng(0)
    top = float(np.nanmax(w.values)) * 1.16
    for i, lab in enumerate(labels):
        c, mk, hatch = ds_style(lab)
        d = w.loc[lab, regions]
        xs = x - 0.4 + bw * (i + 0.5)
        ax.bar(xs, d.mean().values, bw * 0.9, yerr=d.sem().values, color='white' if hatch else c, edgecolor=c,
               hatch=hatch, lw=0.6, error_kw=dict(lw=0.6, capsize=1.0, ecolor='0.15'),
               label=f'{ds_name(lab)} (n = {d.shape[0]})')
        for j, reg in enumerate(regions):
            v = d[reg].values
            ax.scatter(xs[j] + rng.uniform(-bw * 0.22, bw * 0.22, len(v)), v, s=3.5, marker=mk, facecolor=c,
                       edgecolors='white', linewidths=0.25, zorder=3)
            if ds_species(lab) != REFERENCE_SPECIES and (lab, reg) in st.index:
                s_ = PIRP._stars(st.loc[(lab, reg), 'q_fdr'], ALPHA)
                if s_:                   # one star per line above the bar of that dataset (never rotated)
                    ax.text(xs[j], top * 0.995, '\n'.join(s_), ha='center', va='top', fontsize=fontsize - 0.5,
                            color=PS.text_color(ds_species(lab)), linespacing=0.55)
    ax.axhline(1.0, color='k', lw=0.5, ls='--')
    ax.set_xticks(x)
    ax.set_xlim(-0.6, len(regions) - 0.4)
    ax.set_ylim(0, top)
    PIRP.draw_lobe_strip(ax, regions)
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(axis='y', labelsize=fontsize)


def _draw_agreement(ax, w, agree, regions, fontsize=5.5):
    """Regional group means of two datasets of one species (x: first, y: second; those of `agree`), SEM bars, lobe
    colours, identity line."""
    a, b = agree.iloc[0].dataset_a, agree.iloc[0].dataset_b
    ma, mb = w.loc[a, regions].mean(), w.loc[b, regions].mean()
    sa, sb = w.loc[a, regions].sem(), w.loc[b, regions].sem()
    cols = [c if c is not None else (0.5, 0.5, 0.5) for c in PIRP.lobe_colors(regions)]
    lo = float(min(ma.min() - sa.max(), mb.min() - sb.max())) - 0.03
    hi = float(max(ma.max() + sa.max(), mb.max() + sb.max())) + 0.03
    ax.plot([lo, hi], [lo, hi], color='0.5', lw=0.5, ls='--', zorder=0)
    ax.errorbar(ma, mb, xerr=sa, yerr=sb, fmt='none', ecolor='0.6', elinewidth=0.4, capsize=0, zorder=1)
    ax.scatter(ma, mb, s=10, c=cols, edgecolors='0.2', linewidths=0.3, zorder=2)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect('equal')
    ax.set_xlabel(f'{ds_name(a)} bratio', fontsize=fontsize + 0.5)
    ax.set_ylabel(f'{ds_name(b)} bratio', fontsize=fontsize + 0.5)
    ax.tick_params(labelsize=fontsize)
    ax.spines[['top', 'right']].set_visible(False)
    g = agree.iloc[0]
    ceil = (f"\nr / ceiling = {g.pearson_r_disattenuated:.2f}" if np.isfinite(g.pearson_r_disattenuated) else '')
    txt = (f"r = {g.pearson_r:.2f} [{g.pearson_r_ci_low:.2f}, {g.pearson_r_ci_high:.2f}]\n"
           f"CCC = {g.lin_ccc:.2f} [{g.lin_ccc_ci_low:.2f}, {g.lin_ccc_ci_high:.2f}]"
           f"{ceil}\n{int(g.n_regions)} regions")
    ax.text(0.03, 0.97, txt, transform=ax.transAxes, ha='left', va='top', fontsize=fontsize - 0.3, linespacing=1.25)


def _draw_pairs(ax, pairs, ptest, fontsize=5.5):
    """Pearson r between subject profiles by pair class (box: median, IQR; dots: pairs); the within - between test is
    written above the axes (it overlapped the human-macaque box inside them)."""
    a, b = HUMAN_DATASETS
    order = [c.format(a=a, b=b) for c in PAIR_ORDER]
    order = [c for c in order if (pairs.pair_class == c).any()]
    names = {f'within {a}': f'within\n{PS.dataset_short(a)}', f'within {b}': f'within\n{PS.dataset_short(b)}',
             'same subject, other session': f'same subject\n{PS.dataset_short(b)}\nopen/closed',
             'between human datasets': f'{PS.dataset_short(a)}\nvs {PS.dataset_short(b)}',
             'human vs macaque': 'human\nvs macaque'}
    colour = {c: SPECIES_COLORS['Macaque'] if c == 'human vs macaque' else SPECIES_COLORS['Human'] for c in order}
    rng = np.random.default_rng(1)
    data = [pairs.loc[pairs.pair_class == c, 'r'].values for c in order]
    bp = ax.boxplot(data, positions=range(len(order)), widths=0.55, showfliers=False, patch_artist=True,
                    medianprops=dict(color='black', lw=0.8), boxprops=dict(lw=0.5), whiskerprops=dict(lw=0.5),
                    capprops=dict(lw=0.5))
    for patch in bp['boxes']:
        patch.set_facecolor('white')
        patch.set_edgecolor('0.2')
    for k, (c, v) in enumerate(zip(order, data)):
        sub = v if len(v) <= 400 else rng.choice(v, 400, replace=False)      # dots: at most 400 pairs per class
        ax.scatter(k + rng.uniform(-0.2, 0.2, len(sub)), sub, s=1.5, color=colour[c], alpha=0.45, lw=0, zorder=0)
        ax.text(k, 1.005, f'{len(v)}', ha='center', va='bottom', fontsize=fontsize - 1, color='0.35',
                transform=ax.get_xaxis_transform())
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([names.get(c, c) for c in order], fontsize=fontsize - 0.3)
    ax.set_ylabel('profile similarity between\nsubjects (Pearson r)', fontsize=fontsize + 0.5)
    ax.tick_params(axis='y', labelsize=fontsize)
    ax.spines[['top', 'right']].set_visible(False)
    if len(ptest):
        t = ptest.iloc[0]
        ax.set_title(f'within - between human datasets: {t.statistic:+.3f}, P = {t.p_permutation:.2g} '
                     f'(label permutation)', fontsize=fontsize, color='0.2', loc='left', pad=9)


def _g_name(region, width=13):
    """Spoke name of g: Figure 4 abbreviation (G_SHORT_NAMES) or the full name wrapped."""
    return MP.radar_short(region, width) if G_SHORT_NAMES else MP.radar_name(region, width)


def _draw_radars(fig, x0, x1, top, d, lab_w, lab_h, title_h, prof_c, regions_c, summ, fs_lab):
    """g: one multimodal radar per species (D_MODALITIES), side by side and centred between x0 and x1 (mm), the species
    name just above its region names, and right below them one legend line per modality with its cross-species
    Spearman r [95% CI] (* Holm P < 0.05); n and units: figure legend."""
    mods_present = [m for m in D_MODALITIES if all(m in prof_c[sp] for sp in SPECIES[:2])]
    rmax = max(np.nanmax(np.abs(prof_c[sp][m].reindex(columns=regions_c).mean().values))
               for sp in SPECIES[:2] for m in mods_present)
    rmax = float(np.ceil(rmax * 1.2 * 2) / 2)
    gap = G_GAP                                                 # mm between the region names of the two radars
    mid = (x0 + x1) / 2
    xs = (mid - gap / 2 - lab_w - d, mid + gap / 2 + lab_w)
    top_lines = _g_name(regions_c[0], 13).count('\n') + 1
    for xr, sp in zip(xs, SPECIES[:2]):
        ax = _axes_mm(fig, xr, top + title_h + lab_h, d, d, projection='polar')
        MP.draw_radar(ax, {m: prof_c[sp][m] for m in mods_present}, regions_c, sp,
                      SPECIES_COLORS.get(sp, 'black'), fontsize=fs_lab, rlim=(-rmax, rmax), width=13, namer=_g_name)
        ax.set_title(sp, fontsize=fs_lab + 2, color=SPECIES_COLORS.get(sp, 'black'), fontweight='bold',
                     pad=1 + 1.2 * fs_lab * top_lines)      # just above the top region name
        ax.set_yticks([-rmax / 2, 0, rmax / 2])
        ax.set_yticklabels([f'{-rmax / 2:g}', '0', f'{rmax / 2:g}'], fontsize=fs_lab - 0.5, color='0.4')
        ax.set_rlabel_position(180 / len(regions_c))
    short = {'morphometry': 'volume', 'pos': 'positive coupling', 'neg': 'negative coupling',
             'metabolism': 'FDG (bratio)', 'FC': 'connectivity strength'}
    cons = {}
    if summ is not None and len(summ):
        c = summ[summ.analysis == 'conservation'].set_index('modality')
        cons = {m: c.loc[m] for m in mods_present if m in c.index}
    labels_ = []
    for m in mods_present:
        s_ = short.get(m, m)
        if m in cons:
            r = cons[m]
            s_ += (f'   {SPECIES[0]}-{SPECIES[1]} r = {r.r:+.2f} [{r.ci_low:+.2f}, {r.ci_high:+.2f}]'
                   + (' *' if r.p_holm < 0.05 else ''))
        labels_.append(s_)
    axl = _axes_mm(fig, x0, top + title_h + 2 * lab_h + d - 1, x1 - x0, 9)
    axl.axis('off')
    handles = [plt.Line2D([], [], color=MP.MODALITY_COLORS[m], lw=1.4, ls=MP.MODALITY_LINESTYLE[m])
               for m in mods_present]
    axl.legend(handles, labels_, loc='upper center', ncol=1, fontsize=5.5, frameon=False, handlelength=2.6,
               borderaxespad=0, labelspacing=0.3)


def _axes_mm(fig, x, top, w, h, **kw):
    """Axes at x mm from the left and `top` mm from the top of the figure, w x h mm."""
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H], **kw)


def _text_mm(fig, texts, fontsize):
    """Width (mm) of the widest of `texts` at `fontsize` (multi-line texts allowed)."""
    r = fig.canvas.get_renderer()
    w = 0.0
    for t in texts:
        a = fig.text(0, 0, t, fontsize=fontsize)
        w = max(w, a.get_window_extent(r).width / fig.dpi / MM)
        a.remove()
    return w


def _panel_c_summary(fig, W, L, top, h, prof_c, regions_c, summ, si):
    """Left: heatmap (regions x [volume, + coupling, - coupling, FDG, superior-inferior position] per species,
    z of the mean profile); right: forest plot of the Spearman r (95 % CI over regions; filled = Holm P < 0.05):
    cross-species conservation of each modality, and relation of each modality to the superior-inferior position."""
    from matplotlib.colors import TwoSlopeNorm
    species = SPECIES[:2]
    mods = [m for m in MP.SUMMARY_MODALITIES if all(m in prof_c[sp] for sp in species)]
    short = {'morphometry': 'volume', 'pos': '+ coupling', 'neg': '- coupling', 'metabolism': 'FDG'}
    cols, heads = [], []
    for k, sp in enumerate(species):
        for m in mods:
            z = prof_c[sp][m].reindex(columns=regions_c).mean().values
            cols.append(z)
            heads.append((sp, short[m]))
        if si is not None:
            v = si[si.species == sp].set_index('region')['si'].reindex(regions_c).values * 2
            cols.append(v)
            heads.append((sp, 'S-I'))
        if k == 0:
            cols.append(np.full(len(regions_c), np.nan))
            heads.append(('', ''))
    mat = np.vstack(cols).T
    lab_w = 40.0
    ax = _axes_mm(fig, L + lab_w, top + 13, 70.0, h - 13)
    ax.imshow(mat, aspect='auto', cmap='RdBu_r', norm=TwoSlopeNorm(0, -2, 2), interpolation='nearest')
    ax.set_yticks(range(len(regions_c)))
    ax.set_yticklabels([MP.radar_name(r, 60).replace('\n', ' ') for r in regions_c], fontsize=5)
    ax.set_xticks(range(len(heads)))
    ax.set_xticklabels([h_[1] for h_ in heads], rotation=60, ha='left', rotation_mode='anchor', fontsize=5)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp_ in ('top', 'right', 'left', 'bottom'):
        ax.spines[sp_].set_visible(False)
    n1 = len(mods) + (1 if si is not None else 0)
    for k, sp in enumerate(species):
        x0 = k * (n1 + 1)
        fig.text((L + lab_w + 70.0 * (x0 + n1 / 2) / len(heads)) / W,
                 1 - (top - 0.5) / (fig.get_figheight() / MM), sp, ha='center', va='top', fontsize=7,
                 fontweight='bold', color=SPECIES_COLORS.get(sp, 'black'))
    # forest plot
    fx = L + lab_w + 70.0 + 28.0
    axf = _axes_mm(fig, fx, top + 13, W - fx - 4, h - 13)
    rows = summ.reset_index(drop=True)
    y = np.arange(len(rows))[::-1].astype(float)
    # gaps between analyses / species
    gap = np.cumsum([0] + [0.8 if (rows.loc[i, 'analysis'], rows.loc[i, 'species']) != (rows.loc[i - 1, 'analysis'], rows.loc[i - 1, 'species']) else 0.0 for i in range(1, len(rows))])
    y = y - gap
    for yi, r in zip(y, rows.itertuples()):
        col = MP.MODALITY_COLORS[r.modality]
        axf.plot([r.ci_low, r.ci_high], [yi, yi], color=col, lw=1.0)
        axf.plot(r.r, yi, 'o', ms=3.2, color=col, mfc=col if r.p_holm < 0.05 else 'white', mew=0.8)
    axf.axvline(0, color='0.3', lw=0.5)
    axf.set_xlim(-1.05, 1.05)
    axf.set_yticks(y)
    axf.set_yticklabels([f'{short[r.modality]}' for r in rows.itertuples()], fontsize=5)
    axf.set_xlabel('Spearman r [95% CI over regions]\nfilled: Holm P < 0.05', fontsize=5.5)
    axf.tick_params(labelsize=5)
    for sp_ in ('top', 'right'):
        axf.spines[sp_].set_visible(False)
    last = None
    for yi, r in zip(y, rows.itertuples()):
        key = (r.analysis, r.species)
        if key != last:
            axf.text(1.07, yi, ('conservation: ' if r.analysis == 'conservation' else 'vs S-I position: ') + r.species,
                     fontsize=5, va='center', ha='left', clip_on=False, color='0.2')
            last = key


def _surface_axes(fig, x, top, w, h, img, title, colour, fontsize=7, bold=True):
    ax = _axes_mm(fig, x, top, w, h)
    ax.axis('off')
    if img is not None:
        ax.imshow(img, aspect='auto')
    else:
        ax.text(0.5, 0.5, 'surface not rendered', ha='center', va='center', fontsize=6, color='0.4',
                transform=ax.transAxes)
    ax.annotate(title, xy=(0.5, 1.0), xycoords='axes fraction', xytext=(0, 7), textcoords='offset points',
                ha='center', va='bottom', fontsize=fontsize, fontweight='bold' if bold else 'normal', color=colour)
    return ax


def _colorbar(fig, x, top, w, rng, label, cmap, fontsize=5.5):
    """Horizontal colour bar (w mm wide, 1.6 mm high) at x mm, `top` mm from the top."""
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    ax = _axes_mm(fig, x, top, w, 1.6)
    cb = fig.colorbar(ScalarMappable(Normalize(*rng), cmap), cax=ax, orientation='horizontal')
    cb.set_ticks([rng[0], (rng[0] + rng[1]) / 2, rng[1]])
    cb.set_ticklabels([f'{v:.2f}' for v in (rng[0], (rng[0] + rng[1]) / 2, rng[1])])   # 2 decimals (was 4)
    cb.ax.tick_params(labelsize=fontsize - 0.5, length=1.5, pad=1)
    cb.outline.set_linewidth(0.4)
    cb.set_label(label, fontsize=fontsize, labelpad=1)
    return ax


def build_figure(pngs, rng, pet, prof_c, regions_c, summ=None, si=None, dpngs=None, drng=None):
    """Clément 2026-11-15 layout, compacted 2026-11-23 (Nature double column, FIG_W wide; positions in mm, height from
    the content):
      a  group-mean surfaces of the two human datasets          b  agreement of their regional means (right of a)
      c  group-mean surfaces of the macaque datasets            d  agreement of the two macaque datasets (right of c)
         one shared jet colour bar for a and c, under c (the renders carry none)
      e  regional bratio of every dataset (bars)
      f  human - macaque regional difference on the human surface (significant regions only, jet, own colour bar)
      g  multimodal radars (right of f)
    With one macaque dataset, c holds one surface and d is left out. The pairwise subject similarity is Supplementary
    Figure 15 (draw_supp_pairs). PANEL_D = 'summary': heatmap + forest plot under f instead of the radars."""
    dpngs = dpngs or {}
    w, regions = pet['w'], pet['regions']
    humans, macs = human_datasets()[:2], macaque_datasets()[:2]
    present = set(w.index.get_level_values(0))
    with plt.rc_context(PAPER_RC):
        imgs = {k: (MP.autocrop(plt.imread(p)) if p and os.path.isfile(p) else None)
                for k, p in list(pngs.items()) + [(('diff', k), v) for k, v in dpngs.items()]}
        aspect = max([im.shape[1] / im.shape[0] for im in imgs.values() if im is not None] or [2.0])
        W = FIG_W / MM
        L, R, GAP = 6.0, 1.5, 3.0
        fs_lab = 5.0
        names_c = [_g_name(r, 13) for r in regions_c]
        fig = plt.figure(figsize=(FIG_W, 1.0))
        lab_w = _text_mm(fig, names_c, fs_lab) + 2.0
        pt = 25.4 / 72
        lab_h = max(n.count('\n') + 1 for n in names_c) * fs_lab * 1.2 * pt + 2.5
        title_h = (fs_lab + 2) * 1.25 * pt + 2
        names_b = [MP.short_name(r, 30) for r in regions]
        b_lab = _text_mm(fig, [n.split('\n')[0] for n in names_b], 5.5) * np.sin(np.radians(40)) + 4
        plt.close(fig)

        # rows 1-2: two surfaces + a square scatter on the right (same geometry for humans and macaques); the scatter
        # is no taller than needed so that the surfaces fill the row (2026-11-23: 36 -> 30 mm, gaps reduced)
        sc_side, sc_lab_w, sc_gap = 30.0, 11.0, 7.0             # scatter side, room for its y label, gap before it
        title_s, xlab_s = 5.0, 7.5                              # surface title above, scatter x label below
        cw = (W - L - R - sc_side - sc_lab_w - GAP - sc_gap) / 2
        hs = cw / aspect
        content = max(hs, sc_side)
        row_h = title_s + content + xlab_s
        dy = max(0.0, (content - hs) / 2)                       # surfaces centred on the height of the scatter
        top_a = 4.0
        top_c = top_a + row_h + 1.0
        two_mac = len(macs) >= 2 and pet.get('agree_mac') is not None
        # shared colour bar of a and c, under the macaque surfaces; e starts below whichever ends last
        cb_top = top_c + title_s + dy + hs + 1.5
        cb_bottom = cb_top + 1.6 + 5.0                          # bar + tick labels + label
        top_e = max(top_c + row_h, cb_bottom) + 6.0             # 6 mm: legend of e above the bars
        hb = 34.0
        # row 4: f (surface + colour bar) and the radars
        top_f = top_e + hb + b_lab + 3
        wf = F_WIDTH
        d = float(min(38.0, (W - R - L - wf - 4.0 - G_GAP) / 2 - 2 * lab_w))
        if d < 24.0:                                            # long region names: give the radars room from f
            wf -= min(12.0, 2 * (24.0 - d))
            d = float(min(38.0, (W - R - L - wf - 4.0 - G_GAP) / 2 - 2 * lab_w))
        hf = wf / aspect
        f_extra = 9.0                                           # colour bar of f + its label
        x_rad = L + wf + 4.0
        summary = PANEL_D == 'summary' and summ is not None
        if summary:
            hh = 3.0 * len(regions_c) + 22.0
            H = top_f + 6 + hf + f_extra + 3 + hh + 4
        else:
            H = top_f + max(6 + hf + f_extra, title_h + 2 * lab_h + d + 10)
        fig = plt.figure(figsize=(FIG_W, H * MM))

        def n_of(lab):
            return w.loc[lab].shape[0] if lab in present else 0

        def row(labels, top, agree):
            for k, lab in enumerate(labels):
                _surface_axes(fig, L + k * (cw + GAP), top + title_s + dy, cw, hs, imgs.get(lab),
                              f'{ds_name(lab)} (n = {n_of(lab)})', PS.text_color(ds_species(lab)))
            if agree is None:
                return None
            xs = L + 2 * cw + GAP + sc_gap + sc_lab_w
            ax = _axes_mm(fig, xs, top + title_s, sc_side, sc_side)
            _draw_agreement(ax, w, agree, regions)
            return xs - sc_lab_w

        xb = row(humans, top_a, pet['agree'])
        xd = row(macs, top_c, pet['agree_mac'] if two_mac else None)
        # one colour bar for a and c (the renders are jet on rng, see _shifted_map), centred under the macaque row
        n_mac = max(1, len([m for m in macs if m in pngs]))
        x_mid = L + (n_mac * cw + (n_mac - 1) * GAP) / 2
        _colorbar(fig, x_mid - 20, cb_top, 40, rng, 'FDG brain ratio (a, c)', 'jet')
        # e
        axe = _axes_mm(fig, L + 6, top_e, W - L - 6 - R, hb)
        _draw_bars(axe, w, pet['stats'], regions)
        axe.set_ylabel('bratio (ratio to\nwhole-brain mean)', fontsize=6)
        axe.set_xticklabels(names_b, rotation=40, ha='right', rotation_mode='anchor', fontsize=5.5)
        axe.legend(fontsize=5.5, frameon=False, ncol=min(4, len(PET_DATASETS)), loc='lower right',
                   bbox_to_anchor=(1, 1.0), columnspacing=1.0, handlelength=1.4)
        # f, centred on the height of the radars
        fy = top_f + 6 + (0.0 if summary else max(0.0, (title_h + 2 * lab_h + d - 6 - hf - f_extra) / 2))
        n_sig, n_all = len(significant_regions(pet)), len(pet['species_diff'])
        f_title = f'{SPECIES[0]} - {REFERENCE_SPECIES}'
        if F_SIGNIFICANT:
            f_title += f'\n(q < {ALPHA:g}, {n_sig}/{n_all} regions)'
        _surface_axes(fig, L, fy, wf, hf, imgs.get(('diff', 'species')), f_title, '0.15', fontsize=6.5, bold=True)
        if drng is not None:
            _colorbar(fig, L + wf / 2 - 15, fy + hf + 1.5, 30, drng, 'bratio difference (f)', 'jet')
        # g
        if summary:
            _panel_c_summary(fig, W, L, top_f + 6 + hf + f_extra + 5, hh - 6, prof_c, regions_c, summ, si)
            top_g = top_f + 6 + hf + f_extra + 3
            xg = 1
        else:
            _draw_radars(fig, x_rad, W - R, top_f, d, lab_w, lab_h, title_h, prof_c, regions_c, summ, fs_lab)
            top_g, xg = top_f, x_rad - 2
        letters = [('a', 1, top_a), ('b', xb, top_a), ('c', 1, top_c)]
        if xd is not None:
            letters.append(('d', xd, top_c))
        letters += [('e', 1, top_e - 6), ('f', 1, top_f), ('g', xg, top_g)]
        for i, (_, x, top) in enumerate(letters):            # letters follow the panels actually drawn
            fig.text(x / W, 1 - top / H, 'abcdefg'[i], fontsize=8, fontweight='bold', va='top')
        return fig


def draw_supp_pairs(pet, pre):
    """Retired supplementary figure (section fdg_pairs): Pearson r between the regional FDG profiles of pairs of subjects, by class
    (<pre>.png/.svg/.pdf and <pre>_legend.txt)."""
    os.makedirs(os.path.dirname(pre), exist_ok=True)
    with plt.rc_context(PAPER_RC):
        fig = plt.figure(figsize=(120 * MM, 62 * MM))
        ax = _axes_mm(fig, 16, 9, 100, 40)
        _draw_pairs(ax, pet['pairs'], pet['ptest'])
        for ext in ('png', 'svg', 'pdf'):
            fig.savefig(f'{pre}.{ext}', dpi=300 if ext == 'png' else None, bbox_inches='tight')
        plt.close(fig)
    with open(pre + '_legend.txt', 'w') as f:
        f.write(textwrap.fill(supp_pairs_legend(pet), 110) + '\n')
    print(f'  [FIG] {pre}.png')
    return pre


def supp_pairs_legend(pet):
    a, b = HUMAN_DATASETS
    t = pet['ptest'].iloc[0] if len(pet['ptest']) else None
    return (
        f'Supplementary Figure (retired) | Similarity of the regional FDG profiles between subjects. Pearson r between the '
        f'regional bratio profiles (EDNiX level {LEVEL}, {len(pet["regions"])} regions) of pairs of subjects, by '
        f'class: the same {ds_name(b)} subject in its two sessions (eyes open vs eyes closed), two subjects of the same '
        f'dataset, one subject of each human dataset, a human and a macaque. One session per subject in the '
        f'between-subject classes ({ds_name(b)}: eyes open), so that every profile has the same noise. Box, median and '
        f'interquartile range; whiskers, 1.5 IQR; dots, pairs (at most 400 per class drawn); number of pairs above. '
        + (f'Mean within-dataset minus between-dataset r = {t.statistic:+.3f}, P = {t.p_permutation:.2g} (permutation '
           f'of the dataset labels of the {int(t.n_subjects)} human subjects, {int(t.n_perm)} permutations; pairs share '
           f'subjects, so only a label permutation gives a valid P).' if t is not None else ''))


def _agree_sentence(g):
    ceil = (f'; split-half reliabilities {g.reliability_a:.2f} and {g.reliability_b:.2f} (Spearman-Brown), '
            f'disattenuated r = {g.pearson_r_disattenuated:.2f}' if np.isfinite(g.pearson_r_disattenuated) else '')
    return (f'Pearson r = {g.pearson_r:.2f} [{g.pearson_r_ci_low:.2f}, {g.pearson_r_ci_high:.2f}], Lin concordance '
            f'CCC = {g.lin_ccc:.2f} [{g.lin_ccc_ci_low:.2f}, {g.lin_ccc_ci_high:.2f}] (95% CI, bootstrap of the '
            f'subjects){ceil}')


def legend_text(pet, prof_c, regions_c, rng, cmc, summ=None, drng=None):
    w, st = pet['w'], pet['stats']
    labels = [l_ for l_ in pet['labels'] if l_ in w.index.get_level_values(0)]
    n = {l_: w.loc[l_].shape[0] for l_ in labels}
    nc = {sp: {m: len(v) for m, v in prof_c[sp].items()} for sp in SPECIES}
    a, b = HUMAN_DATASETS
    macs = [l_ for l_ in macaque_datasets() if l_ in labels]
    two = pet.get('agree_mac') is not None
    nsig = {d_: int((gg.q_fdr < ALPHA).sum()) for d_, gg in st.groupby('dataset', sort=False)}
    hatched = [l_ for l_ in labels if ds_style(l_)[2]]
    mac_txt = ' and '.join(f'{ds_name(m)} n = {n.get(m, 0)}' for m in macs)
    L_ = iter('abcdefg')
    la, lb, lc = next(L_), next(L_), next(L_)
    ld = next(L_) if two else None
    le, lf, lg = next(L_), next(L_), next(L_)
    txt = (
        f'Figure 6 | Multimodal, multi-species imaging approaches to build an intersectional brain function profile. '
        f'{la}, Group-mean [18F]FDG brain ratio (bratio: regional activity / mean activity of the brain, proportional '
        f'scaling) of the two human datasets projected on the inflated human cortical surface (ribbon-constrained '
        f'mapping; {ds_name(a)} n = {n.get(a, 0)}, static 10-min frame; {ds_name(b)} n = {n.get(b, 0)}, simultaneous '
        f'PET/MR, mean of the 20-45 min frames, eyes-open and eyes-closed sessions averaged); colour scale '
        f'{rng[0]:.2f}-{rng[1]:.2f} (jet; 1st-99th percentile of the maps, saturated beyond), shared by {la} and {lc}. '
        f'{lb}, Reproducibility across human datasets: regional group means of {ds_name(a)} vs {ds_name(b)} (EDNiX level '
        f'{LEVEL}, {len(pet["regions"])} regions; dot colour, lobe of Figure 1; bars, SEM; dashed, identity): '
        f'{_agree_sentence(pet["agree"].iloc[0])}. Similarity between individual profiles: Supplementary Figure 17. '
        f'{lc}, Group-mean bratio of the macaque dataset{"s" if len(macs) > 1 else ""} ({mac_txt}) on the macaque '
        f'surface, same scale as {la}. '
        + (f'{ld}, Reproducibility across macaque datasets, as {lb}: {_agree_sentence(pet["agree_mac"].iloc[0])}'
           + ('' if np.isfinite(pet['agree_mac'].iloc[0].pearson_r_disattenuated) else
              ' (split-half reliability not defined: fewer than 4 animals in a dataset)') + '. '
           if two else '')
        + f'{le}, Regional bratio of every dataset (bilateral: valid-voxel-weighted mean of the left and right labels, '
        f'native PET space; regions with a value in every session). Bars, mean +- SEM'
        + (f' (hatched: {", ".join(ds_name(h) for h in hatched)})' if hatched else '')
        + f'; dots, subjects; dashed line, whole-brain mean (1). Stars above the bar of each human dataset, {TEST} test '
        f'vs the macaque datasets pooled, Benjamini-Hochberg q < {ALPHA} (*), < {ALPHA / 5:g} (**), < {ALPHA / 50:g} '
        f'(***) across regions within a dataset (' + ', '.join(f'{ds_name(d_)} {k} significant'
                                                           for d_, k in nsig.items()) + '); with '
        f'{sum(n.get(m, 0) for m in macs)} macaques the test is coarse and the difference descriptive. '
        f'{lf}, Regional difference {SPECIES[0].lower()} - {REFERENCE_SPECIES.lower()} (mean of the dataset means of '
        f'each species, each dataset weighted once; homologous EDNiX regions of level {LEVEL}) painted on the human atlas '
        f'and surface' + (f', colour scale {drng[0]:+.2f} to {drng[1]:+.2f} (jet, as {la} and {lc}; saturated beyond)'
                          if drng else '')
        + (f'; only the regions where every human dataset differs from the pooled macaques in {le} (q < {ALPHA:g}, same '
           f'sign) are shown ({len(significant_regions(pet))} of {len(pet["species_diff"])}), the others in grey'
           if F_SIGNIFICANT == 'all' else
           f'; only the regions where at least one human dataset differs from the pooled macaques in {le} '
           f'(q < {ALPHA:g}, same sign) are shown ({len(significant_regions(pet))} of {len(pet["species_diff"])})'
           if F_SIGNIFICANT == 'any' else '') + '. '
        f'{lg}, Multimodal fingerprint of each species (level {LEVEL}, {len(regions_c)} regions): volume (% of brain '
        f'volume), positive coupling to the retrosplenial seed (regional 80th percentile of the seed correlation map, '
        + ('runs kept by the final round of the run selection of Figure 4' if SBA_WHICH == 'selected' else 'all runs') +
        f') and FDG (bratio, the datasets of each species pooled), each z-scored across regions within subject, mean '
        f'+- SEM (radial axis, z); lobe colours on the rim. n: '
        + '; '.join(f'{sp} ' + ', '.join(f'{m} {k}' for m, k in nc[sp].items() if m in D_MODALITIES)
                    for sp in SPECIES) + '. '
    )
    if summ is not None and len(summ):
        c = summ[(summ.analysis == 'conservation') & summ.modality.isin(D_MODALITIES)]
        txt += ('Cross-species Spearman r of the mean profiles (95% CI, bootstrap over regions; P by permutation of the '
                'regions, Holm-corrected): ' + '; '.join(
                    f'{r.modality} r = {r.r:+.2f} [{r.ci_low:+.2f}, {r.ci_high:+.2f}], Holm P = {r.p_holm:.2g}'
                    for r in c.itertuples()) + '; descriptive: regions are few, coarse and spatially dependent, and the '
                'modalities come from different subjects. ')
    txt += 'Regions grouped by lobe in the order of the atlas of Figure 1.'
    return txt


def _fc_variants(tables, regions, fmri):
    """Cross-modal Spearman r of the connectivity variants (sensitivity): matrix strength (positive / absolute /
    signed) and, when the fMRI selection is available, retrosplenial Q80/Q20 of the selected and of all runs."""
    sens = []

    def run(label, fc):
        t2 = {k: v for k, v in tables.items() if k not in ('FC', 'Q80', 'Q20', 'pos', 'neg')}
        t2.update(fc)
        t2 = MP.harmonize_region_names(t2)
        p2, _ = MP.multimodal_profiles(t2, regions, SPECIES)
        sens.append(MP.cross_modal_correlations(p2).assign(connectivity=label))

    for kind in MP.STRENGTHS:
        run(f'matrix {kind} strength', {'FC': MP.fc_table(SOURCES['FC'], ATLAS, LEVEL, FIT_KIND, kind)})
    if fmri is not None:
        try:
            c = fmri() if callable(fmri) else fmri
            variants = {f'SBA {idx}, {which} runs': MP.sba_tables(c, SPECIES, which, idx)
                        for idx in ('tails', 'z') for which in ('selected', 'all')}
        except Exception as e:                      # noqa: BLE001
            if FC_SOURCE == 'sba':
                raise
            print(f'  [sensitivity] SBA variants skipped: {type(e).__name__}: {e}')
            variants = {}
        for label, fc in variants.items():
            run(label, fc)
    return pd.concat(sens, ignore_index=True)


def figure6_stats(fmri=None):
    """Tables of panels a-c (datasets, pet_dataset_stats) and d (z-scored multimodal profiles per species, cross-modal
    and cross-species Spearman r). `fmri` = Inputs().fmri (or its result): needed for FC_SOURCE = 'sba' (the runs kept
    by the Figure 4 selection)."""
    cfg = dict(SOURCES=SOURCES, ATLAS=ATLAS, LEVEL=LEVEL, ATLAS_LIB=ATLAS_LIB, DESC=DESC, FIT_KIND=FIT_KIND,
               FC_STRENGTH=FC_STRENGTH, MIN_VOXELS=MIN_VOXELS,
               SESSION_RULE_BIDS={os.path.basename(os.path.normpath(bd)): SESSION_RULE[lab]
                                  for lab, _, bd in PET_DATASETS if lab in SESSION_RULE})
    tables = MP.collect_modalities(cfg)
    if FC_SOURCE == 'sba':
        if fmri is None:
            raise ValueError("FC_SOURCE = 'sba' needs the fMRI selection: figure6_stats(fmri=Inputs().fmri)")
        tables.pop('FC', None)
        tables.update(MP.sba_tables(fmri() if callable(fmri) else fmri, SPECIES, SBA_WHICH, SBA_INDEX))
    tables = MP.harmonize_region_names(tables)
    regions = select_regions(tables)
    pet = pet_dataset_stats(None if REGIONS is None else list(REGIONS))
    prof_c, regions_c = MP.multimodal_profiles(tables, regions, SPECIES)
    cmc = MP.cross_modal_correlations(prof_c)
    sens = _fc_variants(tables, regions, fmri)
    try:
        si = MP.si_table(SOURCES['morphometry'], ATLAS, LEVEL, ATLAS_LIB)
    except Exception as e:                          # noqa: BLE001
        print(f'  [S-I] superior-inferior position not computed: {type(e).__name__}: {e}')
        si = None
    summ = MP.summary_stats(prof_c, regions_c, SPECIES, si)
    return dict(tables=tables, regions=regions, pet=pet, prof_c=prof_c, regions_c=regions_c, cmc=cmc, sens=sens,
                si=si, summ=summ)


def stats_tables(st):
    """{sheet: DataFrame}: every table behind the panels."""
    out = {f'{k}_subjects': v for k, v in st['tables'].items()}
    pet = st['pet']
    if pet.get('agree_mac') is not None:
        out['D_agreement_macaques'] = pet['agree_mac']
    out['F_human_minus_macaque'] = pet['species_diff'].rename('difference').rename_axis('region').reset_index()
    out.update(B_bratio=pet['w'].reset_index(), B_vs_macaque=pet['stats'], B_region_coverage=pet['coverage'],
               C_human_datasets_regions=pet['between'], C_agreement=pet['agree'], C_pair_similarity=pet['pairs'],
               C_pair_test=pet['ptest'], C_sessions_used=pet['sessions'])
    for sp in SPECIES:
        for m, v in st['prof_c'][sp].items():
            out[f'D_{sp}_{m}'[:31]] = v.reset_index()
    out['D_cross_modal_r'] = st['cmc']
    out['D_connectivity_sensitivity'] = st['sens']
    out['D_summary_stats'] = st['summ']
    if st.get('si') is not None:
        out['D_superior_inferior_position'] = st['si']
    return out


def draw_figure6(st, pre):
    """Panel a (group-mean and difference surfaces, rendered here), the figure (<pre>.png/.svg/.pdf) and its legend
    (<pre>_legend.txt, which needs the colour ranges of a)."""
    os.makedirs(os.path.dirname(pre), exist_ok=True)
    pngs, rng, dpngs, drng = surface_pngs(regional_differences(st['pet']))
    fig = build_figure(pngs, rng, st['pet'], st['prof_c'], st['regions_c'], st.get('summ'), st.get('si'),
                       dpngs, drng)
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(f'{pre}.{ext}', dpi=300 if ext == 'png' else None, bbox_inches='tight')
    plt.close(fig)
    with open(pre + '_legend.txt', 'w') as f:
        f.write(textwrap.fill(legend_text(st['pet'], st['prof_c'], st['regions_c'], rng, st['cmc'], st.get('summ'),
                                          drng), 110) + '\n')
    print(f'  [FIG] {pre}.png')
    return pre


def main():
    """Stand-alone run into OUT_DIR (the paper goes through run_paper.py)."""
    os.makedirs(OUT_DIR, exist_ok=True)
    st = figure6_stats()
    pre = opj(OUT_DIR, 'Figure_6_multimodal')
    draw_figure6(st, pre)
    draw_supp_pair_differences(pair_differences(st['pet']), opj(OUT_DIR, 'Supp_Figure_15_FDG_pair_differences'))
    with pd.ExcelWriter(pre + '_data.xlsx') as xw:
        for k, v in stats_tables(st).items():
            v.to_excel(xw, sheet_name=k, index=False)


if __name__ == '__main__':
    main()
