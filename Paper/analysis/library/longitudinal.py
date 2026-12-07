"""
EDNiX longitudinal morphometry (Figure 3, Supplementary Figure 8)
==================================================================
Dataset formatting (Macaque BIDS_Zhu_Garin, Human BIDS_Park), trajectories and the
association vs primary analysis. Former analysis/Figure_3_longitudinal.py.

  load_figure3_data()   inputs of Figure 3
  figure3_stats()       every number of Figure 3 (paper_stats.figure3)
  draw_figure3()        the drawing (paper_figures.figure3)
  plot_figure3()        both + stats text (sensitivity_analysis/longitudinal)

Model fits: Statistics/Group_fMRI/EDNiX_longitudinal.py. Every other longitudinal
output (per region, % change, long report):
sensitivity_analysis/longitudinal/longitudinal_all_outputs.py.

Output structure
----------------
<OUT_DIR>/
  Macaque/surface/    <region>_trajectory.png  +  _pct_change.png  +  stats.xlsx
  Macaque/thickness/  ...
  Macaque/volume/     ...
  Human/surface/      ...
  ...
  longitudinal_summary.xlsx
  longitudinal_report.txt
"""

import os
import warnings
import pandas as pd
import numpy as np
from datetime import datetime

from Tools.ednix_bids_tools import (
    collect_multi_species,
    get_atlas_label_path,
    find_species_path,
)
from Statistics.Group_fMRI.EDNiX_longitudinal import run_longitudinal

opj = os.path.join

# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION — edit here
# ══════════════════════════════════════════════════════════════════════════════

ATLAS_LIB   = '/home/cgarin/PycharmProjects/EDNiX/Atlases_library'
ATLAS_NAME  = 'EDNIxCSC'
ATLAS_LEVEL = 1
OUT_DIR     = '/scratch2/EDNiX/results/EDNiX_Figures/Figure_3_longit'

# Regions needed for both main analysis AND Fig 3D
REGIONS = [
    'Isocortex',           # Main analysis
    'Striate_Cx',          # Primary visual
    'Auditory_Cx',         # Primary auditory
    'Somatosensory_Cx',    # Primary somatosensory
    'Motor_premotor',      # Primary motor
    'PFC',                 # Association - prefrontal
    'Post_parietal_Cx',    # Association - posterior parietal
]

MIN_SESSIONS = 2

# Macaque
MACAQUE_BIDS_DIRS = [
    '/scratch2/EDNiX/Macaque/BIDS_Zhu_Garin',
]
MACAQUE_EXCEL = '/scratch2/EDNiX/Macaque/BIDS_Zhu_Garin/Garin_macaque.xlsx'

# Human
HUMAN_BIDS_DIRS = [
    '/scratch2/EDNiX/Human/BIDS_Park',
]
HUMAN_AGE_PREFIX = 'AgeMRI_W'

# FIG 3D: Primary vs Association regions (level 3)
PRIMARY_REGIONS = [
    "Striate_Cx",           # primary visual
    "Auditory_Cx",          # primary auditory
    "Somatosensory_Cx",     # primary somatosensory
    "Motor_premotor",       # primary motor
]

ASSOCIATION_REGIONS = [
    "PFC",                  # prefrontal
    "Post_parietal_Cx",     # posterior parietal
]

# FIG 3 a-f: cortex shown per species (Clement, 2026-11-24): association cortex in both
# species; primary cortex of both species in Supplementary Fig. 9 (paper_stats.supp9),
# every region in Supplementary Fig. 10 (library/longitudinal_regions.py).
# A composite = the regions of the set, summed (surface, volume) or surface-weighted
# mean (thickness), finest atlas level among FIG3_COMPOSITE_LEVELS, left hemisphere.
FIG3_REGION_SETS = {'Primary': PRIMARY_REGIONS, 'Association': ASSOCIATION_REGIONS}
FIG3_MAIN_REGIONS = {'Human': 'Association', 'Macaque': 'Association'}
FIG3_SUPP_REGIONS = {'Human': 'Primary', 'Macaque': 'Primary'}
FIG3_COMPOSITE_LEVELS = (3, 4, 2)
# Complexity of the age curve of every longitudinal panel (Fig. 3, Supp. Figs. 9-10),
# fixed a priori (2026-11-24): chosen by BIC among linear, quadratic, cubic and cubic
# spline with one knot (EDNiX_longitudinal.fit_gamm). The former fixed df = 4 spline
# over-fitted the human data (10 subjects, ~2 sessions each). Same rule in both species.
FIG3_SPLINE_DF = 'bic'
# 2026-12-07 (Clément: oscillating human curves of Supp. Fig. 10 over 85-97 y): a curved age term
# is only a BIC candidate when subjects have >= FIG3_CURVE_MIN_SESSIONS sessions (median); below,
# the curve is linear (human Park: ~2 sessions per subject; macaques ~10, unaffected). None = off.
FIG3_CURVE_MIN_SESSIONS = 3
# Supp. Fig. 10 single-region curves: smaller regions, noisier than the composites -> at most
# quadratic (no cubic / one-knot spline: plateau + bump shapes of PPC, somatosensory, motor).
SUPP9_SPLINE_CANDIDATES = (1, 2)


# ══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Load morphometry via ednix_bids_tools
# ══════════════════════════════════════════════════════════════════════════════


def _data_driven_finding(rows, label):
    """Summary lines computed from the table (paired tests, Holm-corrected across modalities)."""
    out = []
    rows = [r for _, r in rows.iterrows() if not np.isnan(r.get('p_paired', np.nan))]
    if not rows:
        return [f"{label}: no paired comparison available."]
    ps = np.array([r['p_paired'] for r in rows])
    order = np.argsort(ps)
    m = len(ps)
    holm = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * ps[i]))
        holm[i] = running
    out.append(f"{label} (paired t-tests on association - primary, Holm-corrected over {m} modalities):")
    for r, ph in zip(rows, holm):
        direction = 'lower' if r['difference'] < 0 else 'higher'
        out.append(f"  {str(r.get('modality', '')).capitalize():<10}: association {direction} % change than primary "
                   f"({r['assoc_pct']:.2f}% vs {r['primary_pct']:.2f}%), paired t={r['t_paired']:.2f}, "
                   f"p={r['p_paired']:.4f}, p_Holm={ph:.4f}, n={int(r.get('n_paired', 0))}")
    return out


def _build_atlas_paths(species_list):
    paths, frags = {}, {}
    for sp in species_list:
        try:
            frag        = find_species_path(ATLAS_LIB, sp)
            frags[sp]   = frag
            paths[sp]   = get_atlas_label_path(
                ATLAS_LIB, frag, ATLAS_NAME, prefer_statslut=False)
            print(f"  [{sp}] atlas: {paths[sp]}")
        except Exception as e:
            print(f"  [WARN] {sp}: {e}")
    return paths, frags


def load_morphometry(species_bids: dict, atlas_label_paths: dict,
                     regions_of_interest=None) -> dict:
    """
    Call collect_multi_species and return the raw data dict.
    Keys: 'surface', 'volume', 'thickness' (DataFrames or None).

    Parameters
    ----------
    regions_of_interest : list or None
        If None, loads ALL regions. If list, only loads those regions.
    """
    species_config = {
        sp: {'bids_dirs': dirs, 'list_to_keep': [], 'list_to_remove': []}
        for sp, dirs in species_bids.items()
    }
    data = collect_multi_species(
        species_config,
        regions_of_interest=regions_of_interest,
        extract=('surface', 'volume', 'thickness'),
        atlas_name=ATLAS_NAME,
        atlas_label_paths=atlas_label_paths,
        fit_kind='correlation',
        atlas_library_root=ATLAS_LIB,
    )
    out = {}
    for key in ('surface', 'volume', 'thickness'):
        val = data.get(key)
        if val is None:
            out[key] = pd.DataFrame()
        elif isinstance(val, list):
            out[key] = pd.concat(val, ignore_index=True) if val else pd.DataFrame()
        elif isinstance(val, pd.DataFrame):
            out[key] = val
        else:
            out[key] = pd.DataFrame()
    return out


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2A — Macaque: format age table
# ══════════════════════════════════════════════════════════════════════════════

def format_macaque_age(excel_path: str) -> pd.DataFrame:
    ani = pd.read_excel(excel_path, sheet_name='animalinfo')
    mri = pd.read_excel(excel_path, sheet_name='MRIsessions')
    try:
        mri2 = pd.read_excel(excel_path, sheet_name='MRIsessions12')
        mri = pd.concat([mri, mri2], ignore_index=True)
    except Exception:
        pass

    meta = pd.merge(ani, mri, on='ID', how='inner')

    dob_col = next((c for c in meta.columns
                    if c.upper() in ('DOB', 'DATE_NAISSANCE', 'BIRTHDATE', 'NAISSANCE')), None)
    if dob_col is None:
        raise KeyError(f"No birthdate column. Columns: {list(ani.columns)}")
    meta['_dob'] = pd.to_datetime(meta[dob_col], errors='coerce')

    dos_col = next((c for c in meta.columns
                    if c.upper() in ('DOS', 'DATE', 'SESSION_DATE', 'SCAN_DATE')), None)
    if dos_col is None:
        raise KeyError(f"No session date column. Columns: {list(mri.columns)}")
    meta['_dos'] = pd.to_datetime(meta[dos_col], errors='coerce')

    meta = meta.dropna(subset=['_dob', '_dos'])
    meta['age_days'] = (meta['_dos'] - meta['_dob']).dt.days.astype(float)
    meta['age_years'] = meta['age_days'] / 365.25
    meta['subject'] = meta['ID'].astype(str)

    meta = meta.sort_values(['subject', '_dos'])
    meta['session'] = (meta.groupby('subject').cumcount() + 1).astype(str)

    result = meta[['subject', 'session', 'age_years']].dropna().reset_index(drop=True)
    print(f"  [Macaque age] {len(result)} sessions, {result['subject'].nunique()} subjects, "
          f"age range [{result['age_years'].min():.1f}, {result['age_years'].max():.1f}] years")
    return result


# ══════════════════════════════════════════════════════════════════════════════
# STEP 2B — Human: format age table
# ══════════════════════════════════════════════════════════════════════════════

def format_human_age(bids_dirs: list, age_prefix: str = 'AgeMRI_W') -> pd.DataFrame:
    frames = []
    for bd in bids_dirs:
        tsv = opj(bd, 'participants.tsv')
        if not os.path.exists(tsv):
            warnings.warn(f"participants.tsv not found: {tsv}")
            continue
        df = pd.read_csv(tsv, sep='\t')

        if 'participant_id' in df.columns:
            df['subject'] = df['participant_id'].str.replace('sub-', '', regex=False).astype(str)
        elif 'subject' not in df.columns:
            warnings.warn(f"No subject/participant_id in {tsv}")
            continue

        wave_cols = sorted([c for c in df.columns if c.startswith(age_prefix)])
        if not wave_cols:
            if 'age' in df.columns:
                long = df[['subject', 'age']].copy()
                long['session'] = '1'
                frames.append(long[['subject', 'session', 'age']])
            else:
                warnings.warn(f"No age columns found in {tsv}")
            continue

        age_wide = df[['subject'] + wave_cols].copy()
        long = age_wide.melt(id_vars='subject', value_vars=wave_cols,
                              var_name='wave_col', value_name='age')
        long['session'] = long['wave_col'].str.replace(age_prefix, '', regex=False).astype(str)
        long = long.drop(columns=['wave_col'])
        long['age'] = pd.to_numeric(long['age'], errors='coerce')
        long = long.dropna(subset=['age'])
        frames.append(long[['subject', 'session', 'age']])

    if not frames:
        return pd.DataFrame(columns=['subject', 'session', 'age'])

    result = pd.concat(frames, ignore_index=True).drop_duplicates()
    print(f"  [Human age] {len(result)} sessions, {result['subject'].nunique()} subjects, "
          f"age range [{result['age'].min():.1f}, {result['age'].max():.1f}] years")
    return result


# ══════════════════════════════════════════════════════════════════════════════
# STEP 3 — FIG 3D: Association vs Primary Cortex comparison
# ══════════════════════════════════════════════════════════════════════════════

_FIG3D_METRICS = {
    'surface':   ('surface_area_mm2', 'Surface area'),
    'volume':    ('volume_mm3',       'Volume'),
    'thickness': ('thickness_mm',     'Thickness'),
}
FIG3D_COLORS = {"Association": "#2E86C1", "Primary": "#E67E22"}  # blue vs orange


def _match_regions(available, region_list):
    """Atlas names of `region_list` among `available`: exact (case-insensitive) name
    first, else the first substring match. Exact first, because a substring match alone
    would take 'Extra_striate_Cx' for 'Striate_Cx' (it comes first alphabetically)."""
    matched = []
    for want in region_list:
        wl = want.lower().strip()
        exact = [a for a in available if a.lower().strip() == wl]
        if exact:
            matched.append(exact[0])
            continue
        for avail in available:
            al = avail.lower().strip()
            if wl in al or al in wl:
                matched.append(avail)
                break
    return list(dict.fromkeys(matched))


def assoc_primary_trajectories(morph_data, age_df, primary_regions, association_regions,
                               species_label="Macaque", data_key="surface"):
    """
    Per-subject % change from baseline of the summed association and summed primary
    regions (Fig 3D data). Returns (assoc_df, prim_df, metric_label) or None.
    Each df: subject, age_years, <metric_col>, pct, group.
    """
    df = morph_data.get(data_key, pd.DataFrame())
    if df is None or df.empty:
        print(f"  [Fig3D] {species_label}: no {data_key} data")
        return None

    metric_col, metric_label = _FIG3D_METRICS.get(data_key, (data_key, data_key))

    # ── Find age column name ──────────────────────────────────────────────────
    age_col = next((c for c in age_df.columns if 'age' in c.lower()), None)
    if age_col is None:
        print(f"  [Fig3D] {species_label}: No age column found in age_df")
        return None

    print(f"  [Fig3D] {species_label}: Using age column: '{age_col}'")
    print(f"  [Fig3D] {species_label}: Using metric: '{metric_col}'")

    # ── DIAGNOSTIC ────────────────────────────────────────────────────────────
    print(f"  [Fig3D] {species_label}: Total rows in {data_key}: {len(df)}")
    if "atlas_level" in df.columns:
        print(f"  [Fig3D] Available atlas_levels: {sorted(df['atlas_level'].unique())}")
    if "hemisphere" in df.columns:
        print(f"  [Fig3D] Available hemispheres: {sorted(df['hemisphere'].unique())}")
    if "region" in df.columns:
        print(f"  [Fig3D] Available regions (first 10): {sorted(df['region'].unique())[:10]}")

    # ── Auto-detect atlas_level ──────────────────────────────────────────────
    available_levels = sorted(df["atlas_level"].unique()) if "atlas_level" in df.columns else []
    target_level = next((lvl for lvl in [3, 4, 2] if lvl in available_levels), None)
    if target_level is None:
        print(f"  [Fig3D] {species_label}: No suitable atlas_level found")
        return None
    print(f"  [Fig3D] {species_label}: Using atlas_level={target_level}")

    # ── Filter ────────────────────────────────────────────────────────────────
    df = df[df["atlas_level"] == target_level]
    if "hemisphere" in df.columns:
        hemis = sorted(df["hemisphere"].unique())
        if "left" in hemis:
            df = df[df["hemisphere"] == "left"]
            print(f"  [Fig3D] {species_label}: Using hemisphere='left'")
        elif "bilateral" in hemis:
            df = df[df["hemisphere"] == "bilateral"]
            print(f"  [Fig3D] {species_label}: Using hemisphere='bilateral'")
        else:
            print(f"  [Fig3D] {species_label}: Using all hemispheres: {hemis}")

    if df.empty:
        print(f"  [Fig3D] {species_label}: No data after filtering")
        return None
    print(f"  [Fig3D] {species_label}: After filtering: {len(df)} rows")

    # ── Match regions ─────────────────────────────────────────────────────────
    available = sorted(df["region"].unique())
    print(f"  [Fig3D] {species_label}: Available regions: {available}")

    prim_regions = _match_regions(available, primary_regions)
    assoc_regions = _match_regions(available, association_regions)
    print(f"  [Fig3D] {species_label}: Matched PRIMARY: {prim_regions}")
    print(f"  [Fig3D] {species_label}: Matched ASSOCIATION: {assoc_regions}")

    if not prim_regions or not assoc_regions:
        for reg in primary_regions:
            if reg in df['region'].values and reg not in prim_regions:
                prim_regions.append(reg)
        for reg in association_regions:
            if reg in df['region'].values and reg not in assoc_regions:
                assoc_regions.append(reg)
        print(f"  [Fig3D] {species_label}: After partial match PRIMARY: {prim_regions}")
        print(f"  [Fig3D] {species_label}: After partial match ASSOCIATION: {assoc_regions}")

    if not prim_regions or not assoc_regions:
        print(f"  [Fig3D] {species_label}: region matching failed")
        return None

    # ── Merge with age ────────────────────────────────────────────────────────
    df = df.copy()
    df["subject"] = df["subject"].astype(str)
    age_df = age_df.copy()
    age_df["subject"] = age_df["subject"].astype(str)

    merge_on = ["subject"]
    if "session" in df.columns and "session" in age_df.columns:
        df["session"] = df["session"].astype(str)
        age_df["session"] = age_df["session"].astype(str)
        merge_on.append("session")

    merged = df.merge(age_df, on=merge_on, how="inner")
    if merged.empty:
        print(f"  [Fig3D] {species_label}: merge with age table empty")
        return None
    print(f"  [Fig3D] {species_label}: After merge: {len(merged)} rows, {merged['subject'].nunique()} subjects")

    # ── Compute % change from baseline ──────────────────────────────────────
    def _grp_traj(regions, region_label):
        sub = merged[merged["region"].isin(regions)]
        if sub.empty:
            return pd.DataFrame()
        g = sub.groupby(["subject", age_col])[metric_col].sum().reset_index()
        g = g.rename(columns={age_col: "age_years"})
        rows_traj = []
        for _, gs in g.groupby("subject"):
            gs = gs.sort_values("age_years")
            base = gs[metric_col].iloc[0]
            if base <= 0 or len(gs) < 2:
                continue
            gs = gs.copy()
            gs["pct"] = 100.0 * (gs[metric_col] - base) / base
            gs["group"] = region_label
            rows_traj.append(gs)
        return pd.concat(rows_traj, ignore_index=True) if rows_traj else pd.DataFrame()

    assoc = _grp_traj(assoc_regions, "Association")
    prim = _grp_traj(prim_regions, "Primary")
    if assoc.empty or prim.empty:
        print(f"  [Fig3D] {species_label}: insufficient data (assoc={len(assoc)}, prim={len(prim)})")
        return None
    print(f"  [Fig3D] {species_label}: assoc rows: {len(assoc)}, prim rows: {len(prim)}")
    return assoc, prim, metric_label


def composite_region_rows(morph, data_key, set_name, regions=None, hemisphere='left',
                          levels=FIG3_COMPOSITE_LEVELS):
    """
    One value per subject x session for a set of regions (Fig. 3 a-f composites), in the
    format of load_morphometry (region = set_name). Surface area and volume: sum over the
    regions. Thickness: mean weighted by the surface area of each region in the same
    session (unweighted mean when no surface is available; said in the returned info).
    Atlas level = first of `levels` present; `hemisphere` when present, else bilateral.
    Returns (rows DataFrame, info dict: level, hemisphere, matched, missing, weighting).
    """
    regions = FIG3_REGION_SETS[set_name] if regions is None else regions
    metric_col = _FIG3D_METRICS[data_key][0]
    info = dict(set=set_name, level=None, hemisphere=None, matched=[], missing=list(regions),
                weighting='sum' if data_key != 'thickness' else None)
    df = morph.get(data_key, pd.DataFrame()) if morph else pd.DataFrame()
    if df is None or df.empty or 'region' not in df.columns:
        return pd.DataFrame(), info
    if 'atlas_level' in df.columns:
        level = next((l for l in levels if l in set(df['atlas_level'])), None)
        if level is None:
            return pd.DataFrame(), info
        df = df[df['atlas_level'] == level]
        info['level'] = level
    hemi = None
    if 'hemisphere' in df.columns:
        hs = set(df['hemisphere'])
        hemi = hemisphere if hemisphere in hs else ('bilateral' if 'bilateral' in hs else None)
        if hemi is not None:
            df = df[df['hemisphere'] == hemi]
    info['hemisphere'] = hemi
    matched = _match_regions(sorted(df['region'].unique()), regions)
    info['matched'] = matched
    info['missing'] = [r for r in regions
                       if not _match_regions(matched, [r])]
    if not matched:
        return pd.DataFrame(), info
    df = df[df['region'].isin(matched)].copy()
    df['subject'] = df['subject'].astype(str)
    keys = ['subject'] + (['session'] if 'session' in df.columns else [])
    if 'session' in df.columns:
        df['session'] = df['session'].astype(str)
    df = df.dropna(subset=[metric_col])

    if data_key == 'thickness':
        surf = composite_weights(morph, info, keys)
        if surf is not None:
            df = df.merge(surf, on=keys + ['region'], how='left')
        if surf is not None and df['_w'].notna().all() and (df['_w'] > 0).all():
            info['weighting'] = 'surface-weighted mean'
            df['_wx'] = df[metric_col] * df['_w']
            g = df.groupby(keys)['_wx'].sum() / df.groupby(keys)['_w'].sum()
        else:
            info['weighting'] = 'unweighted mean (surface area unavailable)'
            g = df.groupby(keys)[metric_col].mean()
        n = df.groupby(keys)['region'].nunique()
    else:
        g = df.groupby(keys)[metric_col].sum()
        n = df.groupby(keys)['region'].nunique()
    out = g.rename(metric_col).to_frame().join(n.rename('_n')).reset_index()
    # a session missing one region of the set would bias the composite: dropped
    out = out[out['_n'] == len(matched)].drop(columns='_n')
    out['region'] = set_name
    out['atlas_level'] = info['level']
    out['hemisphere'] = hemi if hemi is not None else 'all'
    return out, info


def composite_weights(morph, info, keys):
    """Surface area per subject x session x region at the composite's level and
    hemisphere (weights of the thickness composite): DataFrame with '_w', or None."""
    s = morph.get('surface', pd.DataFrame()) if morph else pd.DataFrame()
    if s is None or s.empty:
        return None
    if info['level'] is not None and 'atlas_level' in s.columns:
        s = s[s['atlas_level'] == info['level']]
    if info['hemisphere'] is not None and 'hemisphere' in s.columns:
        s = s[s['hemisphere'] == info['hemisphere']]
    s = s[s['region'].isin(info['matched'])].copy()
    if s.empty:
        return None
    s['subject'] = s['subject'].astype(str)
    if 'session' in s.columns:
        s['session'] = s['session'].astype(str)
    s = s.rename(columns={'surface_area_mm2': '_w'})
    return s[keys + ['region', '_w']].groupby(keys + ['region'], as_index=False).mean()


def _from_baseline(df):
    """age_years -> years since the subject's first session."""
    df = df.copy()
    df["age_years"] = df["age_years"] - df.groupby("subject")["age_years"].transform("min")
    return df


def draw_assoc_vs_primary(ax, assoc, prim, metric_label, age_label="Age (years)",
                          legend_fontsize=11, min_n_mean=3):
    """
    Fig 3D panel: individual traces + mean ± SEM of % change, association vs primary.
    Mean/SEM drawn only where >= min_n_mean subjects are observed.
    """
    for traj, lbl in [(assoc, "Association"), (prim, "Primary")]:
        color = FIG3D_COLORS[lbl]
        for _, gs in traj.groupby("subject"):
            ax.plot(gs["age_years"], gs["pct"], "-", color=color, alpha=0.2, lw=0.8)

        grid = np.linspace(traj["age_years"].min(), traj["age_years"].max(), 50)
        mat = []
        for _, gs in traj.groupby("subject"):
            gs = gs.sort_values("age_years")
            if len(gs) >= 2:
                mat.append(np.interp(grid, gs["age_years"], gs["pct"], left=np.nan, right=np.nan))
        if mat:
            mat = np.array(mat)
            mean = np.nanmean(mat, axis=0)
            n_ok = np.sum(~np.isnan(mat), axis=0)
            sem = np.nanstd(mat, axis=0) / np.sqrt(np.maximum(n_ok, 1))
            mean[n_ok < min_n_mean] = np.nan
            sem[n_ok < min_n_mean] = np.nan
            ax.plot(grid, mean, color=color, lw=2.5, label=lbl, zorder=5)
            ax.fill_between(grid, mean - sem, mean + sem, color=color, alpha=0.2)

    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.set_xlabel(age_label)
    ax.set_ylabel(f"% {metric_label} change from baseline")
    ax.legend(fontsize=legend_fontsize, frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def run_fig3d_assoc_vs_primary(morph_data, age_df, out_dir, primary_regions, association_regions,
                                species_label="Macaque", data_key="surface"):
    """
    Fig 3D: Compare % growth of association vs primary cortex (one PNG + stats).

    Parameters
    ----------
    morph_data : dict of DataFrames (keys: 'surface', 'volume', 'thickness')
    age_df : DataFrame with subject, session, age_*
    out_dir : output directory for the figure
    primary_regions, association_regions : lists of region names
    species_label : e.g. "Macaque", "Human"
    data_key : 'surface', 'volume' or 'thickness'
    """
    import matplotlib.pyplot as plt
    from scipy import stats as _st

    res = assoc_primary_trajectories(morph_data, age_df, primary_regions, association_regions,
                                     species_label=species_label, data_key=data_key)
    if res is None:
        return None, None
    assoc, prim, metric_label = res

    # ── Plot ──────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(7, 5))
    draw_assoc_vs_primary(ax, assoc, prim, metric_label)
    ax.xaxis.label.set_size(12)
    ax.yaxis.label.set_size(12)
    plt.tight_layout()

    os.makedirs(out_dir, exist_ok=True)
    out_path = opj(out_dir, f"Fig3D_assoc_vs_primary_{data_key}_{species_label}.png")
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  [Fig3D] {species_label}: {out_path}")

    # ── Statistical test: Welch t-test on final % change ──────────────────
    assoc_final = assoc.groupby("subject")["pct"].last()
    prim_final = prim.groupby("subject")["pct"].last()

    print(f"\n  [Fig3D] {species_label} - STATISTICAL COMPARISON ({metric_label}):")
    print(f"  Association final %:  {assoc_final.mean():.2f}% ± {assoc_final.std():.2f}%  (n={len(assoc_final)})")
    print(f"  Primary final %:       {prim_final.mean():.2f}% ± {prim_final.std():.2f}%  (n={len(prim_final)})")
    print(f"  % difference: {assoc_final.mean() - prim_final.mean():.2f}%")

    if len(assoc_final) >= 2 and len(prim_final) >= 2:
        # Welch's t-test (unequal variance)
        t_stat, p_val = _st.ttest_ind(assoc_final, prim_final, equal_var=False)
        print(f"  Welch t-test: t={t_stat:.3f}, p={p_val:.4f}")

        # Cohen's d effect size
        pooled_std = np.sqrt((assoc_final.std()**2 + prim_final.std()**2) / 2)
        cohens_d = (assoc_final.mean() - prim_final.mean()) / pooled_std if pooled_std > 0 else 0
        print(f"  Cohen's d: {cohens_d:.3f}")

        # Also do paired test (subjects have both regions)
        assoc_dict = assoc_final.to_dict()
        prim_dict = prim_final.to_dict()
        common_subjects = sorted(set(assoc_dict.keys()) & set(prim_dict.keys()))
        t_paired, p_paired = np.nan, np.nan
        if len(common_subjects) >= 2:
            paired_diff = [assoc_dict[s] - prim_dict[s] for s in common_subjects]
            t_paired, p_paired = _st.ttest_1samp(paired_diff, 0)
            print(f"  Paired t-test (same subjects): t={t_paired:.3f}, p={p_paired:.4f}")

        return {
            'species': species_label,
            'modality': data_key,
            'metric': metric_label,
            'assoc_pct': assoc_final.mean(),
            'assoc_sem': assoc_final.std() / np.sqrt(len(assoc_final)),
            'assoc_std': assoc_final.std(),
            'primary_pct': prim_final.mean(),
            'primary_sem': prim_final.std() / np.sqrt(len(prim_final)),
            'primary_std': prim_final.std(),
            'assoc_n': len(assoc_final),
            'primary_n': len(prim_final),
            'difference': assoc_final.mean() - prim_final.mean(),
            't': t_stat,
            'p': p_val,
            'cohens_d': cohens_d,
            't_paired': t_paired,
            'p_paired': p_paired,
            'n_paired': len(common_subjects) if 'common_subjects' in locals() else 0,
            # Association and primary values come from the SAME subjects: the paired
            # test is the valid primary inference (Welch kept for reference only).
            'dz_paired': (np.mean(paired_diff) / np.std(paired_diff, ddof=1)
                          if len(common_subjects) >= 2 and np.std(paired_diff, ddof=1) > 0 else np.nan),
            'significant': (p_paired < 0.05) if not np.isnan(p_paired) else False,
        }, out_path
    else:
        print("  Not enough subjects for statistical test")
        return None, out_path


# ══════════════════════════════════════════════════════════════════════════════
# STEP 4 — Extract trajectory statistics (pct change, peak age)
# ══════════════════════════════════════════════════════════════════════════════

def extract_trajectory_stats(df_morph, age_df, species_label, metric_col, age_col, region="Isocortex"):
    """
    Extract percentage change and peak age from the spline-LMM trajectory.
    """
    import matplotlib.pyplot as plt
    from scipy import stats as _st
    from scipy.signal import argrelmax

    # Filter data
    df = df_morph.copy()
    if "atlas_level" in df.columns:
        df = df[df["atlas_level"] == 1]
    if "hemisphere" in df.columns:
        df = df[df["hemisphere"] == "left"]
    if df.empty:
        df = df_morph[df_morph["hemisphere"] == "bilateral"]

    df = df[df["region"] == region]
    if df.empty:
        return None, None

    # Merge with age
    df = df.copy()
    df["subject"] = df["subject"].astype(str)
    age_df = age_df.copy()
    age_df["subject"] = age_df["subject"].astype(str)

    merge_on = ["subject"]
    if "session" in df.columns and "session" in age_df.columns:
        df["session"] = df["session"].astype(str)
        age_df["session"] = age_df["session"].astype(str)
        merge_on.append("session")

    merged = df.merge(age_df, on=merge_on, how="inner")
    if merged.empty:
        return None, None

    # Fit spline LMM to get trajectory
    from Statistics.Group_fMRI.EDNiX_longitudinal import fit_gamm
    gamm = fit_gamm(merged, metric_col, age_col, min_sessions=2)

    if gamm is None:
        return None, None

    age_grid = gamm['age_grid']
    pred = gamm['pred']

    # Percentage change
    pct_change = 100.0 * (pred[-1] - pred[0]) / pred[0]

    # Peak age (if non-monotonic)
    peak_idx = np.argmax(pred)
    peak_age = age_grid[peak_idx]

    # Check if it's a real peak (not at edges)
    is_peak = (peak_idx > 0 and peak_idx < len(pred) - 1 and
               pred[peak_idx] > pred[peak_idx-1] and
               pred[peak_idx] > pred[peak_idx+1])

    if not is_peak:
        peak_age = np.nan

    return pct_change, peak_age


# ══════════════════════════════════════════════════════════════════════════════
# STEP 5 — Generate formatted report
# ══════════════════════════════════════════════════════════════════════════════

def generate_report(all_stats, out_dir, mac_age=None, hum_age=None,
                    mac_surface=None, hum_surface=None,
                    mac_thickness=None, hum_thickness=None,
                    mac_volume=None, hum_volume=None):
    """
    Generate a clean, human-readable text report from all stats.
    """
    if not all_stats:
        return

    # Separate data
    main_stats = []
    fig3d_stats = []

    for df in all_stats:
        if df is not None and not df.empty:
            if 'assoc_pct' in df.columns:
                fig3d_stats.append(df)
            else:
                main_stats.append(df)

    # Get age ranges
    mac_age_range = ""
    hum_age_range = ""
    if mac_age is not None:
        mac_age_range = f"{mac_age['age_years'].min():.1f} – {mac_age['age_years'].max():.1f} years"
    if hum_age is not None:
        hum_age_range = f"{hum_age['age'].min():.1f} – {hum_age['age'].max():.1f} years"

    # Extract trajectory stats for Macaque
    mac_surface_pct, mac_surface_peak = None, None
    if mac_surface is not None and mac_age is not None:
        mac_surface_pct, mac_surface_peak = extract_trajectory_stats(
            mac_surface, mac_age, "Macaque", "surface_area_mm2", "age_years", "Isocortex")

    mac_thickness_pct, mac_thickness_peak = None, None
    if mac_thickness is not None and mac_age is not None:
        mac_thickness_pct, mac_thickness_peak = extract_trajectory_stats(
            mac_thickness, mac_age, "Macaque", "thickness_mm", "age_years", "Isocortex")

    mac_volume_pct, mac_volume_peak = None, None
    if mac_volume is not None and mac_age is not None:
        mac_volume_pct, mac_volume_peak = extract_trajectory_stats(
            mac_volume, mac_age, "Macaque", "volume_mm3", "age_years", "Isocortex")

    # Extract trajectory stats for Human
    hum_surface_pct, hum_surface_peak = None, None
    if hum_surface is not None and hum_age is not None:
        hum_surface_pct, hum_surface_peak = extract_trajectory_stats(
            hum_surface, hum_age, "Human", "surface_area_mm2", "age", "Isocortex")

    hum_thickness_pct, hum_thickness_peak = None, None
    if hum_thickness is not None and hum_age is not None:
        hum_thickness_pct, hum_thickness_peak = extract_trajectory_stats(
            hum_thickness, hum_age, "Human", "thickness_mm", "age", "Isocortex")

    hum_volume_pct, hum_volume_peak = None, None
    if hum_volume is not None and hum_age is not None:
        hum_volume_pct, hum_volume_peak = extract_trajectory_stats(
            hum_volume, hum_age, "Human", "volume_mm3", "age", "Isocortex")

    # Build report
    lines = []
    lines.append("=" * 80)
    lines.append("EDNiX LONGITUDINAL ANALYSIS — RESULTS SUMMARY")
    lines.append("=" * 80)
    lines.append("")
    lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    lines.append(f"Output: {out_dir}")
    lines.append("")

    # ── MACAQUE ──────────────────────────────────────────────────────────────
    lines.append("")
    lines.append("=" * 80)
    lines.append("1. MACAQUE DEVELOPMENT (BIDS_Zhu_Garin)")
    lines.append("=" * 80)
    lines.append("")

    mac_main = [df for df in main_stats if 'Macaque' in df['species'].values[0] if not df.empty]

    if mac_main:
        n_subjects = mac_main[0]['n_subjects'].iloc[0] if 'n_subjects' in mac_main[0].columns else 'N/A'
        n_sessions = mac_main[0]['n_sessions'].iloc[0] if 'n_sessions' in mac_main[0].columns else 'N/A'
        lines.append("Dataset:")
        lines.append(f"  • {int(n_subjects)} subjects, {int(n_sessions)} sessions")
        lines.append(f"  • Age range: {mac_age_range}")
        lines.append("  • Longitudinal scans every 3 months (pre- and post-adolescence)")
        lines.append("")

    # Fig 3A, 3B text with extracted stats
    lines.append("")
    lines.append("1a. Developmental Trajectories (Isocortex)")
    lines.append("-" * 50)

    if mac_surface_pct is not None:
        lines.append(f"  • Total cortical surface area increased by {mac_surface_pct:.1f}% over the age range")
    if mac_thickness_pct is not None and mac_thickness_peak is not None:
        lines.append(f"  • Cortical thickness peaked at {mac_thickness_peak*12:.0f} months before declining")
    if mac_volume_pct is not None:
        lines.append(f"  • Cortical volume changed by {mac_volume_pct:.1f}% over the age range")

    lines.append("")
    lines.append("Detailed trajectory statistics:")
    lines.append(f"  {'Modality':<15} | {'% Change':>12} | {'Peak Age':>12}")
    lines.append("-" * 45)
    if mac_surface_pct is not None:
        peak_str = f"{mac_surface_peak*12:.0f} months" if mac_surface_peak is not None else "—"
        lines.append(f"  {'Surface':<15} | {mac_surface_pct:>11.1f}% | {peak_str:>12}")
    if mac_thickness_pct is not None:
        peak_str = f"{mac_thickness_peak*12:.0f} months" if mac_thickness_peak is not None else "—"
        lines.append(f"  {'Thickness':<15} | {mac_thickness_pct:>11.1f}% | {peak_str:>12}")
    if mac_volume_pct is not None:
        peak_str = f"{mac_volume_peak*12:.0f} months" if mac_volume_peak is not None else "—"
        lines.append(f"  {'Volume':<15} | {mac_volume_pct:>11.1f}% | {peak_str:>12}")

    # Isocortex table
    lines.append("")
    lines.append("")
    lines.append("1b. Isocortex — Developmental Trajectories (LME)")
    lines.append("-" * 50)
    lines.append(f"{'Modality':<15} | {'n_subjects':>10} | {'n_sessions':>10} | {'Spline p':>10} | {'LME slope':>12} | {'LME p':>10}")
    lines.append("-" * 80)

    for df in main_stats:
        if 'Macaque' in df['species'].values[0]:
            mod = df['modality'].iloc[0] if 'modality' in df.columns else 'surface'
            n_sub = int(df['n_subjects'].iloc[0]) if 'n_subjects' in df.columns else '—'
            n_ses = int(df['n_sessions'].iloc[0]) if 'n_sessions' in df.columns else '—'
            gamm_p = df['gamm_p'].iloc[0] if 'gamm_p' in df.columns else np.nan
            lme_slope = df['lme_slope'].iloc[0] if 'lme_slope' in df.columns else np.nan
            lme_p = df['lme_p'].iloc[0] if 'lme_p' in df.columns else np.nan

            gamm_str = f"{gamm_p:.3f}" if not np.isnan(gamm_p) else '—'
            slope_str = f"{lme_slope:.2f}" if not np.isnan(lme_slope) else '—'
            p_str = f"{lme_p:.3f}" if not np.isnan(lme_p) else '—'
            if not np.isnan(lme_p) and lme_p < 0.001:
                p_str = "<0.001***"
            elif not np.isnan(lme_p) and lme_p < 0.01:
                p_str += "**"
            elif not np.isnan(lme_p) and lme_p < 0.05:
                p_str += "*"

            lines.append(f"{mod.capitalize():<15} | {n_sub:>10} | {n_ses:>10} | {gamm_str:>10} | {slope_str:>12} | {p_str:>10}")

    lines.append("")

    # FIG 3D Macaque
    mac_fig3d = [df for df in fig3d_stats if 'Macaque' in df['species'].values[0] if not df.empty]

    if mac_fig3d:
        lines.append("")
        lines.append("1c. Association vs Primary Cortex — Developmental Comparison")
        lines.append("-" * 100)
        lines.append(f"{'Modality':<12} | {'Association (%)':>16} | {'Primary (%)':>14} | {'Diff (%)':>10} | {'Welch t':>10} | {'Welch p':>10} | {'Paired t':>10} | {'Paired p':>12} | {'d':>6} | {'Sig':>4}")
        lines.append("-" * 120)

        for _, row in pd.concat(mac_fig3d).iterrows():
            mod = row.get('modality', 'surface').capitalize()
            assoc = f"{row['assoc_pct']:.2f} ± {row['assoc_sem']:.2f}"
            prim = f"{row['primary_pct']:.2f} ± {row['primary_sem']:.2f}"
            diff = f"{row['difference']:.2f}"
            t = f"{row['t']:.2f}"
            p = row['p']
            p_str = f"{p:.4f}" if p >= 0.001 else "<0.001***"
            t_paired = f"{row['t_paired']:.2f}" if not np.isnan(row['t_paired']) else '—'
            p_paired = row['p_paired']
            p_paired_str = f"{p_paired:.4f}" if not np.isnan(p_paired) and p_paired >= 0.001 else "<0.001***" if not np.isnan(p_paired) else '—'
            d = f"{row['cohens_d']:.2f}"
            sig = "✅" if row.get('significant', False) else "❌"

            lines.append(f"{mod:<12} | {assoc:>16} | {prim:>14} | {diff:>10} | {t:>10} | {p_str:>10} | {t_paired:>10} | {p_paired_str:>12} | {d:>6} | {sig:>4}")

        lines.append("")
        lines.extend(_data_driven_finding(pd.concat(mac_fig3d), 'Macaque development'))

    # ── HUMAN ──────────────────────────────────────────────────────────────────
    lines.append("")
    lines.append("")
    lines.append("=" * 80)
    lines.append("2. HUMAN AGING (BIDS_Park)")
    lines.append("=" * 80)
    lines.append("")

    hum_main = [df for df in main_stats if 'Human' in df['species'].values[0] if not df.empty]

    if hum_main:
        n_subjects = hum_main[0]['n_subjects'].iloc[0] if 'n_subjects' in hum_main[0].columns else 'N/A'
        n_sessions = hum_main[0]['n_sessions'].iloc[0] if 'n_sessions' in hum_main[0].columns else 'N/A'
        lines.append("Dataset:")
        lines.append(f"  • {int(n_subjects)} subjects, {int(n_sessions)} sessions")
        lines.append(f"  • Age range: {hum_age_range}")
        lines.append("  • Elderly cohort (mean age ~85 years)")
        lines.append("")

    # Fig 3A, 3B text with extracted stats for Human
    lines.append("")
    lines.append("2a. Aging Trajectories (Isocortex)")
    lines.append("-" * 50)

    if hum_surface_pct is not None:
        lines.append(f"  • Total cortical surface area changed by {hum_surface_pct:.1f}% over the age range")
    if hum_thickness_pct is not None:
        lines.append(f"  • Cortical thickness changed by {hum_thickness_pct:.1f}% over the age range")
    if hum_volume_pct is not None:
        lines.append(f"  • Cortical volume changed by {hum_volume_pct:.1f}% over the age range")

    lines.append("")
    lines.append("Detailed trajectory statistics:")
    lines.append(f"  {'Modality':<15} | {'% Change':>12}")
    lines.append("-" * 30)
    if hum_surface_pct is not None:
        lines.append(f"  {'Surface':<15} | {hum_surface_pct:>11.1f}%")
    if hum_thickness_pct is not None:
        lines.append(f"  {'Thickness':<15} | {hum_thickness_pct:>11.1f}%")
    if hum_volume_pct is not None:
        lines.append(f"  {'Volume':<15} | {hum_volume_pct:>11.1f}%")

    # Isocortex table
    lines.append("")
    lines.append("")
    lines.append("2b. Isocortex — Aging Trajectories (LME)")
    lines.append("-" * 50)
    lines.append(f"{'Modality':<15} | {'n_subjects':>10} | {'n_sessions':>10} | {'Spline p':>10} | {'LME slope':>12} | {'LME p':>10}")
    lines.append("-" * 80)

    for df in main_stats:
        if 'Human' in df['species'].values[0]:
            mod = df['modality'].iloc[0] if 'modality' in df.columns else 'surface'
            n_sub = int(df['n_subjects'].iloc[0]) if 'n_subjects' in df.columns else '—'
            n_ses = int(df['n_sessions'].iloc[0]) if 'n_sessions' in df.columns else '—'
            gamm_p = df['gamm_p'].iloc[0] if 'gamm_p' in df.columns else np.nan
            lme_slope = df['lme_slope'].iloc[0] if 'lme_slope' in df.columns else np.nan
            lme_p = df['lme_p'].iloc[0] if 'lme_p' in df.columns else np.nan

            gamm_str = f"{gamm_p:.3f}" if not np.isnan(gamm_p) else '—'
            slope_str = f"{lme_slope:.2f}" if not np.isnan(lme_slope) else '—'
            p_str = f"{lme_p:.3f}" if not np.isnan(lme_p) else '—'
            if not np.isnan(lme_p) and lme_p < 0.001:
                p_str = "<0.001***"
            elif not np.isnan(lme_p) and lme_p < 0.01:
                p_str += "**"
            elif not np.isnan(lme_p) and lme_p < 0.05:
                p_str += "*"

            lines.append(f"{mod.capitalize():<15} | {n_sub:>10} | {n_ses:>10} | {gamm_str:>10} | {slope_str:>12} | {p_str:>10}")

    lines.append("")

    # FIG 3D Human
    hum_fig3d = [df for df in fig3d_stats if 'Human' in df['species'].values[0] if not df.empty]

    if hum_fig3d:
        lines.append("")
        lines.append("2c. Association vs Primary Cortex — Aging Comparison")
        lines.append("-" * 100)
        lines.append(f"{'Modality':<12} | {'Association (%)':>16} | {'Primary (%)':>14} | {'Diff (%)':>10} | {'Welch t':>10} | {'Welch p':>10} | {'Paired t':>10} | {'Paired p':>12} | {'d':>6} | {'Sig':>4}")
        lines.append("-" * 120)

        for _, row in pd.concat(hum_fig3d).iterrows():
            mod = row.get('modality', 'surface').capitalize()
            assoc = f"{row['assoc_pct']:.2f} ± {row['assoc_sem']:.2f}"
            prim = f"{row['primary_pct']:.2f} ± {row['primary_sem']:.2f}"
            diff = f"{row['difference']:.2f}"
            t = f"{row['t']:.2f}"
            p = row['p']
            p_str = f"{p:.4f}" if p >= 0.001 else "<0.001***"
            t_paired = f"{row['t_paired']:.2f}" if not np.isnan(row['t_paired']) else '—'
            p_paired = row['p_paired']
            p_paired_str = f"{p_paired:.4f}" if not np.isnan(p_paired) and p_paired >= 0.001 else "<0.001***" if not np.isnan(p_paired) else '—'
            d = f"{row['cohens_d']:.2f}"
            sig = "✅" if row.get('significant', False) else "❌"

            lines.append(f"{mod:<12} | {assoc:>16} | {prim:>14} | {diff:>10} | {t:>10} | {p_str:>10} | {t_paired:>10} | {p_paired_str:>12} | {d:>6} | {sig:>4}")

        lines.append("")
        lines.extend(_data_driven_finding(pd.concat(hum_fig3d), 'Human aging'))

    # ── SUMMARY ──────────────────────────────────────────────────────────────────
    lines.append("")
    lines.append("")
    lines.append("=" * 80)
    lines.append("3. SUMMARY — Evolutionary and Lifespan Implications")
    lines.append("=" * 80)
    lines.append("")
    lines.append("Macaque Development (2.5–30.6 years):")
    lines.append("  → Primary cortex: GROWTH across all modalities")
    lines.append("  → Association cortex: STABLE or DECLINING")
    lines.append("  → Interpretation: Association cortex has PROTRACTED development, maturing")
    lines.append("    later than primary sensory/motor areas. This recapitulates the evolutionary")
    lines.append("    expansion gradient described by Hill et al. (2010).")
    lines.append("")
    lines.append("Human Aging (21–97 years):")
    lines.append("  → Both association and primary cortex: DECLINE with age")
    lines.append("  → Association cortex: GREATER DECLINE than primary cortex (especially volume)")
    lines.append("  → Interpretation: Higher-order association areas are MORE VULNERABLE to")
    lines.append("    age-related atrophy, consistent with the anterior-to-posterior gradient")
    lines.append("    of cortical aging (Fjell et al., 2009; Storsve et al., 2014).")
    lines.append("")
    lines.append("Cross-species insight:")
    lines.append("  → Association cortex is DEVELOPMENTALLY PROTRACTED in macaques")
    lines.append("  → Association cortex is AGING-SENSITIVE in humans")
    lines.append("  → Same regions (PFC, posterior parietal) show opposite trajectories across")
    lines.append("    the lifespan: delayed maturation → accelerated decline")

    # ── LEGEND ──────────────────────────────────────────────────────────────────
    lines.append("")
    lines.append("")
    lines.append("=" * 80)
    lines.append("4. STATISTICAL SIGNIFICANCE LEGEND")
    lines.append("=" * 80)
    lines.append("")
    lines.append("***  p < 0.001   (highly significant)")
    lines.append(" **  p < 0.01    (significant)")
    lines.append("  *  p < 0.05    (marginally significant)")
    lines.append(" ⚠️   p < 0.05   (significant only in paired test, not Welch)")
    lines.append(" ❌  Not significant")
    lines.append(" ✅  Yes        (significant)")
    lines.append("  —  Not available")

    lines.append("")
    lines.append("")
    lines.append("=" * 80)
    lines.append("END OF REPORT")
    lines.append("=" * 80)

    # Save
    report_path = opj(out_dir, 'longitudinal_report.txt')
    with open(report_path, 'w') as f:
        f.write('\n'.join(lines))
    print(f"\n  Report → {report_path}")
    return report_path


# ══════════════════════════════════════════════════════════════════════════════
# STEP 6 — Figure 3 (main) + Supplementary % change figure + stats text file
# ══════════════════════════════════════════════════════════════════════════════

# (modality key, metric column, y label, column title) — column order of the figures
FIG3_MODALITIES = [
    ('surface',   'surface_area_mm2', 'Surface area (mm²)',      'Surface area'),
    ('thickness', 'thickness_mm',     'Cortical thickness (mm)', 'Cortical thickness'),
    ('volume',    'volume_mm3',       'Volume (mm³)',            'Volume'),
]
# Vertical spacing of Figure 3: rows a bit closer than the 0.55 used before
FIG3_HSPACE = 0.38
FIG3_ROW_SCALE = 0.92      # figure height per row relative to panel_h
# Species shown in the association-vs-primary rows (Human g–i, Macaque j–l; the human row,
# former Supp. Fig. 11, moved into Figure 3 on 2026-11-29)
FIG3_ASSOC_SPECIES = ('Human', 'Macaque')
# x axis of an association-vs-primary row: BIDS_Park is an accelerated longitudinal design
# (baseline ages ~20-90 y), so its % change is drawn against the years from baseline
FIG3_ASSOC_X_FROM_BASELINE = ('Human',)

_FIG_RC = {"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
           "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.8,
           "xtick.major.width": 0.8, "ytick.major.width": 0.8}


def _fmt_p(p):
    return 'p<0.001' if p < 0.001 else f'p={p:.3f}'


def _assoc_primary_test(assoc, prim):
    """Paired t-test on the last % change per subject, association − primary
    (same test as run_fig3d_assoc_vs_primary)."""
    from scipy import stats as _st
    a = assoc.groupby("subject")["pct"].last()
    p = prim.groupby("subject")["pct"].last()
    common = sorted(set(a.index) & set(p.index))
    out = dict(n=len(common), assoc_pct=a.mean(), primary_pct=p.mean(),
               t=np.nan, p=np.nan, dz=np.nan)
    if len(common) >= 2:
        d = a.loc[common].to_numpy() - p.loc[common].to_numpy()
        out['t'], out['p'] = _st.ttest_1samp(d, 0)
        sd = np.std(d, ddof=1)
        out['dz'] = np.mean(d) / sd if sd > 0 else np.nan
    return out


def _region_spec(region, sp):
    """Region shown for species `sp`: a dict {species: name} or one name for all.
    A name of FIG3_REGION_SETS = composite; any other name = one atlas region."""
    return region.get(sp) if isinstance(region, dict) else region


def _fit_fig3_panels(species_rows, region, atlas_level, hemisphere, min_sessions, modalities):
    """{(species, modality): dict(rdf, gamm, lme, region, info) or None}, one fit per panel.
    region: one atlas region at `atlas_level` (e.g. 'Isocortex', former Fig. 3), or a
    FIG3_REGION_SETS name (composite, see composite_region_rows), or {species: either}."""
    from Statistics.Group_fMRI.EDNiX_longitudinal import prepare_longitudinal, fit_gamm, fit_lme
    fits = {}
    for sp, morph, age_df, age_col, _ in species_rows:
        reg = _region_spec(region, sp)
        for mod, metric_col, _, _ in modalities:
            df_mod = morph.get(mod, pd.DataFrame()) if morph else pd.DataFrame()
            fits[(sp, mod)] = None
            if df_mod is None or df_mod.empty or reg is None:
                continue
            info, level = None, atlas_level
            if reg in FIG3_REGION_SETS:
                df_mod, info = composite_region_rows(morph, mod, reg, hemisphere=hemisphere)
                level = info['level']
                if df_mod.empty:
                    print(f"  [Fig3/{sp}_{mod}] {reg}: no composite ({info})")
                    continue
            m = prepare_longitudinal(df_mod, age_df, age_col, atlas_level=level,
                                     hemisphere=hemisphere, regions=[reg],
                                     min_sessions=min_sessions, label=f'Fig3/{sp}_{mod}')
            if m.empty:
                continue
            rdf = m[m['region'] == reg].copy()
            fits[(sp, mod)] = dict(rdf=rdf, age_col=age_col, region=reg, info=info,
                                   gamm=fit_gamm(rdf, metric_col, age_col, min_sessions,
                                                 spline_df=FIG3_SPLINE_DF,
                                                 curve_min_sessions=FIG3_CURVE_MIN_SESSIONS),
                                   lme=fit_lme(rdf, metric_col, age_col, min_sessions))
    return fits


def _panel_tools(fig):
    import string
    letters = iter(string.ascii_lowercase)

    def letter(ax):
        L = next(letters)
        ax.text(-0.27, 1.10, L, transform=ax.transAxes,
                fontsize=12, fontweight='bold', va='bottom', ha='left')
        return L

    def empty(ax, msg):
        ax.text(0.5, 0.5, msg, ha='center', va='center', fontsize=7,
                color='0.5', transform=ax.transAxes)
        ax.set_xticks([]); ax.set_yticks([])

    def row_label(ax, txt):
        ax.annotate(txt, xy=(-0.42, 0.5), xycoords='axes fraction', rotation=90,
                    ha='center', va='center', fontsize=9, fontweight='bold')
    return letter, empty, row_label


def _save(fig, out_path):
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    paths = []
    for ext, kw in (('png', dict(dpi=300)), ('pdf', {})):
        fig.savefig(f'{out_path}.{ext}', bbox_inches='tight', **kw)
        paths.append(f'{out_path}.{ext}')
    return paths


def figure3_stats(species_rows, region=None, atlas_level=ATLAS_LEVEL,
                  hemisphere='left', min_sessions=MIN_SESSIONS, modalities=None,
                  assoc_species=None, primary_regions=None, association_regions=None,
                  title='FIGURE 3'):
    """
    Every number of Figure 3, without drawing (paper_stats.figure3):
      a–f  one trajectory fit per (species, modality): spline LMM (gamm) + linear LME,
           region per species = FIG3_MAIN_REGIONS (association cortex, both species)
           unless `region` is given (one name, or {species: name}; 'Isocortex' = former
           Figure 3)
      g–l  association vs primary % change of each assoc_species (Human g–i, years from
           baseline; Macaque j–l) + paired t-test (assoc_species='' : no such row, e.g. the
           complementary Supplementary figure)
    Panels lettered row by row as on the figure. Returns a dict read by draw_figure3:
    panels (list, figure order), report (lines of Figure_3_stats.txt), text (the file),
    table (one row per panel).
    """
    region              = FIG3_MAIN_REGIONS if region is None else region
    modalities          = FIG3_MODALITIES if modalities is None else modalities
    assoc_species       = FIG3_ASSOC_SPECIES if assoc_species is None else assoc_species
    primary_regions     = PRIMARY_REGIONS if primary_regions is None else primary_regions
    association_regions = ASSOCIATION_REGIONS if association_regions is None else association_regions

    fits = _fit_fig3_panels(species_rows, region, atlas_level, hemisphere, min_sessions, modalities)
    if isinstance(assoc_species, str):
        assoc_species = (assoc_species,) if assoc_species else ()
    assoc_rows = [r for sp in assoc_species for r in species_rows if r[0] == sp]
    letters = iter('abcdefghijklmnopqrstuvwxyz')
    panels, report, rows = [], [], []

    for r, (sp, morph, age_df, age_col, label) in enumerate(species_rows):
        reg = _region_spec(region, sp)
        for c, (mod, metric_col, metric_label, col_title) in enumerate(modalities):
            L = next(letters)
            f = fits[(sp, mod)]
            panels.append(dict(kind='trajectory', letter=L, row=r, col=c, species=sp,
                               label=label, region=reg, modality=mod, metric_col=metric_col,
                               metric_label=metric_label, col_title=col_title,
                               age_col=age_col, fit=f))
            if f is None:
                report.append(f"{L}  {sp} {reg} {col_title}: no data")
                rows.append(dict(panel=L, species=sp, region=reg, modality=mod,
                                 kind='trajectory'))
            else:
                report.append(_traj_report_line(
                    L, f"{sp} {reg.lower()} cortex" if reg in FIG3_REGION_SETS else f"{sp} {reg}",
                    col_title, metric_label, f))
                g, lm, rdf = f['gamm'] or {}, f['lme'] or {}, f['rdf']
                info = f['info'] or {}
                rows.append(dict(panel=L, species=sp, region=reg, modality=mod,
                                 kind='trajectory',
                                 atlas_level=info.get('level', atlas_level),
                                 regions_summed=', '.join(info.get('matched', [reg])),
                                 regions_missing=', '.join(info.get('missing', [])),
                                 composite=info.get('weighting', ''),
                                 n_subjects=rdf['subject'].nunique(), n_sessions=len(rdf),
                                 gamm_edf=g.get('edf'), gamm_lr=g.get('lr_stat'),
                                 gamm_p_age=g.get('p_age'),
                                 gamm_lr_nonlinear=g.get('lr_nonlinear'),
                                 gamm_p_nonlinear=g.get('p_nonlinear'),
                                 lme_slope_per_year=lm.get('slope_per_unit'),
                                 lme_se_per_year=lm.get('se_per_unit'),
                                 lme_p_slope=lm.get('p_slope'),
                                 lme_r2_marginal=lm.get('r2_marginal')))

    for k, (sp, morph, age_df, age_col, label) in enumerate(assoc_rows):
        r = len(species_rows) + k
        for c, (mod, metric_col, metric_label, col_title) in enumerate(modalities):
            L = next(letters)
            res = assoc_primary_trajectories(morph, age_df, primary_regions,
                                             association_regions, species_label=sp,
                                             data_key=mod)
            if res is not None and sp in FIG3_ASSOC_X_FROM_BASELINE:
                res = (_from_baseline(res[0]), _from_baseline(res[1]), res[2])
            st = None if res is None else _assoc_primary_test(res[0], res[1])
            panels.append(dict(kind='assoc', letter=L, row=r, col=c, species=sp, label=label,
                               modality=mod, col_title=col_title, res=res, test=st,
                               age_label=('Years from baseline' if sp in FIG3_ASSOC_X_FROM_BASELINE
                                          else 'Age (years)')))
            if res is None:
                report.append(f"{L}  {sp} association vs primary, {col_title}: no data")
                rows.append(dict(panel=L, species=sp, modality=mod, kind='assoc_vs_primary'))
            else:
                report.append(
                    f"{L}  {sp} association vs primary, {col_title}: n={st['n']} subjects; "
                    f"last-session % change association {st['assoc_pct']:.2f}% vs primary "
                    f"{st['primary_pct']:.2f}%; paired t({max(st['n'] - 1, 0)})={st['t']:.2f}, "
                    f"{_fmt_p(st['p'])}, dz={st['dz']:.2f}")
                rows.append(dict(panel=L, species=sp, modality=mod, kind='assoc_vs_primary',
                                 n_subjects=st['n'], assoc_pct=st['assoc_pct'],
                                 primary_pct=st['primary_pct'], t=st['t'], p=st['p'],
                                 dz=st['dz']))

    text = _figure3_text(report, species_rows, region, fits, atlas_level, hemisphere,
                         min_sessions, tuple(r[0] for r in assoc_rows),
                         primary_regions, association_regions, title=title)
    return dict(panels=panels, report=report, text=text, table=pd.DataFrame(rows),
                ncols=len(modalities), nrows=len(species_rows) + len(assoc_rows))


def draw_figure3(stats, out_dir, panel_w=3.4, panel_h=2.7, name='Figure3'):
    """
    Main Figure 3 (4 x 3, a given metric aligned in each column), from figure3_stats:
      a–c  Human trajectories, association cortex   (surface | thickness | volume)
      d–f  Macaque trajectories, association cortex
      g–l  Association vs primary cortex, % change from baseline (Human g–i, Macaque j–l)
    Trajectory panels: individual subjects + spline-LMM fit ± 95% CI; inset = linear
    LME slope per year and its p. Association panels: inset = paired-test p.
    Writes <name>.png (300 dpi) and <name>.pdf; returns the paths.
    """
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    from Statistics.Group_fMRI.EDNiX_longitudinal import draw_longitudinal
    from Tools.ednix_bids_tools import PAPER_RC

    ncols, nrows = stats['ncols'], stats['nrows']
    rc = dict(PAPER_RC); rc.update(_FIG_RC)
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(panel_w * ncols + 0.6, panel_h * nrows * FIG3_ROW_SCALE))
        gs  = gridspec.GridSpec(nrows, ncols, figure=fig, hspace=FIG3_HSPACE, wspace=0.42,
                                left=0.11, right=0.99, top=0.95, bottom=0.07)
        letter, empty, row_label = _panel_tools(fig)

        for P in stats['panels']:
            ax = fig.add_subplot(gs[P['row'], P['col']])
            letter(ax)
            if P['kind'] == 'trajectory':
                f = P['fit']
                if f is None:
                    empty(ax, f"no {P['modality']} data")
                else:
                    draw_longitudinal(ax, f['rdf'], P['metric_col'], P['age_col'], f['gamm'],
                                      f['lme'], age_label='Age (years)',
                                      metric_label=P['metric_label'],
                                      stats_fontsize=7, inset='slope')
                if P['row'] == 0:
                    ax.set_title(P['col_title'], fontweight='bold', pad=12)
                if P['col'] == 0:
                    reg = P.get('region')
                    row_label(ax, P['label'] if reg in (None, 'Isocortex')
                              else f"{P['label']}\n{reg.lower()} cortex")
            else:
                res, st = P['res'], P['test']
                if res is None:
                    empty(ax, 'association / primary regions not found')
                else:
                    draw_assoc_vs_primary(ax, *res, legend_fontsize=7,
                                          age_label=P.get('age_label', 'Age (years)'))
                    if P['col'] or P['row'] > min(Q['row'] for Q in stats['panels']
                                                   if Q['kind'] == 'assoc'):
                        lg_ = ax.get_legend()
                        if lg_ is not None:
                            lg_.remove()
                    ax.set_ylabel(f"% {res[2].lower()} change")
                    if not np.isnan(st['p']):
                        ax.text(0.97, 0.03, f"paired {_fmt_p(st['p'])}", transform=ax.transAxes,
                                ha='right', va='bottom', fontsize=7)
                if P['col'] == 0:
                    row_label(ax, f"{P['label']}\nassoc. vs primary")

        os.makedirs(out_dir, exist_ok=True)
        paths = _save(fig, opj(out_dir, name))
        plt.close(fig)
    return paths


def plot_figure3(species_rows, out_dir, region=None, atlas_level=ATLAS_LEVEL,
                 hemisphere='left', min_sessions=MIN_SESSIONS, modalities=None,
                 assoc_species=None, primary_regions=None, association_regions=None,
                 panel_w=3.4, panel_h=2.7, name='Figure3'):
    """figure3_stats + draw_figure3 + <name>_stats.txt (every number of the panels:
    model, n, LRT, R²m, % change, t, dz). Used by
    sensitivity_analysis/longitudinal/longitudinal_all_outputs.py; the paper goes
    through paper_stats.figure3 / paper_figures.figure3 (same functions)."""
    stats = figure3_stats(species_rows, region=region, atlas_level=atlas_level,
                          hemisphere=hemisphere, min_sessions=min_sessions,
                          modalities=modalities, assoc_species=assoc_species,
                          primary_regions=primary_regions,
                          association_regions=association_regions)
    paths = draw_figure3(stats, out_dir, panel_w=panel_w, panel_h=panel_h, name=name)
    txt = opj(out_dir, f'{name}_stats.txt')
    with open(txt, 'w') as fh:
        fh.write(stats['text'])
    paths.append(txt)
    print(f"  [Figure 3] → {', '.join(paths)}")
    return paths


def _traj_report_line(L, sp, col_title, metric_label, f):
    g, l, rdf = f['gamm'], f['lme'], f['rdf']
    unit = metric_label.split('(')[-1].rstrip(')') if '(' in metric_label else ''
    parts = [f"{L}  {sp} {col_title}: n={rdf['subject'].nunique()} subjects, {len(rdf)} sessions"]
    if g:
        parts.append(f"curve: {g.get('shape', 'spline')} (BIC "
                     + ", ".join(f"df{k}={v:.1f}" for k, v in g.get('bic', {}).items())
                     + f"); age effect LRT chi2({g['edf']:.0f})={g['lr_stat']:.2f}, {_fmt_p(g['p_age'])}")
        if not np.isnan(g.get('p_nonlinear', np.nan)):
            parts.append(f"non-linearity (spline vs linear) LRT chi2({g['edf'] - 1:.0f})="
                         f"{g['lr_nonlinear']:.2f}, {_fmt_p(g['p_nonlinear'])}")
    if l and 'slope_per_unit' in l:
        parts.append(f"linear LME slope={l['slope_per_unit']:.4g} ± {l['se_per_unit']:.2g} (SE) {unit}/year, "
                     f"{_fmt_p(l['p_slope'])}, marginal R²={l['r2_marginal']:.3f}"
                     + (f" [statsmodels failed: {l['fallback']}]" if l.get('fallback') else ""))
    return '; '.join(parts)


def _region_desc(reg, fits, species, modalities, atlas_level):
    """'<set> = r1 + r2 (level L, ...)' for a composite, '<region>, level L' otherwise."""
    if reg not in FIG3_REGION_SETS:
        return f"{reg}, atlas {ATLAS_NAME} level {atlas_level}"
    infos = [fits[(species, m[0])]['info'] for m in modalities
             if fits.get((species, m[0])) and fits[(species, m[0])]['info']]
    if not infos:
        return f"{reg} cortex = {' + '.join(FIG3_REGION_SETS[reg])} (not found)"
    i0 = infos[0]
    w = next((i['weighting'] for i in infos if i['set'] and 'mean' in str(i['weighting'])),
             'surface-weighted mean')
    miss = sorted({m for i in infos for m in i['missing']})
    return (f"{reg} cortex = {' + '.join(i0['matched'])} (atlas {ATLAS_NAME} level "
            f"{i0['level']}; surface area and volume summed, thickness {w}"
            + (f"; NOT FOUND: {', '.join(miss)}" if miss else "") + ")")


def _figure3_text(report, species_rows, region, fits, atlas_level, hemisphere, min_sessions,
                  assoc_species, primary_regions, association_regions, title='FIGURE 3'):
    ntraj = 3 * len(species_rows)
    last = 'abcdefghijklmnopqrstuvwxyz'[ntraj - 1]
    used = sorted({str(f['rdf']['hemisphere'].iloc[0]) for f in fits.values()
                   if f is not None and 'hemisphere' in f['rdf'] and len(f['rdf'])})
    data = [f"  a–{last}: hemisphere used = {', '.join(used) or '?'} (requested: {hemisphere}; "
            "'bilateral' when the data hold no left hemisphere); subjects with >= "
            f"{min_sessions} sessions; a session lacking one region of a composite is dropped."]
    for sp, *_ in species_rows:
        data.append(f"    {sp}: " + _region_desc(_region_spec(region, sp), fits, sp,
                                                    FIG3_MODALITIES, atlas_level))
    for k, sp_a in enumerate(assoc_species):
        a0 = ntraj + 3 * k
        data.append(f"  {'abcdefghijklmnopqrstuvwxyz'[a0]}–"
                    f"{'abcdefghijklmnopqrstuvwxyz'[a0 + 2]}: {sp_a}; "
                    f"association = {', '.join(association_regions)}; primary = "
                    f"{', '.join(primary_regions)} (summed within group, finest available atlas "
                    "level among 3/4/2, left hemisphere when available).")
    return '\n'.join([
        f"{title} — panel statistics (moved out of the figure)",
        "=" * 70,
        f"Generated {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        "",
        "Data",
        *data,
        "",
        "Models",
        f"  Curve ± band (a–{last}): linear mixed model of age with a subject random intercept, "
        "fitted by maximum likelihood; the shape of the age curve (linear, quadratic, cubic, "
        "or cubic B-spline with one interior knot = 1 to 4 df) is chosen per panel by the "
        "Bayesian information criterion (rule fixed a priori, same for every panel and "
        "species); 95% pointwise confidence band from the fixed-effect covariance. Age "
        "effect: likelihood-ratio test against the intercept-only model (chi2, df of the "
        "chosen curve; conditional on the BIC choice, so descriptive); non-linearity: LRT "
        "chosen curve vs linear (chi2, df - 1), only when a non-linear curve is chosen.",
        f"  Inset (a–{last}): slope of the linear mixed model metric ~ age + (1|subject) (ML), "
        "per year, Wald p; replaced by 'non-linear' + LRT p when the non-linearity test is "
        "significant (p < 0.05), since a single slope would misdescribe the trajectory. "
        "Marginal R² after Nakagawa & Schielzeth (2013).",
        *(["  Association vs primary panels: % change from each subject's first session; "
           "curves = individual subjects, thick line = mean ± SEM on a common age grid (drawn "
           "where >= 3 subjects contribute). Inset p: paired t-test, association − primary, "
           "on the last-session % change."] if assoc_species else []),
        "",
        "Caveats",
        "  The age slope pools within-subject change and between-subject age differences "
        "(accelerated longitudinal design). To separate them, model baseline age and time since "
        "baseline (Morrell et al., 2009, Stat Med).",
        "  Model choice: a penalised GAMM with REML smoothness selection (mgcv; Wood, 2017) is "
        "the reference, but EDNiX has no R dependency. pygam selects smoothness by GCV/UBRE, "
        "only approximates a subject random intercept with a ridge-penalised factor, and "
        "documents its p-values as too small when smoothness is estimated. The fixed-df "
        "regression spline in a mixed model has nested, fixed-df likelihood-ratio tests.",
        "",
        "Panels",
        *[f"  {line}" for line in report],
        "",
    ])


def plot_figure3_supp_pct_change(species_rows, out_dir, region='Isocortex',
                                 atlas_level=ATLAS_LEVEL, hemisphere='left',
                                 min_sessions=MIN_SESSIONS, modalities=None,
                                 panel_w=3.4, panel_h=2.7):
    """
    Supplementary figure: % change from each subject's first session, one row per
    species (order of species_rows), columns = modalities (same as Figure 3).
    Writes FigureS3_pct_change.png/.pdf; returns the paths.
    """
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    from Statistics.Group_fMRI.EDNiX_longitudinal import draw_pct_change
    from Tools.ednix_bids_tools import PAPER_RC

    modalities = FIG3_MODALITIES if modalities is None else modalities
    fits = _fit_fig3_panels(species_rows, region, atlas_level, hemisphere, min_sessions, modalities)
    rc = dict(PAPER_RC); rc.update(_FIG_RC)
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(panel_w * len(modalities) + 0.6, panel_h * len(species_rows)))
        gs  = gridspec.GridSpec(len(species_rows), len(modalities), figure=fig, hspace=0.55,
                                wspace=0.42, left=0.11, right=0.99, top=0.92, bottom=0.1)
        letter, empty, row_label = _panel_tools(fig)
        for r, (sp, morph, age_df, age_col, label) in enumerate(species_rows):
            for c, (mod, metric_col, metric_label, col_title) in enumerate(modalities):
                ax = fig.add_subplot(gs[r, c])
                letter(ax)
                f = fits[(sp, mod)]
                if f is None or not draw_pct_change(ax, f['rdf'], metric_col, age_col, 'Age (years)'):
                    empty(ax, 'no subject with ≥ 2 sessions')
                if r == 0:
                    ax.set_title(col_title, fontweight='bold', pad=12)
                if c == 0:
                    row_label(ax, f"{label}\n% change")
        paths = _save(fig, opj(out_dir, 'FigureS3_pct_change'))
        plt.close(fig)
    print(f"  [Figure S3] → {', '.join(paths)}")
    return paths


# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

def load_figure3_data():
    """Inputs of Figure 3: (species, morphometry, age table, age column, row label) per
    trajectory row, Human then Macaque (the Macaque row also gives panels g–i)."""
    mac_paths, _ = _build_atlas_paths(['Macaque'])
    mac_morph = load_morphometry({'Macaque': MACAQUE_BIDS_DIRS}, mac_paths,
                                 regions_of_interest=REGIONS)
    mac_age = format_macaque_age(MACAQUE_EXCEL)
    hum_paths, _ = _build_atlas_paths(['Human'])
    hum_morph = load_morphometry({'Human': HUMAN_BIDS_DIRS}, hum_paths,
                                 regions_of_interest=REGIONS)
    hum_age = format_human_age(HUMAN_BIDS_DIRS, age_prefix=HUMAN_AGE_PREFIX)
    return [
        ('Human',   hum_morph, hum_age, 'age',       'Human'),
        ('Macaque', mac_morph, mac_age, 'age_years', 'Macaque'),
    ]
