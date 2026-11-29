"""fig4_bins_plots.py -- what the noise bins of fig4_noise_dose.py look like, and whether species stay
identifiable in them (Clément, 2026-11-27).

Groups: 'all' (every run of input_runs/, = the all-runs figure maps), 'selected' (round-final kept
runs) and bin 1..B (same bins as fig4_noise_dose.py: runs ranked within each dataset by their r with
the round-final selection criterion, np.array_split into B equal bins; bin 1 = closest). For every
group and dataset, the 3D map = voxelwise mean of the Fisher-z run maps (as fig4_3d_control.py).

Figures (~/ednix_release_v4/fig4_bins/):
  profiles.png     dataset x value matrix of the z-scored profiles, one panel per group
  similarity.png   dataset x dataset Pearson r of those profiles, one panel per group
  species.png      a mean r same species / other dataset (3 pairs: Macaque, Marmoset, Human) and
                     mean r between species, per group;
                   b identifiability gap = a(same) - a(between), raw profiles and residuals against
                     the GENERAL LOSO common profile (all-runs maps, as fig4_noise_dose --common
                     general); c sibling hits = datasets (of the 6 with a sibling) whose most similar
                     dataset is the other dataset of their species;
                   d species distance (1 - r of species means) vs MRCA age, one line per group.
                   Size control (grey, 5-95 %): bins vs random partitions of every dataset into B bins of
                   the same sizes; selected vs random draws of as many runs per dataset.
  surfaces.png     mean map of every group on the inflated surface of each species, one colour range
                   per dataset shared by its groups (render_common_scale of the pipeline, Fig 5a code).
Tables: fig4_bins_stats.txt / .xlsx. P_high = (1 + #null >= obs) / (n + 1); 'selected - all' is
compared with 'random draw - all'.

    python fig4_bins_plots.py [--bins 5] [--perm 100] [--no-surface] [OUTPUT_ROOT]
Needs fig4_3d_control.py and fig4_noise_dose.py in the same folder.
"""
import argparse
import contextlib
import io
import itertools
import os
import shutil
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig4_3d_control as F  # noqa: E402
import fig4_noise_dose as N  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SEED = 0
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


# ── identifiability statistics of one group ──────────────────────────────────────────────────
def group_stats(prof, sp_of_ds, sps, Cs):
    """prof {d: z profile}. Returns same / between mean r, gap raw, gap residual (vs fixed LOSO
    common Cs), sibling hits, species distance matrix."""
    ds_ = sorted(prof)
    res = {d: F.resid(prof[d], Cs[sp_of_ds[d]]) for d in ds_}
    out = {}
    for tag, P in (('raw', prof), ('res', res)):
        same, betw = [], []
        for a, b in itertools.combinations(ds_, 2):
            (same if sp_of_ds[a] == sp_of_ds[b] else betw).append(F._corr(P[a], P[b]))
        out[f'r_same_{tag}'], out[f'r_between_{tag}'] = np.mean(same), np.mean(betw)
        out[f'gap_{tag}'] = np.mean(same) - np.mean(betw)
        hits, n = 0, 0
        for a in ds_:
            sib = [b for b in ds_ if b != a and sp_of_ds[b] == sp_of_ds[a]]
            if not sib:
                continue
            others = [b for b in ds_ if b != a]
            best = max(others, key=lambda b: F._corr(P[a], P[b]))
            hits += best in sib
            n += 1
        out[f'sibling_{tag}'] = hits
    out['n_sibling'] = n
    M = F.species_means(prof, sp_of_ds, sps)
    out['Dsp'] = F.dist_corr(M)
    return out


SCALARS = ('r_same_raw', 'r_between_raw', 'gap_raw', 'sibling_raw',
           'r_same_res', 'r_between_res', 'gap_res', 'sibling_res')


# ── plots ────────────────────────────────────────────────────────────────────────────────────
def _ds_order(labels, sp_of_ds, sps, sets):
    return sorted(sets, key=lambda d: (sps.index(sp_of_ds[d]), labels[d]))


def _value_names(c):
    return [str(x) for x in c['common']]


def plot_profiles(out, groups, profs, order, labels, names, col_order):
    n = len(groups)
    fig, axes = plt.subplots(1, n, figsize=(2.6 * n + 1, 0.32 * len(order) + 2.2), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, g in zip(axes, groups):
        M = np.vstack([profs[g][d] for d in order])[:, col_order]
        im = ax.imshow(M, cmap='RdBu_r', vmin=-2.5, vmax=2.5, aspect='auto', interpolation='nearest')
        ax.set_title(g, fontsize=9)
        ax.set_xticks([])
        ax.axvline(len(col_order) / 2 - 0.5, color='k', lw=0.6)
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels([labels[d] for d in order], fontsize=7)
    fig.colorbar(im, ax=axes, fraction=0.02, label='profile (z)')
    fig.suptitle('Group profiles per bin (left block P80, right block P20; columns in region order)',
                 fontsize=10)
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)


def plot_similarity(out, groups, profs, order, labels, sp_of_ds):
    n = len(groups)
    fig, axes = plt.subplots(1, n, figsize=(2.6 * n + 1, 3.4))
    axes = np.atleast_1d(axes)
    edges = [i + 0.5 for i in range(len(order) - 1) if sp_of_ds[order[i]] != sp_of_ds[order[i + 1]]]
    for k, (ax, g) in enumerate(zip(axes, groups)):
        R = np.array([[F._corr(profs[g][a], profs[g][b]) for b in order] for a in order])
        im = ax.imshow(R, cmap='RdBu_r', vmin=-1, vmax=1, interpolation='nearest')
        for e in edges:
            ax.axhline(e, color='k', lw=0.5)
            ax.axvline(e, color='k', lw=0.5)
        ax.set_title(g, fontsize=9)
        ax.set_xticks([])
        ax.set_yticks(range(len(order)) if k == 0 else [])
        if k == 0:
            ax.set_yticklabels([labels[d] for d in order], fontsize=6)
    fig.colorbar(im, ax=axes, fraction=0.02, label='r between dataset profiles')
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)


def plot_species(out, groups, obs, null, sps, Dp, B):
    from Paper.analysis import paper_style as ps
    x = np.arange(len(groups))
    fig, axes = plt.subplots(1, 4, figsize=(17, 3.8))
    ink, grey = '#222222', '#BBBBBB'

    def band(ax, key):
        for i, g in enumerate(groups):
            nl = null.get(g)
            if nl is None:
                continue
            v = np.array([z[key] for z in nl])
            ax.plot([i, i], np.percentile(v, [5, 95]), color=grey, lw=6, solid_capstyle='round',
                    zorder=1)
            ax.plot(i, np.median(v), 'o', color='white', mec=grey, ms=5, zorder=2)

    ax = axes[0]
    for key, mk, lab in (('r_same_raw', 'o', 'same species, other dataset'),
                         ('r_between_raw', 's', 'between species')):
        band(ax, key)
        ax.plot(x, [obs[g][key] for g in groups], mk + '-', color=ink, lw=1.5, ms=6, label=lab,
                zorder=3, mfc=ink if mk == 'o' else 'white')
    ax.set_ylabel('mean r of dataset profiles')
    ax.legend(fontsize=7, frameon=False)
    ax.set_title('a  similarity', loc='left', fontsize=10)
    ax = axes[1]
    for key, mk, lab in (('gap_raw', 'o', 'raw profiles'),
                         ('gap_res', 's', 'residuals (general LOSO common)')):
        band(ax, key)
        ax.plot(x, [obs[g][key] for g in groups], mk + '-', color=ink, lw=1.5, ms=6, label=lab,
                zorder=3, mfc=ink if mk == 'o' else 'white')
    ax.axhline(0, color='#888888', lw=0.6)
    ax.set_ylabel('r same species - r between species')
    ax.legend(fontsize=7, frameon=False)
    ax.set_title('b  species identifiability', loc='left', fontsize=10)
    ax = axes[2]
    nsib = obs[groups[0]]['n_sibling']
    for key, mk, lab in (('sibling_raw', 'o', 'raw'), ('sibling_res', 's', 'residuals')):
        band(ax, key)
        ax.plot(x, [obs[g][key] for g in groups], mk + '-', color=ink, lw=1.5, ms=6, label=lab,
                zorder=3, mfc=ink if mk == 'o' else 'white')
    ax.set_ylim(-0.3, nsib + 0.3)
    ax.set_ylabel(f'sibling is the nearest dataset (of {nsib})')
    ax.legend(fontsize=7, frameon=False)
    ax.set_title('c  sibling hits', loc='left', fontsize=10)
    for a_ in axes[:3]:
        a_.set_xticks(x)
        a_.set_xticklabels(groups, rotation=45, ha='right', fontsize=8)
        a_.spines[['top', 'right']].set_visible(False)
    ax = axes[3]
    iu = np.triu_indices(len(sps), 1)
    age = Dp[iu]
    blues = plt.get_cmap('Blues')
    for g in groups:
        if g == 'all':
            kw = dict(color='#555555', lw=2, ls='--')
        elif g == 'selected':
            kw = dict(color=ps.SPECIES_COLORS.get('Macaque', '#E7298A'), lw=2)
        else:
            b = int(g.replace('bin', ''))
            kw = dict(color=blues(0.35 + 0.6 * (b - 1) / max(B - 1, 1)), lw=1.3)
        y = obs[g]['Dsp'][iu]
        ua = np.unique(age)                               # several pairs share one MRCA age
        ax.plot(age, y, 'o', ms=2.5, alpha=0.6, color=kw['color'])
        ax.plot(ua, [y[age == a].mean() for a in ua], '-', label=g, **kw)
    ax.set_xlabel('MRCA age (Mya)')
    ax.set_ylabel('species distance (1 - r); line = mean per age')
    ax.legend(fontsize=7, frameon=False, ncol=2)
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('d  species distance vs divergence', loc='left', fontsize=10)
    fig.text(0.01, -0.04, 'Grey: size control, 5-95 % and median (bins: random partitions into bins of '
             'the same sizes; selected: random draws of as many runs). Bin 1 = closest to the '
             'selection criterion.', fontsize=7)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)


def write_maps(out_dir, dm, groups, rows_of, mapkey, all_map, lab):
    """Mean map of every group, NN-resampled (= 3dresample default) onto the grid of the
    oversampled all-runs map, as the pipeline does before the surface render."""
    from nilearn.image import resample_to_img
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    target = nib.load(srf._oversampled(all_map))
    paths = {}
    for g in groups:
        keys = list(dm.paths) if g == 'all' else [mapkey[i] for i in rows_of[g]]
        dm.load(keys)
        m = np.mean(np.vstack([dm.rows[k] for k in keys]), axis=0, dtype=np.float64)
        vol = np.zeros(int(np.prod(dm.shape)), np.float32)
        vol[dm.vox] = m
        img = nib.Nifti1Image(vol.reshape(dm.shape), dm.affine)
        if target.shape[:3] != dm.shape:
            img = resample_to_img(img, target, interpolation='nearest')
        d = os.path.join(out_dir, 'maps', lab)
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, f'{lab}_{g}_ttest-stat_fisher_cmap_oversampled.nii.gz')
        nib.save(img, p)
        paths[g] = p
    return paths


def plot_surfaces(out, pngs, groups, order, labels):
    from matplotlib.image import imread
    fig, axes = plt.subplots(len(order), len(groups), figsize=(2.2 * len(groups), 1.3 * len(order)))
    axes = np.atleast_2d(axes)
    for i, d in enumerate(order):
        for j, g in enumerate(groups):
            ax = axes[i, j]
            ax.axis('off')
            p = pngs.get((labels[d], g))
            if p and os.path.isfile(p):
                ax.imshow(imread(p))
            if i == 0:
                ax.set_title(g, fontsize=9)
            if j == 0:
                ax.text(-0.05, 0.5, labels[d], transform=ax.transAxes, ha='right', va='center',
                        fontsize=7)
    fig.suptitle('Mean Fisher-z map per group (one colour range per dataset, shared by its groups)',
                 fontsize=10)
    fig.savefig(out, dpi=200, bbox_inches='tight')
    plt.close(fig)


# ── main analysis ────────────────────────────────────────────────────────────────────────────
def analyse(c, root, B, n_perm, surfaces):
    from Paper.analysis.fmri_fingerprints import phylo
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    sri.nib = N.NIB
    F.DatasetMaps.raw_profile = N.raw_profile_fast
    vecs, ds, selected, keys, sp_of_ds, labels = F.run_table(c)
    sets = np.unique(ds)
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    Dp, _ = phylo.phylo_matrices(sps)
    maps = srf.map_paths_by_dataset(c['all_units_index'], c['map_index_final'])
    sc, n_mask = N.scores(c, vecs, ds, labels)
    out_dir = os.path.join(F.OUT_DIR, 'fig4_bins')
    os.makedirs(out_dir, exist_ok=True)
    say(f'\n=== {os.path.basename(root)}  B = {B}, {n_perm} random partitions / draws')
    tmpdir = tempfile.mkdtemp()
    try:
        dm, rows_d, mapkey, sel_d = {}, {}, {}, {}
        for d in sets:
            lab = labels[d]
            dm[d] = F.DatasetMaps(c, lab, maps[lab]['all'], tmpdir)
            rows = np.flatnonzero(ds == d)
            m2v, miss, extra, _ = F.pair_runs({i: keys[i] for i in rows}, dm[d].paths)
            if miss:
                raise RuntimeError(f'{lab}: {len(miss)} run vector(s) without map, e.g. '
                                   f'{[keys[i] for i in miss[:3]]}; maps e.g. {extra[:3]}')
            mapkey.update(m2v)
            sel_d[d] = rows[selected[rows]]
            rows = rows[np.isfinite(sc[rows])]
            rows_d[d] = rows[np.argsort(-sc[rows], kind='stable')]      # = fig4_noise_dose
        bins = {d: np.array_split(rows_d[d], B) for d in sets}
        sizes = {d: [len(x) for x in bins[d]] for d in sets}
        groups = ['all', 'selected'] + [f'bin{b + 1}' for b in range(B)]
        rows_of = {g: {} for g in groups}
        for d in sets:
            rows_of['all'][d] = None
            rows_of['selected'][d] = sel_d[d]
            for b in range(B):
                rows_of[f'bin{b + 1}'][d] = bins[d][b]

        def prof(d, rows):
            k = list(dm[d].paths) if rows is None else [mapkey[i] for i in rows]
            return F._z(dm[d].raw_profile(k))

        t0 = time.time()
        profs = {g: {d: prof(d, rows_of[g][d]) for d in sets} for g in groups}
        Cs = {s: F.common(profs['all'], sp_of_ds, [t for t in sps if t != s]) for s in sps}
        obs = {g: group_stats(profs[g], sp_of_ds, sps, Cs) for g in groups}
        print(f'  observed groups: {time.time() - t0:.0f} s', flush=True)
        rng = np.random.default_rng(SEED + 7)
        null_bins, null_sel = [], []
        for p in range(n_perm):
            part = {d: np.split(rng.permutation(rows_d[d]), np.cumsum(sizes[d])[:-1]) for d in sets}
            for b in range(B):
                null_bins.append(group_stats({d: prof(d, part[d][b]) for d in sets}, sp_of_ds, sps, Cs))
            draw = {d: rng.choice(np.flatnonzero(ds == d), len(sel_d[d]), replace=False) for d in sets}
            null_sel.append(group_stats({d: prof(d, draw[d]) for d in sets}, sp_of_ds, sps, Cs))
            if (p + 1) % 10 == 0:
                print(f'    partition {p + 1}/{n_perm} ({(time.time() - t0) / (p + 1):.0f} s each)',
                      flush=True)
        null = {'selected': null_sel, **{f'bin{b + 1}': null_bins for b in range(B)}}

        order = _ds_order(labels, sp_of_ds, sps, sets)
        names = _value_names(c)
        reg = np.asarray(c.get('order', np.arange(len(names))), int)
        h = len(names) // 2
        col_order = (reg if len(reg) == len(names) else
                     np.concatenate([reg, reg + h]) if len(reg) == h else np.arange(len(names)))
        plot_profiles(os.path.join(out_dir, 'profiles.png'), groups, profs, order, labels, names,
                      col_order)
        plot_similarity(os.path.join(out_dir, 'similarity.png'), groups, profs, order, labels, sp_of_ds)
        plot_species(os.path.join(out_dir, 'species.png'), groups, obs, null, sps, Dp, B)
        if surfaces:
            mp = {labels[d]: write_maps(out_dir, dm[d], groups, {g: rows_of[g][d] for g in groups},
                                        mapkey, maps[labels[d]]['all'], labels[d]) for d in sets}
            with contextlib.redirect_stdout(io.StringIO()) as buf:
                pngs, _ = srf.render_common_scale(sri, os.path.join(out_dir, 'surfaces'), mp,
                                                  c['species_of_label'],
                                                  pct=c['cfg'].get('SURFACE_COMMON_PCT', 90.0))
            for ln in buf.getvalue().splitlines():
                if 'WARN' in ln:
                    say(ln)
            plot_surfaces(os.path.join(out_dir, 'surfaces.png'), pngs, groups, order, labels)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    rows = []
    say(f'  {"group":<10}' + ''.join(f'{k:>15}' for k in SCALARS))
    for g in groups:
        say(f'  {g:<10}' + ''.join(f'{obs[g][k]:>+15.3f}' for k in SCALARS))
        for k in SCALARS:
            r = dict(root=os.path.basename(root), group=g, measure=k, value=obs[g][k])
            if g in null:
                v = np.array([z[k] for z in null[g]])
                r.update(null_median=np.median(v), null_p5=np.percentile(v, 5),
                         null_p95=np.percentile(v, 95),
                         p_high=(1 + np.sum(v >= obs[g][k] - 1e-12)) / (v.size + 1),
                         p_low=(1 + np.sum(v <= obs[g][k] + 1e-12)) / (v.size + 1))
            rows.append(r)
    say('\n  size control: P_high (share of the null >= observed) / P_low')
    for g in groups[1:]:
        say(f'  {g:<10}' + ''.join(
            f'{k}: {next(r["p_high"] for r in rows if r["group"] == g and r["measure"] == k):.3f}/'
            f'{next(r["p_low"] for r in rows if r["group"] == g and r["measure"] == k):.3f}  '
            for k in ('gap_raw', 'gap_res', 'sibling_raw')))
    say('\n  selected - all vs random draw - all')
    for k in ('gap_raw', 'gap_res', 'r_same_raw', 'r_between_raw'):
        dsel = obs['selected'][k] - obs['all'][k]
        v = np.array([z[k] for z in null_sel]) - obs['all'][k]
        say(f'  {k:<14}{dsel:+.3f}   random {np.median(v):+.3f} [{np.percentile(v, 5):+.3f}, '
            f'{np.percentile(v, 95):+.3f}]   P_high {(1 + np.sum(v >= dsel - 1e-12)) / (v.size + 1):.3f}')
    say('\n  sizes per bin: ' + ', '.join(f'{labels[d]} {min(sizes[d])}-{max(sizes[d])}' for d in sets))
    say(f'  figures: {out_dir}/profiles.png, similarity.png, species.png'
        + (', surfaces.png' if surfaces else ''))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root', nargs='?',
                    default='/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20')
    ap.add_argument('--bins', type=int, default=5)
    ap.add_argument('--perm', type=int, default=100)
    ap.add_argument('--no-surface', action='store_true')
    a = ap.parse_args()
    from Paper.analysis import paper_stats as pst
    c = pst.Inputs(fmri_root=a.root).fmri()
    tab = analyse(c, a.root, a.bins, a.perm, not a.no_surface)
    out = os.path.join(F.OUT_DIR, 'fig4_bins', 'fig4_bins_stats')
    with open(out + '.txt', 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    tab.to_excel(out + '.xlsx', index=False)
    print(f'\n[saved] {out}.txt / .xlsx')


if __name__ == '__main__':
    main()
