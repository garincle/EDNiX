"""fig4_map_vs_profile.py -- where does the difference between the selected map and maps of random
runs get lost? (Clément, 2026-11-27: the mean maps of 10 random runs look very different from the
selected map, yet the profiles and K do not move.)

Per dataset, mean maps (voxelwise mean of the Fisher-z run maps, as fig4_3d_control.py):
  S = selected runs, A = all runs, R1..RK = K draws of as many runs as selected (seed SEED + 11).
For every pair of maps X, Y (S-R, R-R, S-A, R-A), on the voxels of the group mask with an atlas label
at ATLAS_LEVEL, seed region(s) excluded:
  r_vox        voxelwise Pearson r                            (what the eye compares)
  r_vox_seed   same, seed region included
  r_within     r of the region-demeaned voxel values          (topography INSIDE regions)
  r_parcel     r of the regional means                        (between-region pattern)
  r_prof       r of the 30-value P80/P20 profiles             (what Fig 4 uses)
  r_prof_hi/lo r of the 15 P80 values / of the 15 P20 values alone: every P80 is above every P20,
               so r_prof is inflated by that block offset whatever the regional pattern
and the amplitude of each map: RMS of the voxel values (seed excluded) and its P95 of |z|.
Reading: r_vox(S,R) close to r_vox(R,R) -> the selected map is one more sample of the dataset;
r_prof >> r_vox -> the profile discards what differs between the maps; amp(S) >> amp(R) with high
r_vox -> the maps differ in strength, not in pattern (the profile is normalised, so blind to it).
Also writes S, A, R1, R2 as NIfTI (template grid, unthresholded mean Fisher z) to view them at the
SAME scale: ~/ednix_release_v4/fig4_map_vs_profile/maps/<label>_<S|A|R1|R2>.nii.gz

    python fig4_map_vs_profile.py [--draws 20] [OUTPUT_ROOT]
Output: fig4_map_vs_profile.txt / .xlsx / .png in ~/ednix_release_v4/fig4_map_vs_profile/
Needs fig4_3d_control.py and fig4_noise_dose.py in the same folder.
"""
import argparse
import itertools
import os
import shutil
import sys
import tempfile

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
OUT = os.path.join(F.OUT_DIR, 'fig4_map_vs_profile')
PAIRS = ('S-R', 'R-R', 'S-A', 'R-A')
METRICS = ('r_vox', 'r_vox_seed', 'r_within', 'r_parcel', 'r_prof', 'r_prof_hi', 'r_prof_lo')


def say(s=''):
    print(s, flush=True)
    L.append(s)


def voxel_labels(dm, seed_names):
    """Atlas label of every voxel of dm.vox (level ATLAS_LEVEL) and a mask of the seed region."""
    atl = np.squeeze(nib.load(dm.atlas).get_fdata())
    if atl.ndim == 4:
        atl = atl[..., (dm.level or atl.shape[-1]) - 1]
    lab = atl.ravel()[dm.vox].astype(int)
    seeds = [s.lower() for s in seed_names]
    ids = dm.label_df.assign(n=dm.label_df['region_name'].astype(str).str.lower() + ' '
                             + dm.label_df['base_name'].astype(str).str.lower())
    seed_ids = set(ids.loc[ids['n'].apply(lambda n: any(s in n for s in seeds)), 'label_id']
                   .astype(int))
    return lab, np.isin(lab, list(seed_ids))


def pair_metrics(x, y, px, py, lab, seed):
    h = len(px) // 2                      # c['common']: all P80 values, then all P20 values
    keep = (lab > 0) & ~seed
    xs, ys, ls = x[keep], y[keep], lab[keep]
    u, inv = np.unique(ls, return_inverse=True)
    cnt = np.bincount(inv)
    mx, my = np.bincount(inv, xs) / cnt, np.bincount(inv, ys) / cnt
    return dict(r_vox=F._corr(xs, ys), r_vox_seed=F._corr(x[lab > 0], y[lab > 0]),
                r_within=F._corr(xs - mx[inv], ys - my[inv]), r_parcel=F._corr(mx, my),
                r_prof=F._corr(px, py), r_prof_hi=F._corr(px[:h], py[:h]),
                r_prof_lo=F._corr(px[h:], py[h:]))


def amp(x, lab, seed):
    v = x[(lab > 0) & ~seed]
    return float(np.sqrt(np.mean(v ** 2))), float(np.percentile(np.abs(v), 95))


def analyse(c, root, n_draws):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    sri.nib = N.NIB
    F.DatasetMaps.raw_profile = N.raw_profile_fast
    vecs, ds, selected, keys, sp_of_ds, labels = F.run_table(c)
    maps = srf.map_paths_by_dataset(c['all_units_index'], c['map_index_final'])
    seed_names = [str(s) for s in (c.get('seed_regions') or [])] or ['retrosplenial']
    os.makedirs(os.path.join(OUT, 'maps'), exist_ok=True)
    rng = np.random.default_rng(SEED + 11)
    say(f'\n=== {os.path.basename(root)}: {n_draws} random draws of as many runs as selected; '
        f'seed excluded: {seed_names}')
    rows, amps = [], []
    tmpdir = tempfile.mkdtemp()
    try:
        for d in np.unique(ds):
            lb = labels[d]
            dm = F.DatasetMaps(c, lb, maps[lb]['all'], tmpdir)
            rws = np.flatnonzero(ds == d)
            m2v, miss, extra, _ = F.pair_runs({i: keys[i] for i in rws}, dm.paths)
            if miss:
                raise RuntimeError(f'{lb}: {len(miss)} run vector(s) without map, e.g. '
                                   f'{[keys[i] for i in miss[:3]]}; maps e.g. {extra[:3]}')
            lab, seed = voxel_labels(dm, seed_names)
            sel = [m2v[i] for i in rws[selected[rws]]]
            n = len(sel)

            def mean_map(ks):
                dm.load(ks)
                return np.mean(np.vstack([dm.rows[k] for k in ks]), axis=0, dtype=np.float64)

            M = {'S': (mean_map(sel), dm.raw_profile(sel)),
                 'A': (mean_map(list(dm.paths)), dm.raw_profile(list(dm.paths)))}
            for k in range(n_draws):
                ks = [m2v[i] for i in rng.choice(rws, n, replace=False)]
                M[f'R{k + 1}'] = (mean_map(ks), dm.raw_profile(ks))
            for name in ('S', 'A', 'R1', 'R2'):
                vol = np.zeros(int(np.prod(dm.shape)), np.float32)
                vol[dm.vox] = M[name][0]
                nib.save(nib.Nifti1Image(vol.reshape(dm.shape), dm.affine),
                         os.path.join(OUT, 'maps', f'{lb}_{name}.nii.gz'))
            Rs = [f'R{k + 1}' for k in range(n_draws)]
            plist = ([('S-R', 'S', r) for r in Rs] + [('R-R', a, b) for a, b in itertools.combinations(Rs, 2)]
                     + [('S-A', 'S', 'A')] + [('R-A', r, 'A') for r in Rs])
            for kind, a, b in plist:
                rows.append(dict(label=lb, species=sp_of_ds[d], pair=kind, a=a, b=b,
                                 **pair_metrics(M[a][0], M[b][0], M[a][1], M[b][1], lab, seed)))
            for name in ['S', 'A'] + Rs:
                rms, p95 = amp(M[name][0], lab, seed)
                amps.append(dict(label=lb, map=name[0], rms=rms, p95=p95))
            say(f'  {lb}: {n} selected / {len(rws)} runs, {int((lab > 0).sum())} voxels '
                f'({int(seed.sum())} seed)')
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    df, da = pd.DataFrame(rows), pd.DataFrame(amps)
    med = df.groupby(['label', 'pair'])[list(METRICS)].median().unstack('pair')
    say('\n  medians per dataset (S = selected, R = random draws of the same n, A = all runs)')
    for m in METRICS:
        say(f'\n  {m}')
        say(f'  {"dataset":<20}' + ''.join(f'{p:>9}' for p in PAIRS))
        for lb in med.index:
            say(f'  {lb:<20}' + ''.join(f'{med.loc[lb, (m, p)]:>+9.3f}' for p in PAIRS))
    a = da.groupby(['label', 'map'])[['rms', 'p95']].median().unstack('map')
    say('\n  amplitude (RMS of the voxel values, seed excluded; P95 |z|): S, A, median of R')
    say(f'  {"dataset":<20}{"RMS S":>9}{"RMS A":>9}{"RMS R":>9}{"S/R":>7}{"P95 S":>9}{"P95 R":>9}')
    for lb in a.index:
        say(f'  {lb:<20}{a.loc[lb, ("rms", "S")]:>9.3f}{a.loc[lb, ("rms", "A")]:>9.3f}'
            f'{a.loc[lb, ("rms", "R")]:>9.3f}{a.loc[lb, ("rms", "S")] / a.loc[lb, ("rms", "R")]:>7.2f}'
            f'{a.loc[lb, ("p95", "S")]:>9.3f}{a.loc[lb, ("p95", "R")]:>9.3f}')
    # S-R relative to R-R: where does S stand among the random maps?
    say('\n  S vs the random maps: share of R-R pairs with r <= median r(S,R) (low = S is atypical)')
    for lb in med.index:
        g = df[df.label == lb]
        say(f'  {lb:<20}' + ''.join(
            f'{m}: {np.mean(g.loc[g.pair == "R-R", m] <= g.loc[g.pair == "S-R", m].median()):.2f}  '
            for m in ('r_vox', 'r_within', 'r_prof')))

    fig, axes = plt.subplots(1, len(METRICS), figsize=(3.2 * len(METRICS), 3.6), sharey=True)
    order = list(med.index)
    for ax, m in zip(axes, METRICS):
        for j, (p, col, mk) in enumerate((('R-R', '#999999', 'o'), ('S-R', '#E7298A', 's'),
                                          ('S-A', '#222222', 'D'))):
            ax.plot(med[(m, p)].loc[order], np.arange(len(order)) + (j - 1) * 0.18, mk, color=col,
                    ms=5, label=p, mfc='white' if p == 'R-R' else col)
        ax.set_title(m, fontsize=9)
        ax.set_xlim(min(-0.1, float(np.nanmin(med[m].values)) - 0.05), 1.02)
        ax.axvline(0, color='#cccccc', lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels(order, fontsize=7)
    axes[0].legend(fontsize=7, frameon=False, loc='lower left')
    fig.suptitle('Map similarity vs profile similarity (medians over draws)', fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'fig4_map_vs_profile.png'), dpi=200, bbox_inches='tight')
    plt.close(fig)
    return df, da


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root', nargs='?',
                    default='/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20')
    ap.add_argument('--draws', type=int, default=20)
    a = ap.parse_args()
    from Paper.analysis import paper_stats as pst
    c = pst.Inputs(fmri_root=a.root).fmri()
    os.makedirs(OUT, exist_ok=True)
    df, da = analyse(c, a.root, a.draws)
    with open(os.path.join(OUT, 'fig4_map_vs_profile.txt'), 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    with pd.ExcelWriter(os.path.join(OUT, 'fig4_map_vs_profile.xlsx')) as xw:
        df.to_excel(xw, sheet_name='pairs', index=False)
        da.to_excel(xw, sheet_name='amplitude', index=False)
    print(f'\n[saved] {OUT}/fig4_map_vs_profile.txt / .xlsx / .png, maps/')


if __name__ == '__main__':
    main()
