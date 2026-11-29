"""fig4_amplitude_phylo.py -- phylogenetic signal read from the AMPLITUDE of the seed maps, not only from
their relative pattern (Clément, 2026-11-27). fig4_map_vs_profile showed that the selected map has the
same pattern as maps of random runs (r_vox S-R ~ R-R) but a larger amplitude (RMS S/R up to 1.54);
the P80/P20 profile (z-scored) and every 1 - r distance are blind to amplitude by construction.

Profile here: mean Fisher z of each homologous region of c['common'] (the 15 analysis regions, seed
removed), left and right pooled, over the voxels of the group mask, NOT normalised. Regional mean of a
mean map = mean of the run regional means (linear), so every group is a plain average of per-run
regional means: exact, and cheap enough for 1000 null draws.

Groups: A (all runs), S (selected), bin1..B (as fig4_noise_dose.py). Null: S vs 1000 random draws of
as many runs per dataset; bins vs 1000 random partitions into bins of the same sizes.
Measures (species means of the dataset profiles; exact P over the 7! species permutations for A, S,
bins):
  K_raw      K_mult on the regional means (amplitude AND pattern)
  K_resSub   K_mult on g - C_LOSO (difference to the general LOSO common profile of A: keeps amplitude)
  K_resReg   K_mult on the regression residual of g on C_LOSO (as before: removes the scaled common
             pattern, hence most of the amplitude)
  K_amp      Blomberg K of the amplitude alone (RMS of the regional means)
  M_euc      Spearman Mantel, Euclidean distance of the species profiles vs MRCA age (amplitude-aware)
  M_eucRes   same on g - C_LOSO
  M_corr     Spearman Mantel on 1 - r (amplitude-blind reference)
Confound check: amplitude of every dataset, and the share of its variance between species vs
between datasets of the same species (Macaque, Marmoset, Human pairs).

    python fig4_amplitude_phylo.py [--bins 5] [--draws 1000] [OUTPUT_ROOT]
Output: ~/ednix_release_v4/fig4_amplitude_phylo/fig4_amplitude_phylo.txt / .xlsx / .png
Needs fig4_3d_control.py and fig4_noise_dose.py in the same folder.
"""
import argparse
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
from scipy import stats  # noqa: E402

SEED = 0
OUT = os.path.join(F.OUT_DIR, 'fig4_amplitude_phylo')
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


def regions_of_common(common):
    return list(dict.fromkeys(str(c).rpartition('|')[0].lower().strip() or str(c).lower().strip()
                              for c in common))


def run_region_means(dm, regions):
    """runs x regions matrix of mean Fisher z (bilateral, group-mask voxels), rows in dm.paths order."""
    atl = np.squeeze(nib.load(dm.atlas).get_fdata())
    if atl.ndim == 4:
        atl = atl[..., (dm.level or atl.shape[-1]) - 1]
    lab = atl.ravel()[dm.vox].astype(int)
    base = dict(zip(dm.label_df['label_id'].astype(int),
                    dm.label_df['base_name'].astype(str).str.lower().str.strip()))
    reg_of_vox = np.array([regions.index(base[l]) if base.get(l) in regions else -1 for l in lab])
    missing = [r for i, r in enumerate(regions) if not np.any(reg_of_vox == i)]
    if missing:
        raise RuntimeError(f'{dm.label}: no voxel for region(s) {missing} at atlas level {dm.level}')
    W = np.zeros((len(dm.vox), len(regions)), np.float32)
    W[reg_of_vox >= 0, reg_of_vox[reg_of_vox >= 0]] = 1
    W /= W.sum(axis=0, keepdims=True)
    keys = list(dm.paths)
    out = np.empty((len(keys), len(regions)))
    for j in range(0, len(keys), 20):                       # load by chunks, keep memory low
        ks = keys[j:j + 20]
        dm.load(ks)
        X = np.vstack([dm.rows.pop(k) for k in ks])
        out[j:j + len(ks)] = np.nan_to_num(X) @ W
    return {k: out[i] for i, k in enumerate(keys)}


def species_mean(G, sp_of_ds, sps):
    return np.vstack([np.mean([G[d] for d in G if sp_of_ds[d] == s], axis=0) for s in sps])


def loso_common(G, sp_of_ds, sps):
    spm = {s: np.median([G[d] for d in G if sp_of_ds[d] == s], axis=0) for s in sps}
    return {s: np.median([spm[t] for t in sps if t != s], axis=0) for s in sps}


def amp_ratio(G, sp_of_ds):
    """mean |amplitude difference| same species / different species (datasets)."""
    a = {d: np.sqrt(np.mean(g ** 2)) for d, g in G.items()}
    ds_ = sorted(a)
    w = [abs(a[i] - a[j]) for i, j in itertools.combinations(ds_, 2) if sp_of_ds[i] == sp_of_ds[j]]
    b = [abs(a[i] - a[j]) for i, j in itertools.combinations(ds_, 2) if sp_of_ds[i] != sp_of_ds[j]]
    return float(np.mean(w) / np.mean(b))


def euc(Y):
    return np.sqrt(((Y[:, None, :] - Y[None, :, :]) ** 2).sum(-1))


def measures(T, G, sp_of_ds, sps, Cs, with_p):
    raw = species_mean(G, sp_of_ds, sps)
    sub = species_mean({d: g - Cs[sp_of_ds[d]] for d, g in G.items()}, sp_of_ds, sps)
    reg = species_mean({d: F.resid(g, Cs[sp_of_ds[d]]) for d, g in G.items()}, sp_of_ds, sps)
    ampl = species_mean({d: np.array([np.sqrt(np.mean(g ** 2))]) for d, g in G.items()}, sp_of_ds, sps)
    return dict(K_raw=T.kmult(raw, with_p), K_resSub=T.kmult(sub, with_p),
                K_resReg=T.kmult(reg, with_p), K_amp=T.kmult(ampl, with_p),
                M_euc=T.mantel(euc(raw), with_p), M_eucRes=T.mantel(euc(sub), with_p),
                M_corr=T.mantel(F.dist_corr(raw), with_p))


def analyse(c, root, B, n_draws):
    from Paper.analysis.fmri_fingerprints import phylo
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    vecs, ds, selected, keys, sp_of_ds, labels = F.run_table(c)
    sets = np.unique(ds)
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    Dp, Cphy = phylo.phylo_matrices(sps)
    T = F.Tests(Dp, Cphy)
    maps = srf.map_paths_by_dataset(c['all_units_index'], c['map_index_final'])
    regions = regions_of_common(c['common'])
    sc, _ = N.scores(c, vecs, ds, labels)
    say(f'\n=== {os.path.basename(root)}: {len(regions)} homologous regions, mean Fisher z, not '
        f'normalised; B = {B}; {n_draws} null draws')
    tmpdir = tempfile.mkdtemp()
    t0 = time.time()
    try:
        RM, rows_d, sel_d, all_d = {}, {}, {}, {}
        for d in sets:
            lb = labels[d]
            dm = F.DatasetMaps(c, lb, maps[lb]['all'], tmpdir)
            rws = np.flatnonzero(ds == d)
            m2v, miss, extra, _ = F.pair_runs({i: keys[i] for i in rws}, dm.paths)
            if miss:
                raise RuntimeError(f'{lb}: {len(miss)} run vector(s) without map, e.g. '
                                   f'{[keys[i] for i in miss[:3]]}; maps e.g. {extra[:3]}')
            rm = run_region_means(dm, regions)
            all_d[d] = np.vstack(list(rm.values()))                  # every map of input_runs/
            for i in rws:
                RM[i] = rm[m2v[i]]
            sel_d[d] = rws[selected[rws]]
            ok = rws[np.isfinite(sc[rws])]
            rows_d[d] = ok[np.argsort(-sc[ok], kind='stable')]       # = fig4_noise_dose bins
            del dm
            print(f'  {lb}: {len(rws)} runs read ({time.time() - t0:.0f} s)', flush=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    def G(idx_by_ds):
        return {d: np.mean([RM[i] for i in idx], axis=0) for d, idx in idx_by_ds.items()}

    GA = {d: all_d[d].mean(axis=0) for d in sets}
    Cs = loso_common(GA, sp_of_ds, sps)
    bins = {d: np.array_split(rows_d[d], B) for d in sets}
    sizes = {d: [len(x) for x in bins[d]] for d in sets}
    groups = {'all': GA, 'selected': G(sel_d)}
    for b in range(B):
        groups[f'bin{b + 1}'] = G({d: bins[d][b] for d in sets})
    obs = {g: measures(T, Gg, sp_of_ds, sps, Cs, True) for g, Gg in groups.items()}
    rng = np.random.default_rng(SEED + 13)
    null_sel, null_bin, amp_rand, rat_sel, rat_bin = [], [], [], [], []
    for _ in range(n_draws):
        Gr = G({d: rng.choice(np.flatnonzero(ds == d), len(sel_d[d]), replace=False) for d in sets})
        null_sel.append(measures(T, Gr, sp_of_ds, sps, Cs, False))
        amp_rand.append({d: np.sqrt(np.mean(Gr[d] ** 2)) for d in sets})
        rat_sel.append(amp_ratio(Gr, sp_of_ds))
        part = {d: np.split(rng.permutation(rows_d[d]), np.cumsum(sizes[d])[:-1]) for d in sets}
        b = rng.integers(B)                                       # one random bin per partition
        Gb = G({d: part[d][b] for d in sets})
        null_bin.append(measures(T, Gb, sp_of_ds, sps, Cs, False))
        rat_bin.append(amp_ratio(Gb, sp_of_ds))
    print(f'  null draws done ({time.time() - t0:.0f} s)', flush=True)

    rows = []
    keys_m = list(obs['all'])
    say(f'\n  {"group":<10}' + ''.join(f'{k:>17}' for k in keys_m))
    for g in groups:
        say(f'  {g:<10}' + ''.join(f'{obs[g][k][0]:>+9.3f} ({obs[g][k][1]:.3f})' for k in keys_m))
        for k in keys_m:
            nl = null_sel if g == 'selected' else null_bin if g.startswith('bin') else None
            r = dict(group=g, measure=k, value=obs[g][k][0], p_species=obs[g][k][1])
            if nl is not None:
                v = np.array([z[k][0] for z in nl])
                r.update(null_median=np.median(v), null_p5=np.percentile(v, 5),
                         null_p95=np.percentile(v, 95),
                         p_high=(1 + np.sum(v >= obs[g][k][0] - 1e-12)) / (v.size + 1))
            rows.append(r)
    tab = pd.DataFrame(rows)
    say('\n  size control, P_high = (1 + #null >= observed) / (n + 1); selected vs random draws, bins vs '
        'random bins of the same sizes')
    for g in list(groups)[1:]:
        t = tab[tab.group == g].set_index('measure')
        say(f'  {g:<10}' + ''.join(f'{k}: {t.loc[k, "null_median"]:+.3f} -> P {t.loc[k, "p_high"]:.3f}   '
                                   for k in ('K_raw', 'K_resSub', 'K_amp', 'M_euc')))
    say('\n  trend over bins (Spearman bin vs value; descriptive, 5 points): ' + ', '.join(
        f'{k} {stats.spearmanr(range(B), [obs[f"bin{b + 1}"][k][0] for b in range(B)])[0]:+.2f}'
        for k in keys_m))

    # amplitude (SNR) per dataset and confound check
    amp = pd.DataFrame({g: {labels[d]: float(np.sqrt(np.mean(Gg[d] ** 2))) for d in sets}
                        for g, Gg in groups.items()})
    amp['random (median)'] = [np.median([a[d] for a in amp_rand]) for d in sets]
    amp['S / random'] = amp['selected'] / amp['random (median)']
    amp.insert(0, 'species', [sp_of_ds[d] for d in sets])
    say('\n  amplitude = RMS of the regional mean Fisher z, per dataset')
    say(amp.to_string(float_format=lambda x: f'{x:.3f}'))
    for g in ('all', 'selected'):
        a = amp[g].to_numpy()
        sp = amp['species'].to_numpy()
        pairs = [(i, j) for i, j in itertools.combinations(range(len(a)), 2)]
        w = [abs(a[i] - a[j]) for i, j in pairs if sp[i] == sp[j]]
        btw = [abs(a[i] - a[j]) for i, j in pairs if sp[i] != sp[j]]
        say(f'  {g}: mean |difference| of amplitude, same species other dataset {np.mean(w):.3f} '
            f'({len(w)} pairs) vs different species {np.mean(btw):.3f} -> ratio {np.mean(w) / np.mean(btw):.2f} '
            f'(close to 1 or above: amplitude is a dataset property as much as a species one)')
    say('  size null of that ratio (P_low = share of the null <= observed; low = more species-like '
        'than chance)')
    for g in groups:
        if g == 'all':
            continue
        v = np.array(rat_sel if g == 'selected' else rat_bin)
        o = amp_ratio(groups[g], sp_of_ds)
        say(f'    {g:<10}{o:.2f}   null {np.median(v):.2f} [{np.percentile(v, 5):.2f}, '
            f'{np.percentile(v, 95):.2f}]   P_low {(1 + np.sum(v <= o + 1e-12)) / (v.size + 1):.3f}')

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    ax = axes[0]
    gl = list(groups)
    for k, mk in (('K_raw', 'o'), ('K_resSub', 's'), ('K_resReg', '^'), ('K_amp', 'D')):
        ax.plot(range(len(gl)), [obs[g][k][0] for g in gl], mk + '-', label=k, ms=5)
    for i, g in enumerate(gl[1:], start=1):
        nl = null_sel if g == 'selected' else null_bin
        v = np.array([z['K_raw'][0] for z in nl])
        ax.plot([i, i], np.percentile(v, [5, 95]), color='#BBBBBB', lw=6, zorder=0,
                solid_capstyle='round')
    ax.set_xticks(range(len(gl)))
    ax.set_xticklabels(gl, rotation=45, ha='right')
    ax.set_ylabel('K (grey: K_raw size control 5-95 %)')
    ax.legend(fontsize=7, frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    ax = axes[1]
    from Paper.analysis import paper_style as ps
    for d in sets:
        lb = labels[d]
        ax.plot(range(len(gl)), [amp.loc[lb, g] for g in gl], 'o-', ms=3, lw=1,
                color=ps.SPECIES_COLORS.get(sp_of_ds[d], '#555555'), label=lb)
    ax.set_xticks(range(len(gl)))
    ax.set_xticklabels(gl, rotation=45, ha='right')
    ax.set_ylabel('amplitude (RMS regional mean z)')
    ax.legend(fontsize=6, frameon=False, ncol=2)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, 'fig4_amplitude_phylo.png'), dpi=200, bbox_inches='tight')
    plt.close(fig)
    return tab, amp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root', nargs='?',
                    default='/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20')
    ap.add_argument('--bins', type=int, default=5)
    ap.add_argument('--draws', type=int, default=1000)
    a = ap.parse_args()
    from Paper.analysis import paper_stats as pst
    c = pst.Inputs(fmri_root=a.root).fmri()
    os.makedirs(OUT, exist_ok=True)
    tab, amp = analyse(c, a.root, a.bins, a.draws)
    with open(os.path.join(OUT, 'fig4_amplitude_phylo.txt'), 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    with pd.ExcelWriter(os.path.join(OUT, 'fig4_amplitude_phylo.xlsx')) as xw:
        tab.to_excel(xw, sheet_name='measures', index=False)
        amp.to_excel(xw, sheet_name='amplitude')
    print(f'\n[saved] {OUT}/fig4_amplitude_phylo.txt / .xlsx / .png')


if __name__ == '__main__':
    main()
