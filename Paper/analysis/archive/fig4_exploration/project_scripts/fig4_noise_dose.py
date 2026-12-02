"""fig4_noise_dose.py -- dose-response: phylogenetic signal of the 3D group maps as a function of how far
the runs are from the selection criterion (Clément, 2026-11-26). Plan fixed before any computation:

  score   r of every run vector (P80/P20 over c['common'], regions of the selection mask
          c['region_mask']) with its dataset's round-final selection criterion c['final_criterion']
          (the target the 10 runs were selected against; same quantity as Supp. 'r with the
          round-N selection criterion').
  bins    within each dataset, runs ranked by decreasing score and split into B bins of equal size
          (np.array_split on ranks: sizes differ by at most 1). Bin 1 = closest to the criterion
          (contains the selected runs), bin B = farthest. Relative rank, so datasets of different n
          contribute the same fraction of their runs to each bin.
  per bin 3D map of each dataset = voxelwise mean of the Fisher-z run maps of the bin (as
          fig4_3d_control.py), profile, z; K_raw, K_resLOSO (multivariate Blomberg K, Adams 2014)
          and the Mantel tests (for information), exact P over the 7! species permutations.
  trend   Spearman rho(bin index, K) and least-squares slope of K on bin index, over the B bins.
          Null: random partition of the runs of each dataset into B bins of the SAME sizes
          (bin labels permuted within dataset), N_PERM times; P two-sided on |stat| and one-sided
          for a decrease of K with distance (the direction stated a priori).
  size    the same random partitions give random bins with exactly the n of the observed bins:
          each bin is compared with the B x N_PERM random-bin values (P_low = share <= observed,
          P_high = share >= observed).
  All bins are reported; no threshold is chosen. A 'fracture' (drop between consecutive bins) is
  only described: differences between consecutive bins are printed, with no test.

  residuals --common general (default): K_resLOSO / M_resLOSO / M_res / M_align against common
          profiles computed ONCE on the all-runs 3D maps (LOSO per species), the same for every bin
          and every random partition. --common bin: recomputed from the profiles of each bin
          (first version, 2026-11-26).
    python fig4_noise_dose.py [--bins 5] [--perm 100] [--common general|bin] [OUTPUT_ROOT ...]
Output: printed + ~/ednix_release_v4/fig4_noise_dose_B<bins>_<common>.txt and .xlsx
Needs fig4_3d_control.py in the same folder.
"""
import argparse
import contextlib
import io
import os
import shutil
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig4_3d_control as F  # noqa: E402  (also puts the EDNiX repo on sys.path)

import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

SEED = 0
MEASURES = ('K_raw', 'K_resLOSO', 'M_raw', 'M_resLOSO')
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


class _NibInMemory:
    """Stand-in for the nibabel module inside Statistics...profiles: the mean map is handed over
    in memory (no NIfTI written) and the atlas volume is read once. compute_region_profile itself
    is unchanged."""

    def __init__(self):
        self.mem, self.cache = {}, {}

    def load(self, path, *a, **k):
        if path in self.mem:
            return self.mem[path]
        if path not in self.cache:
            img = nib.load(path, *a, **k)
            self.cache[path] = nib.Nifti1Image(np.asanyarray(img.dataobj), img.affine, img.header)
        return self.cache[path]

    def __getattr__(self, name):
        return getattr(nib, name)


NIB = _NibInMemory()


def raw_profile_fast(self, keys):
    """= DatasetMaps.raw_profile, without writing the mean map to disk."""
    keys = list(keys)
    self.load(keys)
    m = np.mean(np.vstack([self.rows[k] for k in keys]), axis=0, dtype=np.float64)
    vol = np.zeros(int(np.prod(self.shape)), np.float32)
    vol[self.vox] = m
    NIB.mem[self.tmp] = nib.Nifti1Image(vol.reshape(self.shape), self.affine)
    with contextlib.redirect_stdout(io.StringIO()):
        prof = self.sri.compute_region_profile(self.tmp, self.atlas, self.label_df,
                                               atlas_level=self.level)
    return self.fa._ordered_common_values(prof, self.common, self.value_col)


def scores(c, vecs, ds, labels):
    """r of each run vector with its dataset's final selection criterion, on the selection mask."""
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    com, vc = c['common'], c['cfg']['VALUE_COL']
    mask = np.asarray(c.get('region_mask', np.ones(len(com), bool)), bool)
    if mask.shape != (len(com),):
        say(f'  [WARN] region_mask has {mask.size} values for {len(com)} common values: all used')
        mask = np.ones(len(com), bool)
    out = np.full(len(ds), np.nan)
    for d in np.unique(ds):
        crit = c['final_criterion'].get(labels[d])
        if crit is None:
            raise RuntimeError(f'{labels[d]}: no final selection criterion in the saved state')
        t = fa._ordered_common_values(crit, com, vc)
        for i in np.flatnonzero(ds == d):
            ok = mask & np.isfinite(vecs[i]) & np.isfinite(t)
            if ok.sum() >= 3:
                out[i] = np.corrcoef(vecs[i][ok], t[ok])[0, 1]
    return out, int(mask.sum())


def measures_fixed(groups, sp_of_ds, sps, Cg, Cs):
    """= fig4_3d_control.measures, but the common profiles are FIXED (computed once on the
    all-runs 3D maps): Cg = common profile of all species, Cs[s] = LOSO common profile of the
    species other than s. Residuals and alignment of every bin are taken against them."""
    res = {d: F.resid(g, Cg) for d, g in groups.items()}
    loso = {d: F.resid(g, Cs[sp_of_ds[d]]) for d, g in groups.items()}
    align = [F._corr(F.species_means({d: g for d, g in groups.items() if sp_of_ds[d] == s},
                                     sp_of_ds, [s])[0], Cs[s]) for s in sps]
    return dict(raw=F.species_means(groups, sp_of_ds, sps), res=F.species_means(res, sp_of_ds, sps),
                resLOSO=F.species_means(loso, sp_of_ds, sps), align=np.array(align))


def trend(Ks):
    b = np.arange(1, len(Ks) + 1)
    return float(stats.spearmanr(b, Ks)[0]), float(np.polyfit(b, Ks, 1)[0])


def analyse(c, root, B, n_perm, common_mode='general'):
    from Paper.analysis.fmri_fingerprints import phylo
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    sri.nib = NIB
    F.DatasetMaps.raw_profile = raw_profile_fast
    vecs, ds, selected, keys, sp_of_ds, labels = F.run_table(c)
    sets = np.unique(ds)
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    T = F.Tests(*phylo.phylo_matrices(sps))
    maps = srf.map_paths_by_dataset(c['all_units_index'], c['map_index_final'])
    sc, n_mask = scores(c, vecs, ds, labels)
    say(f'\n=== {os.path.basename(root)}  B = {B} bins, {n_perm} random partitions\n'
        f'  species: {", ".join(sps)}; score = r with the round-{c.get("final_round", "?")} '
        f'selection criterion on {n_mask}/{len(c["common"])} values')

    tmpdir = tempfile.mkdtemp()
    try:
        dm, rows_d, mapkey = {}, {}, {}
        for d in sets:
            lab = labels[d]
            dm[d] = F.DatasetMaps(c, lab, maps[lab]['all'], tmpdir)
            rows = np.flatnonzero(ds == d)
            m2v, miss, extra, amb = F.pair_runs({i: keys[i] for i in rows}, dm[d].paths)
            if miss:
                raise RuntimeError(f'{lab}: {len(miss)} run vector(s) without map, e.g. '
                                   f'{[keys[i] for i in miss[:3]]}; maps e.g. {extra[:3]}')
            mapkey.update(m2v)
            nan = rows[~np.isfinite(sc[rows])]
            rows = rows[np.isfinite(sc[rows])]
            if len(rows) < 2 * B:
                raise RuntimeError(f'{lab}: {len(rows)} scored runs, fewer than 2 per bin with B = {B}')
            rows_d[d] = rows[np.argsort(-sc[rows], kind='stable')]        # closest first
            say(f'  {lab}: {len(rows)} runs ({len(nan)} without score), {len(rows) // B}-'
                f'{-(-len(rows) // B)} per bin')
        bins = {d: np.array_split(rows_d[d], B) for d in sets}
        sizes = {d: [len(x) for x in bins[d]] for d in sets}

        if common_mode == 'general':
            # common profiles of the residuals: once, from the all-runs 3D maps (every run of
            # input_runs/, = the figure all-runs maps), median of the species medians
            g_all = {d: F._z(dm[d].raw_profile(list(dm[d].paths))) for d in sets}
            Cg = F.common(g_all, sp_of_ds, sps)
            Cs = {s: F.common(g_all, sp_of_ds, [t for t in sps if t != s]) for s in sps}
            say('\n  residuals vs the GENERAL common profile (all-runs maps, LOSO per species), '
                'fixed for every bin')
        else:
            say('\n  residuals vs the common profile recomputed in each bin (previous version)')

        def stats_of(bin_rows, with_p):
            g = {d: F._z(dm[d].raw_profile([mapkey[i] for i in bin_rows[d]])) for d in sets}
            M = (measures_fixed(g, sp_of_ds, sps, Cg, Cs) if common_mode == 'general'
                 else F.measures(g, sp_of_ds, sps))
            return T.all(M, with_p=with_p)

        say('\n  bin composition (median score per dataset; selected runs in the bin)')
        for b in range(B):
            say(f'  bin {b + 1}: ' + ', '.join(
                f'{labels[d]} {np.median(sc[bins[d][b]]):+.2f}'
                f' ({int(selected[bins[d][b]].sum())})' for d in sets))

        t0 = time.time()
        obs = [stats_of({d: bins[d][b] for d in sets}, True) for b in range(B)]
        print(f'  observed bins: {time.time() - t0:.0f} s', flush=True)
        rng = np.random.default_rng(SEED + 5)
        null = []                                   # n_perm x B dicts
        for p in range(n_perm):
            part = {}
            for d in sets:
                perm = rng.permutation(rows_d[d])
                part[d] = np.split(perm, np.cumsum(sizes[d])[:-1])
            null.append([stats_of({d: part[d][b] for d in sets}, False) for b in range(B)])
            if (p + 1) % 10 == 0:
                print(f'    partition {p + 1}/{n_perm} ({(time.time() - t0) / (p + 1):.0f} s each)',
                      flush=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    rows = []
    for k in MEASURES:
        ko = np.array([o[k][0] for o in obs])
        kn = np.array([[x[k][0] for x in part] for part in null])          # n_perm x B
        pool = kn.ravel()
        say(f'\n  --- {k}  (bin 1 = closest to the criterion)')
        say(f'  {"bin":<5}{"value":>9}{"P species":>11}{"random-bin med [5-95]":>26}'
            f'{"P_low":>8}{"P_high":>8}{"diff vs previous":>18}')
        for b in range(B):
            pl = (1 + np.sum(pool <= ko[b] + 1e-12)) / (pool.size + 1)
            ph = (1 + np.sum(pool >= ko[b] - 1e-12)) / (pool.size + 1)
            dv = '' if b == 0 else f'{ko[b] - ko[b - 1]:+.3f}'
            say(f'  {b + 1:<5}{ko[b]:>+9.3f}{obs[b][k][1]:>11.3f}{np.median(pool):>+12.3f} '
                f'[{np.percentile(pool, 5):+.3f}, {np.percentile(pool, 95):+.3f}]'
                f'{pl:>8.3f}{ph:>8.3f}{dv:>18}')
            rows.append(dict(root=os.path.basename(root), B=B, common=common_mode, measure=k, bin=b + 1, value=ko[b],
                             p_species=obs[b][k][1], p_low=pl, p_high=ph))
        rho, slope = trend(ko)
        tn = np.array([trend(r) for r in kn])
        for name, s, col in (('Spearman rho', rho, 0), ('slope', slope, 1)):
            p2 = (1 + np.sum(np.abs(tn[:, col]) >= abs(s) - 1e-12)) / (n_perm + 1)
            p1 = (1 + np.sum(tn[:, col] <= s + 1e-12)) / (n_perm + 1)
            say(f'  trend {name:<13}{s:+.3f}   P two-sided {p2:.3f}   P decrease {p1:.3f}')
            rows.append(dict(root=os.path.basename(root), B=B, common=common_mode, measure=k, bin=f'trend {name}',
                             value=s, p_two_sided=p2, p_decrease=p1))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('roots', nargs='*',
                    default=['/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20'])
    ap.add_argument('--bins', type=int, default=5)
    ap.add_argument('--perm', type=int, default=100)
    ap.add_argument('--common', choices=('general', 'bin'), default='general',
                    help='general: residuals vs the common profile of the all-runs maps (fixed); '
                         'bin: recomputed in each bin (first version)')
    a = ap.parse_args()
    from Paper.analysis import paper_stats as pst
    tabs = []
    for root in a.roots:
        if not os.path.isdir(os.path.join(root, '07_state')):
            say(f'\n=== {root}: no 07_state, skipped')
            continue
        c = pst.Inputs(fmri_root=root).fmri()
        tabs.append(analyse(c, root, a.bins, a.perm, a.common))
    os.makedirs(F.OUT_DIR, exist_ok=True)
    out = os.path.join(F.OUT_DIR, f'fig4_noise_dose_B{a.bins}_{a.common}.txt')
    with open(out, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print(f'\n[saved] {out}')
    if tabs:
        x = os.path.join(F.OUT_DIR, f'fig4_noise_dose_B{a.bins}_{a.common}.xlsx')
        pd.concat(tabs).to_excel(x, index=False)
        print(f'[saved] {x}')


if __name__ == '__main__':
    main()
