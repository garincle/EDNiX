"""fig4_3d_control.py -- Fig. 4 phylogenetic measures computed on 3D group maps instead of the
aggregate of per-run vectors (Clément, 2026-11-26).

Why: Fig. 4d (selection_validation.species_signal) and fig4_residual_phylo.py build each dataset
profile as z(mean of the per-run P80/P20 vectors). The maps of Fig. 4a/c and of the surfaces are
3dttest++ group maps, whose profiled sub-brick (STAT_SUFFIX 'ttest-stat_fisher_cmap' = sub-brick 0)
is the voxelwise MEAN of the Fisher-z run maps; the P80/P20 of a mean map is not the mean of the
per-run P80/P20. Here every condition is rebuilt the way the figure maps are:
  voxelwise mean of the Fisher-z run maps that went into the all-runs 3dttest++ (input_runs/ next
  to the map, same grid, same group mask group_mask_rs.nii.gz) -> sri.compute_region_profile (same
  function, atlas and atlas level as the group-map profiles) -> P80/P20 over c['common'] -> z.
No 3dttest++, no ClustSim, no surface.

Conditions (same as fig4_residual_phylo.py): all runs, selected (final round), N_DRAWS random draws
of as many runs per dataset as selected (rng seed SEED + 2, as Fig. 4d). For each draw the SAME runs
give the 3D profile and the vector-aggregate profile, so the two sources are paired.

Measures (exact permutation of the 7 species, 7! = 5040; draws without P):
  M_raw, M_res, M_resLOSO, M_align   Spearman Mantel vs MRCA age (see fig4_residual_phylo.py)
  K_raw, K_resLOSO                    multivariate Blomberg K (Adams 2014 Syst Biol 63:685)
  sel vs rand P = (1 + #draws >= selected) / (N_DRAWS + 1)   (min 1/101 with 100 draws)

Check printed first: r and max |diff| between the profile rebuilt here and the stored profile of
the figure map (all-runs map, round-final kept map). r ~ 1 means the rebuild reproduces the figure.

    python fig4_3d_control.py [--draws 100] [OUTPUT_ROOT ...]  (default: reference 80 %)
Output: printed + ~/ednix_release_v4/fig4_3d_control.txt and fig4_3d_control_draws.xlsx
"""
import argparse
import contextlib
import io
import itertools
import os
import re
import shutil
import sys
import tempfile
import time

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

SEED = 0
OUT_DIR = os.environ.get('EDNIX_FIG4_OUT') or os.path.expanduser('~/ednix_release_v4')
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


# ── statistics (same code as fig4_residual_phylo.py) ─────────────────────────────────────────
def _z(v):
    v = np.asarray(v, float)
    return (v - np.nanmean(v)) / np.nanstd(v)


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


def species_means(groups, sp_of_ds, sps):
    return np.vstack([np.nanmean([groups[d] for d in groups if sp_of_ds[d] == s], axis=0) for s in sps])


def common(groups, sp_of_ds, species):
    return _z(np.nanmedian([np.nanmedian([groups[d] for d in groups if sp_of_ds[d] == s], axis=0)
                            for s in species], axis=0))


def resid(g, C):
    ok = np.isfinite(g) & np.isfinite(C)
    return g - np.cov(g[ok], C[ok])[0, 1] / np.var(C[ok], ddof=1) * C


def measures(groups, sp_of_ds, sps):
    Cg = common(groups, sp_of_ds, sps)
    res = {d: resid(g, Cg) for d, g in groups.items()}
    loso, align = {}, {}
    for s in sps:
        Cs = common(groups, sp_of_ds, [t for t in sps if t != s])
        for d in groups:
            if sp_of_ds[d] == s:
                loso[d] = resid(groups[d], Cs)
        align[s] = _corr(species_means({d: g for d, g in groups.items() if sp_of_ds[d] == s},
                                       sp_of_ds, [s])[0], Cs)
    return dict(raw=species_means(groups, sp_of_ds, sps), res=species_means(res, sp_of_ds, sps),
                resLOSO=species_means(loso, sp_of_ds, sps), align=np.array([align[s] for s in sps]))


def dist_corr(Y):
    n = len(Y)
    D = np.zeros((n, n))
    for i, j in itertools.combinations(range(n), 2):
        D[i, j] = D[j, i] = 1.0 - _corr(Y[i], Y[j])
    return D


class Tests:
    def __init__(self, Dp, Cphy):
        self.n = len(Dp)
        self.iu = np.triu_indices(self.n, 1)
        self.rp = stats.rankdata(Dp[self.iu])
        self.perms = [list(p) for p in itertools.permutations(range(self.n))]
        self.Ci = np.linalg.inv(Cphy)
        one = np.ones(self.n)
        self.k_exp = (np.trace(Cphy) - self.n / (one @ self.Ci @ one)) / (self.n - 1)

    def mantel(self, D, with_p=True):
        def rho(p):
            return float(np.corrcoef(stats.rankdata(D[np.ix_(p, p)][self.iu]), self.rp)[0, 1])
        obs = rho(list(range(self.n)))
        if not with_p:
            return obs, None
        null = np.array([rho(p) for p in self.perms])
        return obs, float(np.mean(null >= obs - 1e-12))

    def kmult(self, Y, with_p=True):
        Y = np.where(np.isfinite(Y), Y, 0.0)
        one = np.ones(self.n)

        def k(Yp):
            a = (one @ self.Ci @ Yp) / (one @ self.Ci @ one)
            E = Yp - np.outer(one, a)
            return (np.trace(E.T @ E) / np.trace(E.T @ self.Ci @ E)) / self.k_exp
        obs = k(Y)
        if not with_p:
            return obs, None
        null = np.array([k(Y[p]) for p in self.perms])
        return obs, float(np.mean(null >= obs - 1e-12))

    def all(self, M, with_p=True):
        a = M['align']
        Da = np.abs(a[:, None] - a[None, :])
        return dict(M_raw=self.mantel(dist_corr(M['raw']), with_p),
                    M_res=self.mantel(dist_corr(M['res']), with_p),
                    M_resLOSO=self.mantel(dist_corr(M['resLOSO']), with_p),
                    M_align=self.mantel(Da, with_p),
                    K_raw=self.kmult(M['raw'], with_p),
                    K_resLOSO=self.kmult(M['resLOSO'], with_p))


# ── run keys ─────────────────────────────────────────────────────────────────────────────────
_NULL = {'', 'none', 'nan', 'na', 'all', 'null'}


def _tok(x, prefix):
    """Normalised BIDS token: prefix removed, lower case, leading zeros removed ('01' = '1'),
    absent values ('', None, 'NA', 'None', 'ALL') -> None."""
    x = str(x).strip()
    x = x[len(prefix):] if x.lower().startswith(prefix) else x
    if x.lower() in _NULL:
        return None
    x = x.lower()
    return (x.lstrip('0') or '0') if x.isdigit() else x


def _rk(sub, ses, run):
    return _tok(sub, 'sub-'), _tok(ses, 'ses-'), _tok(run, 'run-')


def pair_runs(vec_keys, map_keys):
    """Match every run vector to one map of input_runs/. vec_keys {row: (sub, ses, run)},
    map_keys iterable of (sub, ses, run). Exact match first; otherwise the unique map of the same
    subject whose session and run agree wherever both are given (a token absent on one side,
    e.g. no ses- folder, does not block the match). A map is never used twice.
    Returns ({row: map key}, [rows unmatched], [map keys unmatched], [rows ambiguous])."""
    maps = list(dict.fromkeys(map_keys))
    free = set(maps)
    out, amb = {}, []
    for row, k in vec_keys.items():                       # 1) exact
        if k in free:
            out[row] = k
            free.discard(k)
    for row, (s, se, r) in vec_keys.items():              # 2) compatible and unique
        if row in out:
            continue
        cand = [m for m in maps if m in free and m[0] == s
                and (se is None or m[1] is None or m[1] == se)
                and (r is None or m[2] is None or m[2] == r)]
        if len(cand) == 1:
            out[row] = cand[0]
            free.discard(cand[0])
        elif len(cand) > 1:
            amb.append(row)
    miss = [row for row in vec_keys if row not in out]
    return out, miss, [m for m in maps if m in free], amb


def input_runs(map_path):
    """{normalised (sub, ses, run): path} of the Fisher-z run maps that went into the 3dttest++
    of map_path."""
    d = os.path.join(os.path.dirname(map_path), 'input_runs')
    if not os.path.isdir(d):
        raise FileNotFoundError(f'no input_runs/ next to {map_path}')
    out = {}
    for f in sorted(os.listdir(d)):
        m = re.match(r'^\d+_sub-(.+?)_ses-(.+?)_run-(.+?)\.nii\.gz$', f)
        if m:
            out[_rk(*m.groups())] = os.path.join(d, f)
    return out


def run_table(c):
    """run_vectors (selection_validation) + the (sub, ses, run) key of every row."""
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    cfg = c['cfg']
    value_col, norm = cfg['VALUE_COL'], cfg['ZSCORE']
    sol, com = c['species_of_label'], c['common']
    labels = sorted(c['profiles_by_label'])
    vecs, ds, selected, keys = [], [], [], []
    for i, lab in enumerate(labels):
        kept = set(c['selected_units'].get(lab, {}))
        mem = {tuple(str(x) for x in k): v for k, v in c['members_by_label'].get(lab, {}).items()}
        for key, prof in c['profiles_by_label'][lab].items():
            v = fa._ordered_common_values(prof, com, value_col)
            if not np.isfinite(v).any():
                continue
            runs = mem.get(tuple(str(x) for x in key), [key])
            if len(runs) != 1:
                raise RuntimeError(f'{lab}: unit {key} has {len(runs)} runs -- this control '
                                   f'assumes UNIT="run"')
            r = runs[0]
            vecs.append(fa._normalize_values(v, norm))
            ds.append(i)
            selected.append(key in kept)
            keys.append(_rk(r[0], r[1], r[2]))
    return (np.vstack(vecs), np.array(ds), np.array(selected), keys,
            np.array([sol.get(l, l) for l in labels]), labels)


# ── 3D maps of one dataset ───────────────────────────────────────────────────────────────────
class DatasetMaps:
    """Fisher-z run maps of one dataset (input_runs of its all-runs 3dttest++), held in memory on
    the voxels of the group mask that carry an atlas label. profile(keys) = regional profile of
    their voxelwise mean, written as a NIfTI and read by sri.compute_region_profile."""

    def __init__(self, c, label, map_all, tmpdir):
        from Statistics.Group_fMRI.run_selection import profiles as sri
        from Statistics.Group_fMRI.run_selection import units as fu
        from Paper.analysis.fmri_fingerprints import profile_stats as fa
        self.sri, self.fa = sri, fa
        self.label, self.tmp = label, os.path.join(tmpdir, f'{label}_mean.nii.gz')
        self.level = c['cfg']['ATLAS_LEVEL']
        self.value_col, self.common = c['cfg']['VALUE_COL'], c['common']
        cb = {b['label']: b for b in c['bids_configs']}[label]
        run_keys = [rk for rks in c['members_by_label'].get(label, {}).values() for rk in rks]
        self.atlas = (fu.find_matching_atlas_volume(sri, cb, run_keys, map_all, verbose=False,
                                                    label=label)
                      or sri.pick_representative_atlas_volume(cb['bids_dir']))
        self.label_df = sri.parse_itk_snap_label_file(cb['label_path'])
        ref = nib.load(map_all)
        self.shape, self.affine = ref.shape[:3], ref.affine
        mpath = os.path.join(os.path.dirname(map_all), 'group_mask_rs.nii.gz')
        if os.path.isfile(mpath):
            mask = np.squeeze(nib.load(mpath).get_fdata()) > 0
            self.mask_src = 'group_mask_rs.nii.gz'
        else:   # 3dttest++ writes 0 outside its -mask
            mask = np.squeeze(ref.get_fdata()) != 0
            self.mask_src = 'non-zero voxels of the all-runs map (group_mask_rs.nii.gz absent)'
        atl = np.squeeze(nib.load(self.atlas).get_fdata())
        atl = (atl > 0).any(axis=3) if atl.ndim == 4 else atl > 0
        if mask.shape != self.shape or atl.shape != self.shape:
            raise ValueError(f'{label}: grid mismatch map {self.shape} / mask {mask.shape} / '
                             f'atlas {atl.shape}')
        self.vox = np.flatnonzero((mask & atl).ravel())
        self.paths = input_runs(map_all)
        self.rows = {}

    def load(self, keys):
        for k in keys:
            if k in self.rows:
                continue
            img = nib.load(self.paths[k])
            if img.shape[:3] != self.shape:
                raise ValueError(f'{self.label}: {self.paths[k]} grid {img.shape} != {self.shape}')
            self.rows[k] = np.squeeze(img.get_fdata(dtype=np.float32)).ravel()[self.vox]

    def raw_profile(self, keys):
        """Unnormalised P80/P20 vector over c['common'] of the mean map of `keys`."""
        keys = list(keys)
        self.load(keys)
        m = np.mean(np.vstack([self.rows[k] for k in keys]), axis=0, dtype=np.float64)
        vol = np.zeros(int(np.prod(self.shape)), np.float32)
        vol[self.vox] = m
        nib.save(nib.Nifti1Image(vol.reshape(self.shape), self.affine), self.tmp)
        with contextlib.redirect_stdout(io.StringIO()):     # one [INFO] line per call
            prof = self.sri.compute_region_profile(self.tmp, self.atlas, self.label_df,
                                                   atlas_level=self.level)
        return self.fa._ordered_common_values(prof, self.common, self.value_col)


def _stored(c, group, lab):
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    v = c['group_map_profiles'].get(group, {}).get(lab)
    if v is None:
        return None
    return fa._ordered_common_values(v[1] if isinstance(v, tuple) else v, c['common'],
                                     c['cfg']['VALUE_COL'])


def _cmp(a, b):
    if b is None:
        return 'no stored profile'
    ok = np.isfinite(a) & np.isfinite(b)
    return f'r = {_corr(a, b):.4f}, max |diff| = {np.max(np.abs(a[ok] - b[ok])):.2e} ({ok.sum()} values)'


# ── analysis ─────────────────────────────────────────────────────────────────────────────────
def analyse(c, root, n_draws):
    from Paper.analysis.fmri_fingerprints import phylo
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    vecs, ds, selected, keys, sp_of_ds, labels = run_table(c)
    sets = np.unique(ds)
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    Dp, Cphy = phylo.phylo_matrices(sps)
    T = Tests(Dp, Cphy)
    maps = srf.map_paths_by_dataset(c['all_units_index'], c['map_index_final'])
    say(f'\n=== {os.path.basename(root)}\n  species: {", ".join(sps)}; {vecs.shape[1]} values; '
        f'{int(selected.sum())} selected / {len(selected)} runs; {n_draws} draws')

    tmpdir = tempfile.mkdtemp(dir='/dev/shm' if os.path.isdir('/dev/shm') else None)
    try:
        dm, idx_all, idx_sel, all_keys_3d, mapkey = {}, {}, {}, {}, {}
        say('\n  check: profile rebuilt from the run maps vs stored profile of the figure map')
        for d in sets:
            lab = labels[d]
            if 'all' not in maps.get(lab, {}):
                raise RuntimeError(f'{lab}: no all-runs group map in all_units_index')
            dm[d] = DatasetMaps(c, lab, maps[lab]['all'], tmpdir)
            rows = np.flatnonzero(ds == d)
            m2v, miss, extra, amb = pair_runs({i: keys[i] for i in rows}, dm[d].paths)
            for i, mk in m2v.items():
                mapkey[i] = mk
            have = np.array([i in m2v for i in rows])
            idx_all[d] = rows[have]                                  # universe of the draws
            idx_sel[d] = rows[have & selected[rows]]
            all_keys_3d[d] = list(dm[d].paths)                       # exactly the figure map
            miss_sel = int((selected[rows] & ~have).sum())
            say(f'  {lab}: {len(dm[d].paths)} run maps in input_runs/, {len(rows)} run vectors, '
                f'{len(m2v)} paired, {len(miss)} vectors without map ({len(amb)} ambiguous), '
                f'{len(extra)} maps without vector, {len(idx_sel[d])}/{int(selected[rows].sum())} '
                f'selected paired; {len(dm[d].vox)} voxels; mask = {dm[d].mask_src}')
            if miss_sel or len(idx_sel[d]) < 2:
                ex_v = [keys[i] for i in miss[:3]]
                ex_m = extra[:3] or list(dm[d].paths)[:3]
                raise RuntimeError(
                    f'{lab}: {miss_sel} of {int(selected[rows].sum())} selected run(s) could not be '
                    f'paired with a run map of {os.path.dirname(maps[lab]["all"])}/input_runs/. '
                    f'Normalised (sub, ses, run) keys -- run vectors: {ex_v}; maps: {ex_m}. '
                    f'Nothing computed for this root.')
            if len(m2v) < len(rows):
                say(f'    [WARN] {len(rows) - len(m2v)} unpaired run vector(s) are left out of the '
                    f'draws, e.g. {[keys[i] for i in miss[:3]]}')
            say(f'    all runs  vs all-runs map : {_cmp(dm[d].raw_profile(all_keys_3d[d]), _stored(c, "all", lab))}')
            sk = [mapkey[i] for i in idx_sel[d]]
            if 'kept_final' in maps.get(lab, {}):
                _, only_sel, only_map, _ = pair_runs(dict(enumerate(sk)),
                                                     input_runs(maps[lab]['kept_final']))
                if only_sel or only_map:
                    say(f'    [WARN] kept_final map inputs != selected runs ({len(only_map)} only '
                        f'in map, {len(only_sel)} only in selection)')
            say(f'    selected  vs kept_final map: '
                f'{_cmp(dm[d].raw_profile(sk), _stored(c, "kept_final", lab))}')

        def prof3d(idx_by_ds):
            return {d: _z(dm[d].raw_profile([mapkey[i] for i in idx])) for d, idx in idx_by_ds.items()}

        def profvec(idx_by_ds):                                       # = ss.group_profiles
            return {d: _z(np.nanmean(vecs[idx], axis=0)) for d, idx in idx_by_ds.items()}

        res = {('3D maps', 'all runs'): T.all(measures(
                   {d: _z(dm[d].raw_profile(all_keys_3d[d])) for d in sets}, sp_of_ds, sps)),
               ('3D maps', 'selected'): T.all(measures(prof3d(idx_sel), sp_of_ds, sps)),
               ('vectors', 'all runs'): T.all(measures(profvec(idx_all), sp_of_ds, sps)),
               ('vectors', 'selected'): T.all(measures(profvec(idx_sel), sp_of_ds, sps))}
        rng = np.random.default_rng(SEED + 2)
        draws, t0 = {'3D maps': [], 'vectors': []}, time.time()
        for i in range(n_draws):
            pick = {d: rng.choice(idx_all[d], len(idx_sel[d]), replace=False) for d in sets}
            draws['3D maps'].append(T.all(measures(prof3d(pick), sp_of_ds, sps), with_p=False))
            draws['vectors'].append(T.all(measures(profvec(pick), sp_of_ds, sps), with_p=False))
            if (i + 1) % 10 == 0:
                print(f'    draw {i + 1}/{n_draws} ({(time.time() - t0) / (i + 1):.1f} s/draw)',
                      flush=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    rows = []
    for src in ('3D maps', 'vectors'):
        say(f'\n  --- {src} ' + ('(voxelwise mean of the Fisher-z run maps, as the figure maps)'
                                 if src == '3D maps' else
                                 '(mean of the per-run vectors, = Fig. 4d / fig4_residual_phylo; '
                                 'same runs)'))
        say(f'  {"measure":<11}{"all runs (P)":>18}{"selected (P)":>18}{"random med [95th]":>22}'
            f'{"sel vs rand P":>15}')
        for k in res[(src, 'selected')]:
            rr = np.array([x[k][0] for x in draws[src]])
            s, a = res[(src, 'selected')][k], res[(src, 'all runs')][k]
            pv = (1 + np.sum(rr >= s[0] - 1e-12)) / (n_draws + 1)
            say(f'  {k:<11}{a[0]:>+9.3f} ({a[1]:.3f}){s[0]:>+11.3f} ({s[1]:.3f})'
                f'{np.median(rr):>+12.3f} [{np.percentile(rr, 95):+.3f}]{pv:>13.3f}')
            rows += [dict(root=os.path.basename(root), source=src, measure=k, pool=p, draw=-1,
                          value=res[(src, p)][k][0], p_species_perm=res[(src, p)][k][1])
                     for p in ('all runs', 'selected')]
            rows += [dict(root=os.path.basename(root), source=src, measure=k, pool='random', draw=j,
                          value=v, p_species_perm=np.nan) for j, v in enumerate(rr)]
    say('\n  3D vs vectors on the same random draws: Spearman rho across draws')
    for k in res[('3D maps', 'selected')]:
        a = [x[k][0] for x in draws['3D maps']]
        b = [x[k][0] for x in draws['vectors']]
        say(f'  {k:<11}rho = {stats.spearmanr(a, b)[0]:+.3f}')
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('roots', nargs='*',
                    default=['/scratch2/EDNiX/results/EDNiX_Figures/Selection_EDNiX_VF_quant20'])
    ap.add_argument('--draws', type=int, default=100)
    a = ap.parse_args()
    from Paper.analysis import paper_stats as pst
    tabs = []
    for root in a.roots:
        if not os.path.isdir(os.path.join(root, '07_state')):
            say(f'\n=== {root}: no 07_state, skipped')
            continue
        c = pst.Inputs(fmri_root=root).fmri()
        tabs.append(analyse(c, root, a.draws))
    os.makedirs(OUT_DIR, exist_ok=True)
    out = os.path.join(OUT_DIR, 'fig4_3d_control.txt')
    with open(out, 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print(f'\n[saved] {out}')
    if tabs:
        x = os.path.join(OUT_DIR, 'fig4_3d_control_draws.xlsx')
        pd.concat(tabs).to_excel(x, index=False)
        print(f'[saved] {x}')


if __name__ == '__main__':
    main()
