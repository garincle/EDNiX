"""fig4_matrix_phylo.py -- phylogenetic signal of the whole region x region correlation matrices
(Clément, 2026-11-27), in the same groups as the seed analyses.

Data: the per-run matrices of EDNiX step 10 (modalities/fMRI/_10_Correl_matrix.py),
  <bids>/sub-<s>/[ses-<x>/]func/acpc-func/Stats/Correl_matrix/EDNIxCSCLR/correlation/
      EDNIxCSCLR_<ATLAS_LEVEL - 1>_run_<i>_correlation_matrix.csv
read with the reader of the matrix version of the selection
(Paper/analysis/sensitivity_analysis/fmri_selection/matrices.MatrixProfiles: run index -> BIDS run
via the *_filtered.json of the same step). Nodes = the regions of the seed analysis c['common']
(homologous regions; the seed region is not among them, SEED_REGION_EXCLUDE_ANALYSES).
Edges, L/R pooled as in matrices.py: 'a <> b |intra' (L-L, R-R), 'a <> b |inter' (L-R), 'a |homotopic';
value = mean Fisher z (arctanh r) of the hemispheric versions. Edges present in every dataset only.

Runs are paired with the runs of the seed analysis (same subject / session / run), so 'selected' is
the Fig. 4 selection (made on the seed maps) and the bins are those of fig4_noise_dose.py (r with the
seed selection criterion). Group matrix = mean Fisher z of its runs, NOT normalised.
Groups: all (every run with a matrix), selected, bin1..B; nulls: selected vs random draws of as many
runs per dataset, bins vs random partitions into bins of the same sizes.
Measures (fig4_amplitude_phylo.measures, species means, exact P over 7!): K_raw, K_resSub
(g - general LOSO common matrix of 'all'), K_resReg (regression residual), K_amp (RMS of the edges),
M_euc, M_eucRes (Euclidean, amplitude-aware), M_corr (1 - r, amplitude-blind); plus the
within / between species amplitude ratio with its size null.

    python fig4_matrix_phylo.py [--bins 5] [--draws 1000] [OUTPUT_ROOT]
Output: ~/ednix_release_v4/fig4_matrix_phylo/fig4_matrix_phylo.txt / .xlsx
Needs fig4_3d_control.py, fig4_noise_dose.py, fig4_amplitude_phylo.py in the same folder.
"""
import argparse
import contextlib
import io
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig4_3d_control as F  # noqa: E402
import fig4_noise_dose as N  # noqa: E402
import fig4_amplitude_phylo as A  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SEED = 0
OUT = os.path.join(F.OUT_DIR, 'fig4_matrix_phylo')
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


def read_matrix_runs(c, cb, regions):
    """{(sub, ses, run) normalised: {edge base_name: mean Fisher z}} of one dataset."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Paper.analysis.sensitivity_analysis.fmri_selection import matrices as mx
    cfg = c['cfg']
    mp = mx.MatrixProfiles(sri, c['bids_configs'], node_regions=regions, value_col='median_r')
    label_df = sri.parse_itk_snap_label_file(cb['label_path'])
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        profs, _ = mp.compute_all_run_profiles(cb['species'], cb['bids_dir'], label_df,
                                               cfg.get('CLASSIFICATION_PATH'),
                                               category=cfg.get('CATEGORY', 'All'),
                                               atlas_level=cfg['ATLAS_LEVEL'])
    for ln in buf.getvalue().splitlines():
        if 'WARN' in ln or 'nodes' in ln:
            say('    ' + ln.strip())
    out = {}
    for key, p in profs.items():
        v = pd.to_numeric(p['median_r'], errors='coerce').clip(-0.999999, 0.999999)
        z = pd.Series(np.arctanh(v.to_numpy()), index=p['base_name'].astype(str)).groupby(level=0).mean()
        out[F._rk(key[0], key[1], key[2])] = z.to_dict()
    return out


def amp_ratio(G, sp_of_ds):
    a = {d: np.sqrt(np.mean(g ** 2)) for d, g in G.items()}
    ds_ = sorted(a)
    w = [abs(a[i] - a[j]) for i, j in itertools.combinations(ds_, 2) if sp_of_ds[i] == sp_of_ds[j]]
    b = [abs(a[i] - a[j]) for i, j in itertools.combinations(ds_, 2) if sp_of_ds[i] != sp_of_ds[j]]
    return float(np.mean(w) / np.mean(b))


def analyse(c, root, B, n_draws):
    from Paper.analysis.fmri_fingerprints import phylo
    vecs, ds, selected, keys, sp_of_ds, labels = F.run_table(c)
    sets = np.unique(ds)
    sps = phylo.order_species(sorted(set(sp_of_ds)))
    T = F.Tests(*phylo.phylo_matrices(sps))
    regions = A.regions_of_common(c['common'])
    sc, _ = N.scores(c, vecs, ds, labels)
    cb_of = {b['label']: b for b in c['bids_configs']}
    say(f'\n=== {os.path.basename(root)}: correlation matrices, {len(regions)} homologous nodes, '
        f'B = {B}, {n_draws} null draws')
    t0 = time.time()
    raw, idx_d = {}, {}
    for d in sets:
        lb = labels[d]
        say(f'  {lb}:')
        runs = read_matrix_runs(c, cb_of[lb], regions)
        rws = np.flatnonzero(ds == d)
        m2v, miss, extra, amb = F.pair_runs({i: keys[i] for i in rws}, runs)
        for i, k in m2v.items():
            raw[i] = runs[k]
        idx_d[d] = np.array(sorted(m2v))
        say(f'    {len(runs)} run matrices, {len(m2v)}/{len(rws)} seed runs paired, '
            f'{int(selected[idx_d[d]].sum())}/{int(selected[rws].sum())} selected paired, '
            f'{len(extra)} matrices without seed run ({time.time() - t0:.0f} s)')
        if selected[rws].sum() and not selected[idx_d[d]].sum():
            raise RuntimeError(f'{lb}: no selected run has a matrix; keys e.g. seed '
                               f'{[keys[i] for i in rws[:3]]}, matrix {list(runs)[:3]}')
    edges = sorted(set.intersection(*[set(e for i in idx_d[d] for e in raw[i]) for d in sets]))
    E = {i: np.array([raw[i].get(e, np.nan) for e in edges]) for i in raw}

    def G(idx_by_ds):
        return {d: np.nanmean([E[i] for i in idx], axis=0) for d, idx in idx_by_ds.items()}

    GA = G(idx_d)
    ok = np.all([np.isfinite(GA[d]) for d in sets], axis=0)
    edges = [e for e, k in zip(edges, ok) if k]
    E = {i: v[ok] for i, v in E.items()}
    GA = G(idx_d)
    n_intra = sum('|intra' in e for e in edges)
    n_hom = sum('|homotopic' in e for e in edges)
    say(f'  {len(edges)} edges in every dataset ({n_intra} intra, {len(edges) - n_intra - n_hom} '
        f'inter, {n_hom} homotopic)')
    Cs = A.loso_common(GA, sp_of_ds, sps)
    sel_d = {d: idx_d[d][selected[idx_d[d]]] for d in sets}
    rows_d = {}
    for d in sets:
        r = idx_d[d][np.isfinite(sc[idx_d[d]])]
        rows_d[d] = r[np.argsort(-sc[r], kind='stable')]
    bins = {d: np.array_split(rows_d[d], B) for d in sets}
    sizes = {d: [len(x) for x in bins[d]] for d in sets}
    groups = {'all': GA, 'selected': G(sel_d)}
    for b in range(B):
        groups[f'bin{b + 1}'] = G({d: bins[d][b] for d in sets})
    obs = {g: A.measures(T, Gg, sp_of_ds, sps, Cs, True) for g, Gg in groups.items()}
    ratio = {g: amp_ratio(Gg, sp_of_ds) for g, Gg in groups.items()}
    rng = np.random.default_rng(SEED + 17)
    null_sel, null_bin, rat_sel, rat_bin = [], [], [], []
    for _ in range(n_draws):
        Gr = G({d: rng.choice(idx_d[d], len(sel_d[d]), replace=False) for d in sets})
        null_sel.append(A.measures(T, Gr, sp_of_ds, sps, Cs, False))
        rat_sel.append(amp_ratio(Gr, sp_of_ds))
        part = {d: np.split(rng.permutation(rows_d[d]), np.cumsum(sizes[d])[:-1]) for d in sets}
        Gb = G({d: part[d][rng.integers(B)] for d in sets})
        null_bin.append(A.measures(T, Gb, sp_of_ds, sps, Cs, False))
        rat_bin.append(amp_ratio(Gb, sp_of_ds))
    print(f'  null draws done ({time.time() - t0:.0f} s)', flush=True)

    rows = []
    km = list(obs['all'])
    say(f'\n  {"group":<10}' + ''.join(f'{k:>17}' for k in km) + f'{"amp ratio":>11}')
    for g in groups:
        say(f'  {g:<10}' + ''.join(f'{obs[g][k][0]:>+9.3f} ({obs[g][k][1]:.3f})' for k in km)
            + f'{ratio[g]:>11.2f}')
        nl = null_sel if g == 'selected' else null_bin if g.startswith('bin') else None
        for k in km:
            r = dict(group=g, measure=k, value=obs[g][k][0], p_species=obs[g][k][1])
            if nl is not None:
                v = np.array([z[k][0] for z in nl])
                r.update(null_median=np.median(v), null_p5=np.percentile(v, 5),
                         null_p95=np.percentile(v, 95),
                         p_high=(1 + np.sum(v >= obs[g][k][0] - 1e-12)) / (v.size + 1))
            rows.append(r)
        rn = rat_sel if g == 'selected' else rat_bin if g.startswith('bin') else None
        r = dict(group=g, measure='amp_ratio_within_between', value=ratio[g])
        if rn is not None:
            v = np.array(rn)
            r.update(null_median=np.median(v), null_p5=np.percentile(v, 5), null_p95=np.percentile(v, 95),
                     p_low=(1 + np.sum(v <= ratio[g] + 1e-12)) / (v.size + 1))
        rows.append(r)
    tab = pd.DataFrame(rows)
    say('\n  size control (P_high for K and Mantel; P_low for the amplitude ratio, low = species-like)')
    for g in list(groups)[1:]:
        t = tab[tab.group == g].set_index('measure')
        say(f'  {g:<10}' + ''.join(f'{k}: {t.loc[k, "null_median"]:+.3f} -> P {t.loc[k, "p_high"]:.3f}   '
                                   for k in ('K_raw', 'K_resSub', 'K_resReg', 'M_corr'))
            + f'ratio: {t.loc["amp_ratio_within_between", "null_median"]:.2f} -> P_low '
              f'{t.loc["amp_ratio_within_between", "p_low"]:.3f}')
    amp = pd.DataFrame({g: {labels[d]: float(np.sqrt(np.mean(Gg[d] ** 2))) for d in sets}
                        for g, Gg in groups.items()})
    amp.insert(0, 'species', [sp_of_ds[d] for d in sets])
    say('\n  amplitude = RMS of the edge Fisher z, per dataset')
    say(amp.to_string(float_format=lambda x: f'{x:.3f}'))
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
    with open(os.path.join(OUT, 'fig4_matrix_phylo.txt'), 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    with pd.ExcelWriter(os.path.join(OUT, 'fig4_matrix_phylo.xlsx')) as xw:
        tab.to_excel(xw, sheet_name='measures', index=False)
        amp.to_excel(xw, sheet_name='amplitude')
    print(f'\n[saved] {OUT}/fig4_matrix_phylo.txt / .xlsx')


if __name__ == '__main__':
    main()
