"""fig4_seed_stability.py -- does Fig. 4d (phylogenetic gradient) depend on the random draws?

What is random in Fig. 4d (Paper/analysis/fmri_fingerprints/selection_validation.py):
  - the run selection itself: NO (deterministic LOSO consensus, read from 07_state)
  - Mantel rho and exact P of 'all runs' and 'selected': NO (7! = 5040 exact permutations)
  - Delta rho selected vs all runs (upper bracket): NO (exact permutations)
  - grey violin 'random 10 runs', its median P, and the 'selected vs random' bracket P:
    YES -- 200 draws of 10 runs per dataset, rng = default_rng(SEED + 2), SEED = 0
  - non-circular check (stats only): YES -- 50 random splits of the regions + 200 draws,
    rng = default_rng(SEED + 3)
This script recomputes Fig. 4d (and 4e) for several seeds and with more draws, on the same
07_state as run_paper.py, and reports the spread of every seed-dependent number.

    python fig4_seed_stability.py                     # seeds 0-9, 200 draws (as the paper)
    python fig4_seed_stability.py --draws 1000        # finer P resolution (1/1001)
    python fig4_seed_stability.py --heldout           # + non-circular check (slow)

Output: <PAPER_DIR>/Figure_4/seed_stability/fig4_seed_stability.csv + .txt
"""
import argparse
import os
import sys
import time

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from Paper.analysis import paper_data as pdat  # noqa: E402
from Paper.analysis import paper_stats as pst  # noqa: E402
from Paper.analysis.fmri_fingerprints import selection_validation as sv  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seeds', type=int, default=10, help='number of seeds (0..n-1)')
    ap.add_argument('--draws', type=int, default=sv.N_DRAWS, help='random draws per seed')
    ap.add_argument('--heldout', action='store_true', help='also the non-circular check')
    a = ap.parse_args()

    out_dir = os.path.join(pdat.PAPER_DIR, 'Figure_4', 'seed_stability')
    os.makedirs(out_dir, exist_ok=True)
    c = pst.Inputs().fmri()
    vecs, ds, selected, sp_of_ds, labels = sv.run_vectors(c)

    L = [f'07_state: {pdat.FMRI_SELECTION_ROOT}',
         f'{len(labels)} datasets, {len(set(sp_of_ds))} species, {vecs.shape[1]} regional values',
         'runs per dataset (all / selected):']
    for i, lab in enumerate(labels):
        L.append(f'  {lab} ({sp_of_ds[i]}): {int((ds == i).sum())} / {int(((ds == i) & selected).sum())}')

    rows = []
    for seed in range(a.seeds):
        t0 = time.time()
        sp = sv.species_signal(vecs, ds, selected, sp_of_ds, n_draws=a.draws, seed=seed)
        m = sp['mantel']['raw']
        r = dict(seed=seed, n_draws=a.draws,
                 rho_all=m['all'][0], p_all_exact=m['all'][1],
                 rho_selected=m['selected'][0], p_selected_exact=m['selected'][1],
                 p_delta_sel_vs_all_exact=sp['mantel_delta']['raw']['p'],
                 rho_random_median=float(np.median(m['random'])),
                 rho_random_p95=float(np.percentile(m['random'], 95)),
                 p_random_median=float(np.median(m['random_p'])),
                 p_selected_vs_random=m['p_vs_random'],
                 gap_resid_selected=sp['gap_sel'], p_gap_resid_selected=sp['p_sel'],
                 p_gap_resid_sel_vs_random=sp['p_vs_random'])
        if a.heldout:
            ph = sv.phylo_heldout(vecs, ds, sp_of_ds, n_draws=a.draws, seed=seed)
            r.update(heldout_rho_selected=ph['selected'],
                     heldout_rho_random_median=float(np.median(ph['random'])),
                     heldout_p=ph['p'])
        rows.append(r)
        print(f'seed {seed}: selected rho {r["rho_selected"]:+.3f} (exact P {r["p_selected_exact"]:.3g}); '
              f'selected vs random P {r["p_selected_vs_random"]:.3g}; '
              f'{time.time() - t0:.0f} s', flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out_dir, 'fig4_seed_stability.csv'), index=False)
    L += ['', f'{a.seeds} seeds x {a.draws} draws (paper: seed 0, {sv.N_DRAWS} draws)',
          'deterministic (must be identical across seeds):']
    for k in ('rho_all', 'p_all_exact', 'rho_selected', 'p_selected_exact',
              'p_delta_sel_vs_all_exact'):
        L.append(f'  {k}: {df[k].iloc[0]:.4g} (range over seeds {df[k].max() - df[k].min():.2g})')
    L.append('seed-dependent: median [min, max] over seeds; fraction of seeds with P < 0.05')
    for k in [c_ for c_ in df.columns if c_ not in ('seed', 'n_draws', 'rho_all', 'p_all_exact',
                                                    'rho_selected', 'p_selected_exact',
                                                    'p_delta_sel_vs_all_exact')]:
        v = df[k]
        s = f'  {k}: {v.median():.4g} [{v.min():.4g}, {v.max():.4g}]'
        if k.startswith('p_') or k.endswith('_p'):
            s += f'; P < 0.05 in {(v < 0.05).sum()}/{len(v)} seeds'
        L.append(s)
    txt = os.path.join(out_dir, 'fig4_seed_stability.txt')
    with open(txt, 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))
    print(f'\n-> {txt}')


if __name__ == '__main__':
    main()
