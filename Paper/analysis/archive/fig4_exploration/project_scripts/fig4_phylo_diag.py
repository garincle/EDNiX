"""fig4_phylo_diag.py -- which dataset / species makes the Fig. 4d phylogenetic gradient (Spearman Mantel,
species distance 1 - r vs MRCA age, raw group profiles of the selected runs) significant or not?

Same objects as Fig. 4d (selection_validation.run_vectors + fig4_species_structure.species_mantel),
for the CURRENT selection and, when it exists, the PREVIOUS one (<OUTPUT_ROOT>/_previous_runs/<latest>,
archived by every new run, or --old <root>):
  1. per dataset: runs all / selected, mean run-to-group r of the selected runs, r with the LOSO consensus
  2. Mantel all runs / selected (rho, exact P), species distance matrix of the selected runs
  3. leave-one-dataset-out and leave-one-species-out Mantel (selected runs)
  4. old vs new (if both): runs and selected runs per dataset, overlap of the selected runs, r between the
     old and new group profile of each dataset, and the SWAP test: new selection with ONE dataset put back
     to its old group profile -> the dataset whose swap restores the old rho is the one that changed it.

    python fig4_phylo_diag.py                      # current vs latest archived state
    python fig4_phylo_diag.py --old /path/to/older/OUTPUT_ROOT
Output: printed + <PAPER_DIR>/Figure_4/phylo_diag/fig4_phylo_diag.txt
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

import numpy as np  # noqa: E402

from Paper.analysis import paper_data as pdat  # noqa: E402
from Paper.analysis import paper_stats as pst  # noqa: E402
from Paper.analysis import fig4_species_structure as ss  # noqa: E402
from Paper.analysis.fmri_fingerprints import phylo  # noqa: E402
from Paper.analysis.fmri_fingerprints import selection_validation as sv  # noqa: E402

L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


def load(root):
    c = pst.Inputs(fmri_root=root).fmri()
    vecs, ds, selected, sp_of_ds, labels = sv.run_vectors(c)
    keys = []                                        # run keys in the order of run_vectors
    for lab in sorted(c['profiles_by_label']):
        for key in c['profiles_by_label'][lab]:
            keys.append((lab, key))
    return dict(vecs=vecs, ds=ds, sel=selected, sp=sp_of_ds, labels=labels, common=list(c['common']),
                keys=keys if len(keys) == len(ds) else None,
                selected_units={l_: set(v) for l_, v in c['selected_units'].items()})


def profiles(S, which='sel', labels_keep=None):
    idx = {d: np.flatnonzero((S['ds'] == d) & (S['sel'] if which == 'sel' else True))
           for d in np.unique(S['ds'])}
    if labels_keep is not None:
        idx = {d: i for d, i in idx.items() if S['labels'][d] in labels_keep}
    return {d: i for d, i in idx.items() if len(i)}, ss.group_profiles(S['vecs'], S['ds'], {
        d: i for d, i in idx.items() if len(i)})


def mantel(prof, sp):
    r, p = ss.species_mantel(prof, sp, with_p=True)
    return r, p


def describe(S, name):
    say(f'\n=== {name}: {len(S["labels"])} datasets, {S["vecs"].shape[1]} regional values')
    idx, g = profiles(S)
    cons = sv._loso_targets(S['vecs'], S['ds'], S['sp'])
    say(f'{"dataset":22s}{"species":12s}{"all":>6s}{"sel":>5s}{"r run-group":>13s}{"r LOSO cons":>13s}')
    for d, lab in enumerate(S['labels']):
        i = idx.get(d, [])
        rr = [sv._corr(S['vecs'][k], g[d]) for k in i] if len(i) else [np.nan]
        say(f'{lab:22s}{S["sp"][d]:12s}{int((S["ds"] == d).sum()):6d}{len(i):5d}'
            f'{np.nanmean(rr):13.3f}{sv._corr(g[d], cons[d]) if d in g else np.nan:13.3f}')
    for which in ('all', 'sel'):
        _, gp = profiles(S, which)
        r, p = mantel(gp, S['sp'])
        say(f'Mantel {"all runs" if which == "all" else "selected"}: rho = {r:+.3f}, exact P = {p:.4f}')
    sps = phylo.order_species(sorted(set(S['sp'][list(g)])))
    prof = {s: np.nanmean([g[d] for d in g if S['sp'][d] == s], axis=0) for s in sps}
    Dp, _ = phylo.phylo_matrices(sps)
    say('species distance 1 - r (selected) | MRCA age (Myr) below the diagonal')
    say(' ' * 11 + ''.join(f'{s[:9]:>10s}' for s in sps))
    for i, a in enumerate(sps):
        say(f'{a[:10]:11s}' + ''.join(
            f'{(1 - sv._corr(prof[a], prof[b])) if j > i else (Dp[i, j] if j < i else 0):10.3f}'
            for j, b in enumerate(sps)))
    say('leave-one-dataset-out (selected): rho, exact P')
    for d, lab in enumerate(S['labels']):
        gp = {k: v for k, v in g.items() if k != d}
        r, p = mantel(gp, S['sp'])
        say(f'  without {lab:22s} rho = {r:+.3f}  P = {p:.4f}')
    say('leave-one-species-out (selected): rho, exact P')
    for s in sps:
        gp = {k: v for k, v in g.items() if S['sp'][k] != s}
        r, p = mantel(gp, S['sp'])
        say(f'  without {s:22s} rho = {r:+.3f}  P = {p:.4f}')
    return g


def compare(O, N):
    say('\n=== OLD vs NEW')
    if O['common'] != N['common']:
        say(f'  regional values differ: old {len(O["common"])}, new {len(N["common"])}; only common ones '
            'are used for the profile comparison')
    common = [r for r in N['common'] if r in O['common']]
    io, inn = [O['common'].index(r) for r in common], [N['common'].index(r) for r in common]
    _, go = profiles(O)
    _, gn = profiles(N)
    lab_o = {l_: d for d, l_ in enumerate(O['labels'])}
    say(f'{"dataset":22s}{"runs old/new":>14s}{"sel old/new":>13s}{"same sel":>10s}{"r(old,new) sel":>16s}')
    for d, lab in enumerate(N['labels']):
        if lab not in lab_o:
            say(f'{lab:22s}  NEW dataset')
            continue
        e = lab_o[lab]
        so, sn = O['selected_units'].get(lab, set()), N['selected_units'].get(lab, set())
        r = sv._corr(go[e][io], gn[d][inn]) if e in go and d in gn else np.nan
        say(f'{lab:22s}{int((O["ds"] == e).sum()):7d}/{int((N["ds"] == d).sum()):<6d}'
            f'{len(so):6d}/{len(sn):<6d}{len(so & sn):10d}{r:16.3f}')
    for lab in O['labels']:
        if lab not in N['labels']:
            say(f'{lab:22s}  dataset REMOVED in the new selection')
    if O['common'] != N['common']:
        say('  swap test skipped: different regional values')
        return
    ro, po = mantel(go, O['sp'])
    rn, pn = mantel(gn, N['sp'])
    say(f'swap test: new rho {rn:+.3f} (P {pn:.4f}), old rho {ro:+.3f} (P {po:.4f}); new selection with ONE '
        'dataset back to its old group profile:')
    for d, lab in enumerate(N['labels']):
        if lab not in lab_o or lab_o[lab] not in go:
            continue
        g = dict(gn)
        g[d] = go[lab_o[lab]]
        r, p = mantel(g, N['sp'])
        say(f'  {lab:22s} rho = {r:+.3f}  P = {p:.4f}  (change {r - rn:+.3f})')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--new', default=pdat.FMRI_SELECTION_ROOT)
    ap.add_argument('--old', default=None, help='older OUTPUT_ROOT (default: latest _previous_runs)')
    a = ap.parse_args()
    old = a.old
    if old is None:
        hits = sorted(glob.glob(os.path.join(a.new, '_previous_runs', '*', '07_state', 'selection_state.pkl')))
        old = os.path.dirname(os.path.dirname(hits[-1])) if hits else None
        say('archived states: ' + (', '.join(os.path.basename(os.path.dirname(os.path.dirname(h)))
                                            for h in hits) or 'none'))
    N = load(a.new)
    describe(N, f'NEW {a.new}')
    if old:
        try:
            O = load(old)
            describe(O, f'OLD {old}')
            compare(O, N)
        except Exception as exc:                   # an archived state from older code may not load
            say(f'\nold state {old} could not be loaded: {exc!r}')
    out = os.path.join(pdat.PAPER_DIR, 'Figure_4', 'phylo_diag')
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'fig4_phylo_diag.txt'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    print(f'\n-> {out}/fig4_phylo_diag.txt')


if __name__ == '__main__':
    main()
