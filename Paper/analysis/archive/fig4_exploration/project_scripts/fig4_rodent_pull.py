"""fig4_rodent_pull.py -- do the Fig. 4 profiles of every dataset drift towards the rodent (Mouse, Rat) profiles,
and does the run selection cause it?

Same run profiles as Fig. 4 (selection_validation.run_vectors on the saved selection: common regions, P80/P20
channels standardised per run, RMS 'scale' normalisation). For ALL runs and for the SELECTED runs:
  A. amplitude of the RAW profile (r units, before standardisation) per dataset: SD across regions of P80 and P20,
     and the mean P80-P20 width (median over runs) -- are rodent maps really 'less marked'?
  B. dataset x dataset r of the group profiles; per non-rodent dataset: mean r with the two rodents vs mean r with
     the other non-rodent species; change all -> selected (a pull towards the rodents = positive change of the gap)
  C. homogenisation: mean between-species r, PC1 share of the dataset profiles
  D. common profile (median of species medians, as Fig. 4a): r with the rodent mean, with the primate mean, and
     r between the common profile with and without the rodents
  E. selection towards the target: mean r of each dataset's runs with its LOSO target, all vs selected

    python fig4_rodent_pull.py                 # current selection (paper_data.FMRI_SELECTION_ROOT)
    python fig4_rodent_pull.py --root <OUTPUT_ROOT>
Output: printed + <PAPER_DIR>/Figure_4/rodent_pull/fig4_rodent_pull.txt (+ .xlsx)
"""
import argparse
import os
import sys

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from Paper.analysis import paper_data as pdat  # noqa: E402
from Paper.analysis import paper_stats as pst  # noqa: E402
from Paper.analysis import fig4_species_structure as ss  # noqa: E402
from Paper.analysis.fmri_fingerprints import selection_validation as sv  # noqa: E402
from Statistics.Group_fMRI.run_selection import consensus as cons  # noqa: E402

RODENTS = ('Mouse', 'Rat')
PRIMATES = ('Human', 'Macaque', 'Marmoset', 'Mouselemur')
L = []


def say(s=''):
    print(s, flush=True)
    L.append(s)


def raw_amplitude(c, labels):
    """per run: SD across regions of the raw P80 and P20 channels, mean P80 - P20 (r units)"""
    vcol = c['cfg']['VALUE_COL']
    common = list(c['common'])
    hi = [i for i, n in enumerate(common) if cons._channel_block(n) == 0]
    lo = [i for i, n in enumerate(common) if cons._channel_block(n) == 1]
    base_hi = [common[i].rpartition('|')[0] for i in hi]
    base_lo = [common[i].rpartition('|')[0] for i in lo]
    pair = [(i, lo[base_lo.index(b)]) for i, b in zip(hi, base_hi) if b in base_lo]
    rows = []
    for lab in labels:
        kept = set(c['selected_units'].get(lab, {}))
        for key, prof in c['profiles_by_label'][lab].items():
            col = vcol + '_raw' if vcol + '_raw' in prof.columns else vcol
            v = cons._ordered_common_values(prof, common, col)
            if not np.isfinite(v).any():
                continue
            rows.append(dict(dataset=lab, selected=key in kept, raw_col=col,
                             sd_P80=np.nanstd(v[hi]), sd_P20=np.nanstd(v[lo]),
                             width=np.nanmean([v[a] - v[b] for a, b in pair]),
                             mean_P80=np.nanmean(v[hi])))
    return pd.DataFrame(rows)


def groups(vecs, ds, sel, which):
    idx = {d: np.flatnonzero((ds == d) & (sel if which == 'sel' else True)) for d in np.unique(ds)}
    return ss.group_profiles(vecs, ds, {d: i for d, i in idx.items() if len(i)})


def block(g, sp, labels, tag):
    D = list(g)
    R = np.array([[sv._corr(g[a], g[b]) for b in D] for a in D])
    rod = [k for k, d in enumerate(D) if sp[d] in RODENTS]
    out = {}
    for k, d in enumerate(D):
        if sp[d] in RODENTS:
            continue
        oth = [j for j, e in enumerate(D) if sp[e] not in RODENTS and sp[e] != sp[d]]
        out[labels[d]] = (np.nanmean(R[k, rod]), np.nanmean(R[k, oth]))
    between = [R[i, j] for i in range(len(D)) for j in range(i + 1, len(D)) if sp[D[i]] != sp[D[j]]]
    M = np.vstack([g[d] for d in D])
    M = M[:, np.all(np.isfinite(M), axis=0)]
    s = np.linalg.svd(M - M.mean(0), compute_uv=False) ** 2
    spm = {s_: np.nanmedian([g[d] for d in D if sp[d] == s_], axis=0) for s_ in set(sp[D])}
    common = sv._z(np.nanmedian(list(spm.values()), axis=0))
    common_nr = sv._z(np.nanmedian([v for s_, v in spm.items() if s_ not in RODENTS], axis=0))
    rod_m = np.nanmean([spm[s_] for s_ in spm if s_ in RODENTS], axis=0)
    pri_m = np.nanmean([spm[s_] for s_ in spm if s_ in PRIMATES], axis=0)
    say(f'\n--- {tag}')
    say(f'{"dataset":22s}{"r rodents":>11s}{"r others":>10s}{"gap":>8s}')
    for lab, (a, b) in out.items():
        say(f'{lab:22s}{a:11.3f}{b:10.3f}{a - b:+8.3f}')
    say(f'mean between-species r = {np.nanmean(between):.3f}; PC1 share of dataset profiles = {s[0] / s.sum():.3f}')
    say(f'common profile: r with rodent mean = {sv._corr(common, rod_m):.3f}, with primate mean = '
        f'{sv._corr(common, pri_m):.3f}; r(common, common without rodents) = {sv._corr(common, common_nr):.3f}')
    return out, np.nanmean(between), s[0] / s.sum()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default=None)
    a = ap.parse_args()
    c = pst.Inputs(fmri_root=a.root).fmri()
    vecs, ds, sel, sp, labels = sv.run_vectors(c)
    say(f'selection root: {a.root or pdat.FMRI_SELECTION_ROOT}; {len(labels)} datasets, {vecs.shape[1]} values, '
        f'normalisation {c["cfg"]["ZSCORE"]}, profile {c["cfg"].get("PROFILE_METHOD")}')

    amp = raw_amplitude(c, labels)
    say(f'\nA. raw profile amplitude (median over runs, column {amp.raw_col.iloc[0]})')
    t = (amp.groupby(['dataset', 'selected'])[['sd_P80', 'sd_P20', 'width', 'mean_P80']].median().unstack('selected'))
    say(t.round(3).to_string())

    say('\nB-D. group profiles')
    o_all, b_all, pc_all = block(groups(vecs, ds, sel, 'all'), sp, labels, 'ALL runs')
    o_sel, b_sel, pc_sel = block(groups(vecs, ds, sel, 'sel'), sp, labels, 'SELECTED runs')
    say('\nchange all -> selected (positive = closer to the rodents relative to the other species)')
    for lab in o_sel:
        if lab in o_all:
            say(f'  {lab:22s}{(o_sel[lab][0] - o_sel[lab][1]) - (o_all[lab][0] - o_all[lab][1]):+8.3f}')
    say(f'  between-species r {b_all:.3f} -> {b_sel:.3f}; PC1 share {pc_all:.3f} -> {pc_sel:.3f}')

    say('\nE. mean r of the runs with their LOSO target (all runs vs selected)')
    tg = sv._loso_targets(vecs, ds, sp)
    for d, lab in enumerate(labels):
        r = np.array([sv._corr(vecs[k], tg[d]) for k in np.flatnonzero(ds == d)])
        s_ = sel[ds == d]
        say(f'  {lab:22s} all {np.nanmean(r):.3f}   selected {np.nanmean(r[s_]) if s_.any() else np.nan:.3f}')

    out = os.path.join(pdat.PAPER_DIR, 'Figure_4', 'rodent_pull')
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'fig4_rodent_pull.txt'), 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    amp.to_excel(os.path.join(out, 'fig4_rodent_pull_amplitude.xlsx'), index=False)
    print(f'-> {out}')


if __name__ == '__main__':
    main()
