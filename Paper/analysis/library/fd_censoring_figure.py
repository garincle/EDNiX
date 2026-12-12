"""
Supplementary Figure 7 -- head-motion censoring scaled to the brain of each species.

  a  framewise displacement (FD, Power et al. 2012) of every volume in % of the brain radius r of the
     species (rotations converted to mm at r = 50 mm (M / M_human)^(1/3)); one box per dataset
     (IQR, whiskers 5-95 %); dashed lines: the three EDNiX levels, strict / medium / loose
     = 0.4 / 0.6 / 1 % of r (human 0.2 / 0.3 / 0.5 mm).
  b  volumes censored per dataset at each level (the volume after each displacement above the
     threshold, as EDNiX step 1 with its default fd_censor_prev=False); x: runs left out at the loose level (> 50 % censored, or < 5 min left from a run of
     at least 5 min).
  c  FD threshold (mm) of each level against the brain radius r (log-log): same relative
     displacement in every species; vertical lines: species of the paper.

Per run, the FD written by EDNiX step 1 (<root>_space-func_desc-fd.1D/.json) is used when present,
otherwise it is recomputed from <root>_space-func_desc-motion_correction.1D (same formula).
fd_stats gives the numbers (paper_stats.supp7), plot_supp7 draws them (paper_figures.supp7).
"""
import glob
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from Paper.analysis import paper_style as ps
from modalities.fMRI import fd_censor

opj = os.path.join
LEVEL_COLORS = {'strict': '#1B7837', 'medium': '#E6AB02', 'loose': '#B2182B'}


def _run_fd(motion_1d, species):
    """(fd without the first 0, r, TR or None) of one run, from the files of step 1."""
    root = os.path.basename(motion_1d).replace('_space-func_desc-motion_correction.1D', '')
    prep = opj(os.path.dirname(os.path.dirname(motion_1d)), 'preprocessing')
    fd, info = fd_censor.read_fd_files(opj(prep, root + '_space-func_desc-fd.1D'),
                                       opj(prep, root + '_space-func_desc-fd.json'))
    vol, _ = fd_censor.resolve_brain_volume(species)
    r = fd_censor.fd_radius_mm(vol)
    if fd is not None and info.get('fd_definition', '').startswith('Power'):
        return np.asarray(fd[1:], float), float(info.get('fd_radius_mm', r)), info.get('tr_s')
    mp = np.atleast_2d(np.loadtxt(motion_1d))
    if mp.shape[1] != 6 or mp.shape[0] < 3:
        return None, r, None
    return fd_censor.framewise_displacement(mp, r), r, None


def _censored(fd, thr, censor_prev=fd_censor.FD_CENSOR_PREV_DEFAULT):
    """(volumes censored, volumes) with the rule of EDNiX step 1 (fd_censor.censor_vector)."""
    keep = fd_censor.censor_vector(fd, thr, censor_prev)
    return int((keep == 0).sum()), keep.size


def fd_stats(datasets, tr_of=None):
    """
    One row per run: species, bids_dir, run, r_mm, FD median / p95 (% of r), censored % and excluded
    (loose rule) at each level. datasets: {species: [bids_dir, ...]} (paper_data.FUNC_DATASETS).
    tr_of: optional {bids_dir: TR in s} used when the FD json of a run has no TR.
    """
    rows, fd_pct = [], {}
    for species, dirs in datasets.items():
        for bids in dirs:
            files = sorted(glob.glob(opj(bids, '**', 'raw', 'matrices',
                                         '*_space-func_desc-motion_correction.1D'), recursive=True))
            for f in files:
                fd, r, tr = _run_fd(f, species)
                if fd is None or fd.size < 2:
                    continue
                tr = tr or (tr_of or {}).get(bids)
                row = dict(species=species, bids_dir=os.path.basename(bids.rstrip('/')),
                           run=os.path.basename(f).replace('_space-func_desc-motion_correction.1D', ''),
                           r_mm=r, n_volumes=fd.size + 1,
                           fd_median_pct_r=100 * float(np.median(fd)) / r,
                           fd_p95_pct_r=100 * float(np.percentile(fd, 95)) / r)
                for lv, h in fd_censor.FD_LEVELS_HUMAN_MM.items():
                    n_c, n_v = _censored(fd, h * r / fd_censor.R_HUMAN_MM)
                    row[f'censored_pct_{lv}'] = 100.0 * n_c / n_v
                    row[f'excluded_{lv}'] = fd_censor.run_exclusion(dict(n_volumes=n_v, n_censored=n_c), tr)[0]
                rows.append(row)
                fd_pct.setdefault((species, row['bids_dir']), []).append(100 * fd / r)
    return pd.DataFrame(rows), fd_pct


def summary(df):
    """One row per dataset: runs, median FD (% r), mean % censored and runs excluded at each level."""
    agg = dict(runs=('run', 'size'), r_mm=('r_mm', 'first'), fd_median_pct_r=('fd_median_pct_r', 'median'))
    for lv in fd_censor.FD_LEVELS_HUMAN_MM:
        agg[f'censored_pct_{lv}'] = (f'censored_pct_{lv}', 'mean')
        agg[f'excluded_runs_{lv}'] = (f'excluded_{lv}', 'sum')
    return df.groupby(['species', 'bids_dir'], sort=False).agg(**agg).reset_index()


def _order(keys):
    rank = {(sp, b): i for i, (sp, b, _) in enumerate(ps.DATASETS)}
    return sorted(keys, key=lambda k: (ps.PHYLO_ORDER.index(k[0]) if k[0] in ps.PHYLO_ORDER else 99,
                                       rank.get(k, 99)))


def _horizontal():
    """Horizontal boxes: orientation= exists from matplotlib 3.10, vert=False before (venvEDNiX lock:
    3.9.2, where orientation= raised a TypeError and Supp. Fig. 16 was not drawn)."""
    major, minor = (int(x) for x in matplotlib.__version__.split('.')[:2])
    return {'orientation': 'horizontal'} if (major, minor) >= (3, 10) else {'vert': False}


def plot_supp7(df, fd_pct, out_path):
    plt.rcParams.update(ps.PAPER_RC)
    keys = _order(list(fd_pct))
    labels = [f'{sp} {ps.dataset_short(b, sp)}' for sp, b in keys]
    y = np.arange(len(keys))[::-1]
    summ = summary(df).set_index(['species', 'bids_dir'])
    fig = plt.figure(figsize=(ps.WIDTH_2COL, 95 * ps.MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.5, 1], hspace=1.0, wspace=0.35)

    ax = fig.add_subplot(gs[:, 0])
    bp = ax.boxplot([np.concatenate(fd_pct[k]) for k in keys], positions=y, **_horizontal(),
                    widths=0.6, whis=(5, 95), showfliers=False, patch_artist=True,
                    medianprops=dict(color='k', lw=0.8), boxprops=dict(lw=0.5),
                    whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
    for patch, (sp, _) in zip(bp['boxes'], keys):
        patch.set_facecolor(ps.species_color(sp))
        patch.set_alpha(0.8)
    for lv, h in fd_censor.FD_LEVELS_HUMAN_MM.items():
        ax.axvline(100 * h / fd_censor.R_HUMAN_MM, color=LEVEL_COLORS[lv], ls='--', lw=0.7,
                   label=f'{lv} ({100 * h / fd_censor.R_HUMAN_MM:.1f} % of r)')
    ax.set_xscale('log')
    ax.set_xticks([0.1, 0.2, 0.5, 1, 2])
    ax.set_xticklabels(['0.1', '0.2', '0.5', '1', '2'])
    ax.minorticks_off()
    ax.set_yticks(y)
    ax.set_yticklabels([f'{l} (r = {summ.loc[k, "r_mm"]:.1f} mm, n = {int(summ.loc[k, "runs"])})'
                        for l, k in zip(labels, keys)])
    ax.set_xlabel('Framewise displacement (% of brain radius)')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3)
    ps.panel_label(ax, 'a', x=-0.55, y=1.08)

    ax = fig.add_subplot(gs[0, 1])
    w = 0.27
    for j, lv in enumerate(fd_censor.FD_LEVELS_HUMAN_MM):
        ax.barh(y + (1 - j) * w, [summ.loc[k, f'censored_pct_{lv}'] for k in keys], height=w,
                color=LEVEL_COLORS[lv], label=lv)
    for yy, k in zip(y, keys):
        n_ex = int(summ.loc[k, 'excluded_runs_loose'])
        if n_ex:
            ax.text(101, yy - w, f'{n_ex} excl.', va='center', fontsize=5, color=LEVEL_COLORS['loose'])
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0, 100)
    ax.set_xlabel('Volumes censored (%)')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3)
    ps.panel_label(ax, 'b', x=-0.45, y=1.15)

    ax = fig.add_subplot(gs[1, 1])
    rr = np.logspace(np.log10(2.5), np.log10(60), 50)
    for lv, h in fd_censor.FD_LEVELS_HUMAN_MM.items():
        ax.plot(rr, h * rr / fd_censor.R_HUMAN_MM, color=LEVEL_COLORS[lv], lw=1.0, label=lv)
    groups = []                                   # species with r within 5 % share one line and one label
    for sp in dict.fromkeys(k[0] for k in keys):
        rs = fd_censor.fd_radius_mm(fd_censor.resolve_brain_volume(sp)[0])
        for g in groups:
            if abs(np.log(rs / g[0])) < 0.05:
                g[1].append(sp)
                break
        else:
            groups.append([rs, [sp]])
    for rs, sps in groups:
        col = ps.species_color(sps[0]) if len(sps) == 1 else '0.3'
        ax.axvline(rs, color=col, lw=0.5, alpha=0.8)
        ax.text(rs, 1.02, ' / '.join(sps), transform=ax.get_xaxis_transform(), rotation=90, va='bottom',
                ha='center', fontsize=5, color=col)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xticks([3, 5, 10, 20, 50])
    ax.set_xticklabels(['3', '5', '10', '20', '50'])
    ax.set_yticks([0.01, 0.03, 0.1, 0.3])
    ax.set_yticklabels(['0.01', '0.03', '0.1', '0.3'])
    ax.minorticks_off()
    ax.set_xlabel('Brain radius r (mm)')
    ax.set_ylabel('FD threshold (mm)')
    ax.legend(loc='lower right')
    ps.panel_label(ax, 'c', x=-0.45, y=1.25)
    return ps.save(fig, out_path)
