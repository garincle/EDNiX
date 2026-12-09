"""Supp. Fig. 7 (head-motion censoring scaled to brain size): numbers and drawing on synthetic motion files.

The drawing is checked with the matplotlib of the environment; with matplotlib < 3.10 (lock of venvEDNiX,
3.9.2) boxplot has no orientation= argument, which made the figure fail on 2026-12-02 (stats only, no PNG).
"""
import os

import numpy as np

from Paper.analysis import paper_stats as pst
from Paper.analysis.library import fd_censoring_figure as fdf


def _motion_file(root, sub, n=300, sd=0.02, seed=0):
    d = os.path.join(root, f'sub-{sub}', 'ses-1', 'func', 'raw', 'matrices')
    os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(seed)
    mp = np.cumsum(rng.normal(0, sd, (n, 6)), axis=0)          # 3 rotations (deg) + 3 translations (mm)
    path = os.path.join(d, f'sub-{sub}_ses-1_task-rest_run-1_space-func_desc-motion_correction.1D')
    np.savetxt(path, mp)
    return path


def test_supp7_is_fd_and_draws_png(tmp_path):
    assert "supp7" in pst.SECTIONS and pst.FOLDER["supp7"] == "Supp_Fig_07"
    # 2026-12-07: head-motion censoring right after the functional QC; Supp. 8 (FreeSurfer) is standalone
    assert pst.SECTIONS.index("supp7") == pst.SECTIONS.index("supp6") + 1 and "supp8" not in pst.SECTIONS
    datasets = {}
    for i, (sp, name) in enumerate((('Macaque', 'BIDS_BenHamed'), ('Mouse', 'BIDS_Grandjean_Mouse'),
                                    ('Human', 'BIDS_Castrillon'))):
        bids = str(tmp_path / sp / name)
        for s in range(3):
            _motion_file(bids, f'{s:02d}', sd=0.01 * (i + 1), seed=10 * i + s)
        datasets[sp] = [bids]
    df, fd_pct = fdf.fd_stats(datasets, tr_of={d[0]: 2.0 for d in datasets.values()})
    assert len(df) == 9 and set(fd_pct) == {(sp, os.path.basename(d[0])) for sp, d in datasets.items()}
    assert (df['censored_pct_strict'] >= df['censored_pct_loose']).all()
    out = fdf.plot_supp7(df, fd_pct, str(tmp_path / 'Supp_Fig_07' / 'Supp_Fig_07'))
    assert [os.path.splitext(p)[1] for p in out] == ['.pdf', '.png']
    assert all(os.path.getsize(p) > 0 for p in out)
