"""
Steps 10 (matrices) and 11 (seed maps) after the 2026-12-24 speed-up give the same outputs as before.

The reference versions (tests/unit/_ref_step10_11/, verbatim copies of master 48801dc) and the current ones
are run on the same synthetic subject; every CSV must be identical and every NIfTI equal. AFNI 3dcalc is
emulated in numpy (same emulator for both versions); `ants` is replaced by a nibabel stub when antspyx is not
installed (same stub for both).
"""
import importlib.util
import os
import re
import shlex
import sys
import types
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

REF = Path(__file__).resolve().parent / '_ref_step10_11'


# ---------------------------------------------------------------------------------------------- ants stub
def _ants_stub():
    mod = types.ModuleType('ants')

    class _Img:
        def __init__(self, arr, affine):
            self._arr, self._affine = arr, affine
            self.spacing, self.origin, self.direction = affine, None, None

        def numpy(self):
            return self._arr

    mod.image_read = lambda p: _Img(np.asarray(nib.load(p).dataobj), nib.load(p).affine)
    mod.from_numpy = lambda arr, spacing=None, origin=None, direction=None: _Img(arr, spacing)
    mod.image_write = lambda img, p: nib.save(nib.Nifti1Image(np.asarray(img.numpy(), np.float32), img._affine), p)
    return mod


try:
    import ants  # noqa: F401
except ImportError:
    sys.modules['ants'] = _ants_stub()

from Tools import run_cmd  # noqa: E402
from modalities.fMRI import roi_erosion  # noqa: E402
from modalities.fMRI import _10_Correl_matrix as new10  # noqa: E402
from modalities.fMRI import _11_Seed_base_many_regionsatlas as new11  # noqa: E402


def _load_ref(name):
    sys.path.insert(0, str(REF))
    try:
        spec = importlib.util.spec_from_file_location(name, REF / f'{name}.py')
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.path.remove(str(REF))


ref_erosion = _load_ref('roi_erosion_ref')
ref10 = _load_ref('correl_matrix_ref')
ref11 = _load_ref('sba_ref')


# ---------------------------------------------------------------------------------------------- 3dcalc
def _calc(cmd, diary):
    tok = shlex.split(cmd)
    assert tok[0] == '3dcalc', cmd
    a = tok[tok.index('-a') + 1]
    path, sub = re.match(r'(.*)\[(\d+)\]$', a).groups()
    data = np.asarray(nib.load(path).dataobj)[..., int(sub)]
    expr = tok[tok.index('-expr') + 1]
    pairs = re.findall(r'\((\d+)\*\(equals\(a,(\d+)\)\)\)', expr)
    if pairs:
        out = np.zeros(data.shape, np.float32)
        for new, old in pairs:
            out[data == int(old)] = int(new)
    else:
        lab = int(re.search(r'\(a-(\d+)\)', expr).group(1))
        out = (data == lab).astype(np.float32)
    nib.save(nib.Nifti1Image(out, nib.load(path).affine), tok[tok.index('-prefix') + 1])
    return ''


@pytest.fixture
def quiet(monkeypatch):
    monkeypatch.setattr(run_cmd, 'do', _calc)
    monkeypatch.setattr(run_cmd, 'msg', lambda *a, **k: None)


# ---------------------------------------------------------------------------------------------- subject
def _subject(root, T=70, n_run=2):
    rng = np.random.default_rng(1)
    aff = np.diag([1.5, 1.5, 1.5, 1.0])
    shape = (22, 24, 18)
    d = {k: root / k for k in ('labels', 'post', 'orig', 'process', 'masks')}
    for p in d.values():
        p.mkdir(parents=True)
    # two-level atlas: level 0 = 6 big blocks, level 1 = 12 thinner pieces (some touch the volume border)
    lev0 = np.zeros(shape, np.int16)
    lev0[0:11, 0:12, 0:9] = 1
    lev0[11:22, 0:12, 0:9] = 2
    lev0[0:11, 12:24, 0:9] = 3
    lev0[11:22, 12:24, 0:9] = 4
    lev0[2:20, 2:22, 9:16] = 5
    lev0[8:14, 8:16, 16:18] = 6
    lev1 = lev0 * 2
    lev1[(lev0 > 0) & (np.indices(shape)[2] % 3 == 0)] -= 1          # label 11 absent (level-6 block has no z % 3 == 0)
    atlas = np.stack([lev0, lev1], axis=-1).astype(np.float32)
    nib.save(nib.Nifti1Image(atlas, aff), d['labels'] / 'sub_seg-TEST_dseg.nii.gz')
    labels = pd.DataFrame({'region': [f'R{i}' for i in range(1, 13)] + ['absent'], 'label': list(range(1, 13)) + [99]})

    brain = (lev0 > 0).astype(np.float32)
    nib.save(nib.Nifti1Image(brain, aff), d['masks'] / 'mask_ref.nii.gz')
    nib.save(nib.Nifti1Image(brain * 100, aff), d['process'] / 'anat_space-acpc-func_T2w.nii.gz')
    RS = []
    for r in range(n_run):
        latent = rng.standard_normal((T, 4))
        data = rng.standard_normal(shape + (T,)).astype(np.float32)
        for k in range(1, 7):
            data[lev0 == k] += (latent[:, k % 4] * (0.5 + 0.2 * k)).astype(np.float32)
        data *= brain[..., None]
        data[..., [3, 17, 18, 40 + r]] = 0.0                    # censored (-cenmode ZERO)
        name = f'sub_ses-1_task-rest_run-{r + 1}_bold.nii.gz'
        nib.save(nib.Nifti1Image(data, aff), d['post'] / (name[:-7] + '_space-acpc-func_desc-fMRI_residual.nii.gz'))
        RS.append(name)
    return d, labels, RS


def _run10(mod, d, labels, RS, out):
    mod.correl_matrix(str(d['post']), RS, len(RS), [['TEST', 'TEST'], [0, 1]], [labels.copy(), labels.copy()],
                      'sub', '1', 2.0, str(d['labels']), str(out), ['correlation', 'partial correlation'],
                      '', 'diary.txt', stats_name='Stats', roi_erosion=0.5)


def _run11(mod, d, labels, RS, out):
    mod.SBA(['func'], None, True, str(d['labels']), str(out), str(d['process']), None, None, None, None, None,
            RS, len(RS), [['TEST', 1]], [labels[labels['label'].isin([2, 9])].copy()], False, False, str(d['masks']),
            'T2w', 'sub', None, None, None, str(d['post']), 3, 90, '', 'diary.txt', 2.5, 2.0, None, None,
            stats_name='Stats', roi_erosion=0.5)


def _compare_trees(a, b, skip_ext=('.png', '.jpg')):
    fa = sorted(p.relative_to(a) for p in a.rglob('*') if p.is_file())
    fb = sorted(p.relative_to(b) for p in b.rglob('*') if p.is_file())
    assert fa == fb, set(fa) ^ set(fb)
    n = 0
    for rel in fa:
        pa, pb = a / rel, b / rel
        if str(rel).endswith('.nii.gz'):
            np.testing.assert_array_equal(np.asarray(nib.load(pa).dataobj), np.asarray(nib.load(pb).dataobj),
                                          err_msg=str(rel))
            n += 1
        elif rel.suffix == '.csv':
            assert pa.read_bytes() == pb.read_bytes(), str(rel)
            n += 1
        elif rel.suffix not in skip_ext and rel.suffix != '.json':
            assert pa.read_bytes() == pb.read_bytes(), str(rel)
    return n


def test_erode_labels_same_as_reference():
    rng = np.random.default_rng(3)
    for trial in range(6):
        shape = (15 + trial, 13, 11)
        atlas = np.zeros(shape, np.float32)
        for lab in range(1, 9):
            c = rng.integers(0, shape)
            r = rng.integers(1, 5, size=3)
            sl = tuple(slice(max(ci - ri, 0), ci + ri + 1) for ci, ri in zip(c, r))   # some touch the border
            atlas[sl] = lab
        atlas[rng.random(shape) < 0.02] = 1001                                         # scattered label
        for frac in (0.5, 0.3, None):
            a, ra = roi_erosion.erode_labels(atlas, roi_erosion=frac)
            b, rb = ref_erosion.erode_labels(atlas, roi_erosion=frac)
            np.testing.assert_array_equal(a, b)
            assert ra == rb


def test_kept_volumes_one_pass(tmp_path):
    data = np.random.default_rng(0).standard_normal((5, 6, 4, 40)).astype(np.float32)
    data[..., [0, 9, 39]] = 0
    p = str(tmp_path / 'r.nii.gz')
    nib.save(nib.Nifti1Image(data, np.eye(4)), p)
    np.testing.assert_array_equal(new10.kept_volumes(p), ref10.kept_volumes(p))
    np.testing.assert_array_equal(new10.kept_volumes(new10.load_in_memory(p)), ref10.kept_volumes(p))


def test_step10_same_outputs(tmp_path, quiet):
    d_old, labels, RS = _subject(tmp_path / 'old')
    d_new, _, _ = _subject(tmp_path / 'new')
    _run10(ref10, d_old, labels, RS, tmp_path / 'old' / 'orig')
    _run10(new10, d_new, labels, RS, tmp_path / 'new' / 'orig')
    n = _compare_trees(tmp_path / 'old' / 'orig', tmp_path / 'new' / 'orig')
    assert n >= 2 * 2 * (2 * 3 + 2)       # runs x atlases x (fits x 3 csv + 2 nii)
    m = pd.read_csv(next((tmp_path / 'new' / 'orig').rglob('*TEST_1_run_0_correlation_matrix.csv')), index_col=0)
    assert m.shape == (11, 11) and np.nanmax(np.abs(m.values)) > 0.1


def test_step11_same_outputs(tmp_path, quiet):
    d_old, labels, RS = _subject(tmp_path / 'old')
    d_new, _, _ = _subject(tmp_path / 'new')
    _run11(ref11, d_old, labels, RS, tmp_path / 'old' / 'orig')
    _run11(new11, d_new, labels, RS, tmp_path / 'new' / 'orig')
    n = _compare_trees(tmp_path / 'old' / 'orig', tmp_path / 'new' / 'orig')
    assert n >= 2 * 2 * 2                 # seeds x runs x (correlations, fish)
