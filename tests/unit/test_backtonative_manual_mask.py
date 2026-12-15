"""backtonative.apply: with a manual backtonative mask, {ID}_space-acpc_mask.nii.gz
must be written (step 9 / QC read it) and equal the manual mask."""
import json
import os

import nibabel as nib
import numpy as np
import pytest

from Tools import run_cmd
from modalities.anat.loop3 import backtonative as B

ID = 'sub-01_ses-1'


def _nii(path, data):
    nib.Nifti1Image(data.astype(np.float32), np.eye(4)).to_filename(str(path))
    return str(path)


@pytest.fixture
def subject(tmp_path, monkeypatch):
    vol, msk, lab = (tmp_path / d for d in ('volumes', 'masks', 'labels'))
    for d in (vol, msk, lab):
        d.mkdir()
    img = np.ones((6, 6, 6))
    _nii(vol / f'{ID}_space-acpc_desc-SS-step2_T1w.nii.gz', img)
    _nii(vol / f'{ID}_space-acpc_desc-template_T1w.nii.gz', img)
    manual = np.zeros((6, 6, 6))
    manual[1:5, 1:5, 1:5] = 1
    _nii(msk / f'{ID}_backtonative_mask.nii.gz', manual)

    calls = {'skullstrip': 0}
    monkeypatch.setattr(run_cmd, 'msg', lambda *a, **k: None)
    monkeypatch.setattr(B.norm2template, 'apply', lambda *a, **k: None)
    monkeypatch.setattr(B.QC_plot, 'mosaic', lambda *a, **k: None)

    def fake_ss(imgtemplate, mask_path, ss_path, *a, **k):
        calls['skullstrip'] += 1
        open(ss_path, 'wb').write(b'ss')
    monkeypatch.setattr(B, '_apply_final_skull_strip', fake_ss)

    info = [['studyTemplate', str(tmp_path / 'none_T1w.nii.gz'),
             str(tmp_path / 'none_mask.nii.gz'), str(tmp_path / 'none_'),
             str(vol), str(msk), str(lab), [], [], [], []]]
    run = lambda: B.apply(ID, str(vol), str(msk), str(lab), str(tmp_path), info,
                          ['T1w'], 'space-acpc_desc-SS-step2', 1, [[]], '', 'T1w',
                          str(tmp_path / 'diary.txt'), '', '')
    return run, msk, calls


def _acpc(msk):
    return msk / f'{ID}_space-acpc_mask.nii.gz'


def _same(a, b):
    return np.array_equal(nib.load(str(a)).get_fdata(), nib.load(str(b)).get_fdata())


def test_manual_mask_writes_acpc_mask(subject):
    run, msk, calls = subject
    run()
    acpc = _acpc(msk)
    assert acpc.is_file()
    assert _same(acpc, msk / f'{ID}_backtonative_mask.nii.gz')
    side = json.load(open(str(acpc).replace('.nii.gz', '.json')))
    assert side['Sources'] == [str(msk / f'{ID}_backtonative_mask.nii.gz')]
    assert calls['skullstrip'] == 1


def test_stale_automatic_mask_is_replaced_even_if_newer(subject):
    """an old automatic acpc mask newer than the manual one (cp -p restore) must not survive"""
    run, msk, _ = subject
    acpc = _nii(_acpc(msk), np.ones((6, 6, 6)))
    os.utime(msk / f'{ID}_backtonative_mask.nii.gz', (1, 1))
    run()
    assert _same(acpc, msk / f'{ID}_backtonative_mask.nii.gz')


def test_acpc_mask_written_when_ss_up_to_date(subject):
    """SS image already newer than the manual mask: no regeneration, acpc mask still written"""
    run, msk, calls = subject
    run()
    os.remove(_acpc(msk))
    run()
    assert calls['skullstrip'] == 1
    assert _acpc(msk).is_file()


def test_identical_acpc_mask_left_untouched(subject):
    run, msk, _ = subject
    run()
    acpc = _acpc(msk)
    os.utime(acpc, (5, 5))
    run()
    assert os.path.getmtime(acpc) == 5
