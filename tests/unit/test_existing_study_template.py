import os
import json
import pytest
from modalities.anat.studytemplate import existing_template as E


def _tpl(tmp_path, manual=False):
    f = tmp_path / 'sty_template'
    (f / 'derivatives' / 'tmp').mkdir(parents=True)
    (f / 'derivatives' / 'tmp' / 'studyTemplate_T1w.nii.gz').write_bytes(b'x')
    if manual:
        m = f / E.MANUAL_MASK
        m.parent.mkdir(parents=True)
        m.write_bytes(b'x')
    return str(f)


def _olds(tmp_path):
    return [d for d in os.listdir(tmp_path) if d.startswith('sty_template_old_')]


@pytest.mark.parametrize('mode', ['backup', 'delete'])
def test_none_when_missing_or_only_empty_dirs(tmp_path, mode):
    assert E.check(str(tmp_path / 'sty_template'), mode) == 'none'
    (tmp_path / 'sty_template' / 'derivatives' / 'acpc').mkdir(parents=True)    # skeleton only
    assert E.check(str(tmp_path / 'sty_template'), mode) == 'none'
    assert os.path.isdir(tmp_path / 'sty_template') and _olds(tmp_path) == []


def test_default_is_backup(tmp_path):
    f = _tpl(tmp_path, manual=True)
    assert E.check(f) == 'backup'
    assert os.listdir(f) == ['derivatives']                      # only the manual mask carried over
    old = _olds(tmp_path)
    assert len(old) == 1 and os.path.isfile(os.path.join(tmp_path, old[0], E.MANUAL_MASK))


def test_delete_no_question(tmp_path, monkeypatch):
    monkeypatch.setattr('builtins.input', lambda *a: 1 / 0)    # never asks
    f = _tpl(tmp_path)
    assert E.check(f, 'delete') == 'delete'
    assert not os.path.exists(f) and _olds(tmp_path) == []


def test_delete_keeps_only_the_manual_mask(tmp_path):
    f = _tpl(tmp_path, manual=True)
    assert E.check(f, 'delete') == 'delete'
    kept = [os.path.relpath(os.path.join(r, x), f) for r, _, fs in os.walk(f) for x in fs]
    assert sorted(kept) == sorted([E.MANUAL_MASK, E.MANUAL_MASK.replace('.nii.gz', '.json')])
    assert _olds(tmp_path) == [] and not os.path.exists(f + '_manualmask_tmp')


def test_backup_carries_the_final_mask_over(tmp_path):
    f = _tpl(tmp_path, manual=True)
    E.check(f)
    assert open(os.path.join(f, E.MANUAL_MASK), 'rb').read() == b'x'
    assert not os.path.exists(os.path.join(f, 'derivatives', 'tmp', 'studyTemplate_T1w.nii.gz'))   # the rest moved
    src = json.load(open(os.path.join(f, E.MANUAL_MASK.replace('.nii.gz', '.json'))))['Sources']
    assert '_old_' in src and os.path.isfile(src)


def _tmp_mask(f, content=b'm', description=None):
    p = os.path.join(f, E.TMP_MASK)
    open(p, 'wb').write(content)
    if description:
        json.dump({'Description': description}, open(p.replace('.nii.gz', '.json'), 'w'))


def test_tmp_mask_carried_over_with_template_skullstrip_manual(tmp_path):
    """Zhu: template_skullstrip='Manual', hand-drawn mask in derivatives/tmp/studyTemplate_mask.nii.gz"""
    f = _tpl(tmp_path)
    _tmp_mask(f)
    E.check(f, 'backup', template_skullstrip='Manual')
    assert open(os.path.join(f, E.MANUAL_MASK), 'rb').read() == b'm'


def test_tmp_mask_carried_over_when_its_sidecar_says_manual(tmp_path):
    f = _tpl(tmp_path)
    _tmp_mask(f, description='Brain mask (manual drawing with ITK).')
    E.check(f, 'backup', template_skullstrip='synthstrip')
    assert os.path.isfile(os.path.join(f, E.MANUAL_MASK))


def test_automatic_tmp_mask_not_carried_over(tmp_path):
    f = _tpl(tmp_path)
    _tmp_mask(f, description='Skull stripping.')
    E.check(f, 'backup', template_skullstrip='NoSkullStrip')
    assert not os.path.exists(f)


def test_priority_final_mask_then_desc_manual_then_tmp(tmp_path):
    f = _tpl(tmp_path, manual=True)
    _tmp_mask(f, b'tmp')
    open(os.path.join(f, E.TMP_MANUAL), 'wb').write(b'desc')
    assert E.manual_mask_source(f, 'Manual') == os.path.join(f, E.MANUAL_MASK)
    os.remove(os.path.join(f, E.MANUAL_MASK))
    assert E.manual_mask_source(f, 'Manual') == os.path.join(f, E.TMP_MANUAL)
    os.remove(os.path.join(f, E.TMP_MANUAL))
    assert E.manual_mask_source(f, 'Manual') == os.path.join(f, E.TMP_MASK)
    assert E.manual_mask_source(f, '') is None


@pytest.mark.parametrize('mode', ['BACKUP', ' backup ', None, ''])
def test_mode_normalised(tmp_path, mode):
    assert E.check(_tpl(tmp_path), mode) == 'backup'


@pytest.mark.parametrize('mode', ['keep', 'ask', 'force_delete', 'yes'])
def test_invalid_mode_touches_nothing(tmp_path, mode):
    f = _tpl(tmp_path)
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(f, mode)
    assert os.path.isdir(f) and _olds(tmp_path) == []


def test_invalid_mode_raises_even_without_template(tmp_path):
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(str(tmp_path / 'sty_template'), 'keep')
