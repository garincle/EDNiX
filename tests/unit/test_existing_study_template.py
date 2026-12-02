import os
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
    assert not os.path.exists(f)
    old = _olds(tmp_path)
    assert len(old) == 1 and os.path.isfile(os.path.join(tmp_path, old[0], E.MANUAL_MASK))


def test_delete_no_question(tmp_path, monkeypatch):
    monkeypatch.setattr('builtins.input', lambda *a: 1 / 0)    # never asks
    f = _tpl(tmp_path, manual=True)
    assert E.check(f, 'delete') == 'delete'
    assert not os.path.exists(f) and _olds(tmp_path) == []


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
