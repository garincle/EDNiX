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


def test_none_when_missing_or_only_empty_dirs(tmp_path, monkeypatch):
    monkeypatch.delenv(E.ENV, raising=False)
    assert E.check(str(tmp_path / 'sty_template'), interactive=False) == 'none'
    (tmp_path / 'sty_template' / 'derivatives' / 'acpc').mkdir(parents=True)    # skeleton only
    assert E.check(str(tmp_path / 'sty_template'), interactive=False) == 'none'


def test_non_interactive_stops_and_touches_nothing(tmp_path, monkeypatch):
    monkeypatch.delenv(E.ENV, raising=False)
    f = _tpl(tmp_path)
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(f, interactive=False)
    assert os.path.isfile(os.path.join(f, 'derivatives', 'tmp', 'studyTemplate_T1w.nii.gz'))


@pytest.mark.parametrize('val', ['backup', 'force_delete', 'keep'])
def test_env(tmp_path, monkeypatch, val):
    monkeypatch.setenv(E.ENV, val)
    f = _tpl(tmp_path)
    assert E.check(f, interactive=False) == val
    olds = [d for d in os.listdir(tmp_path) if d.startswith('sty_template_old_')]
    assert os.path.isdir(f) == (val == 'keep')
    assert len(olds) == (1 if val == 'backup' else 0)


def test_env_invalid(tmp_path, monkeypatch):
    monkeypatch.setenv(E.ENV, 'yes')
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(_tpl(tmp_path), interactive=False)


def test_interactive(tmp_path, monkeypatch):
    monkeypatch.delenv(E.ENV, raising=False)
    f = _tpl(tmp_path, manual=True)
    answers = iter(['x', 'd', 'no', 'b'])                 # invalid, delete not confirmed, then backup
    assert E.check(f, interactive=True, ask=lambda q: next(answers)) == 'backup'
    old = [d for d in os.listdir(tmp_path) if d.startswith('sty_template_old_')][0]
    assert os.path.isfile(os.path.join(tmp_path, old, E.MANUAL_MASK)) and not os.path.exists(f)
    f = _tpl(tmp_path)
    answers = iter(['d', 'sty_template'])
    assert E.check(f, interactive=True, ask=lambda q: next(answers)) == 'delete' and not os.path.exists(f)
    f = _tpl(tmp_path)
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(f, interactive=True, ask=lambda q: 'q')
    assert os.path.isdir(f)


@pytest.mark.parametrize('val', ['backup', 'keep'])
def test_param(tmp_path, monkeypatch, val):
    monkeypatch.setenv(E.ENV, 'delete')                     # the launcher parameter wins over the environment
    f = _tpl(tmp_path)
    assert E.check(f, val, interactive=False) == val
    assert os.path.isdir(f) == (val == 'keep')


def test_param_invalid(tmp_path):
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(_tpl(tmp_path), 'yes', interactive=False)


def test_param_delete_needs_confirmation(tmp_path):
    f = _tpl(tmp_path)
    with pytest.raises(E.ExistingStudyTemplate):           # no terminal -> stop, nothing touched
        E.check(f, 'delete', interactive=False)
    assert os.path.isdir(f)
    with pytest.raises(E.ExistingStudyTemplate):           # terminal, wrong name -> stop, nothing touched
        E.check(f, 'delete', interactive=True, ask=lambda q: 'yes')
    assert os.path.isdir(f)
    assert E.check(f, 'delete', interactive=True, ask=lambda q: 'sty_template') == 'delete'
    assert not os.path.exists(f)


def test_param_force_delete_no_question(tmp_path):
    f = _tpl(tmp_path)
    assert E.check(f, 'force_delete', interactive=False, ask=lambda q: 1 / 0) == 'force_delete'
    assert not os.path.exists(f)


def test_env_delete_without_terminal_stops(tmp_path, monkeypatch):
    monkeypatch.setenv(E.ENV, 'delete')
    f = _tpl(tmp_path)
    with pytest.raises(E.ExistingStudyTemplate):
        E.check(f, interactive=False)
    assert os.path.isdir(f)
