"""skullstrip/manualmask.do: never go on with the whole-field-of-view starting mask when nothing could be drawn."""
import os
import pytest
from Tools import run_cmd
from modalities.anat.skullstrip import manualmask as M


@pytest.fixture
def fake_cmds(monkeypatch):
    """3dcalc writes the output; the editor 'fails' (no display) unless told otherwise"""
    state = {'viewer': 'WARNING: Command failed with return code: 1'}

    def do(cmd, diary):
        if '3dcalc' in cmd:
            open(cmd.split('-prefix ')[1].split()[0], 'wb').write(b'fov')
        return ''
    monkeypatch.setattr(run_cmd, 'do', do)
    monkeypatch.setattr(run_cmd, 'wait', lambda cmd, diary: state['viewer'])
    monkeypatch.setattr(run_cmd, 'msg', lambda *a, **k: None)
    monkeypatch.setattr(run_cmd, 'error', lambda m, d: m)
    return state


def _paths(tmp_path):
    img = tmp_path / 'img.nii.gz'
    img.write_bytes(b'i')
    return str(img), str(tmp_path / 'studyTemplate_mask.nii.gz')


@pytest.mark.parametrize('tool', ['ITK', 'itksnap', 'unknown'])
def test_raises_instead_of_whole_fov_mask(tmp_path, fake_cmds, tool):
    img, out = _paths(tmp_path)
    with pytest.raises(RuntimeError, match='whole field of view'):
        M.do(img, out, '', tool, '', '', str(tmp_path / 'diary.txt'))
    assert not os.path.exists(out)


def test_saved_manual_mask_is_used_without_editor(tmp_path, fake_cmds):
    img, out = _paths(tmp_path)
    open(out.replace('.nii.gz', '_desc-manual.nii.gz'), 'wb').write(b'drawn')
    M.do(img, out, '', 'ITK', '', '', str(tmp_path / 'diary.txt'))
    assert open(out, 'rb').read() == b'drawn'


def test_existing_automatic_mask_kept_when_no_editor(tmp_path, fake_cmds):
    """check_visualy_final_mask=True on an automatic mask, run without a display"""
    img, out = _paths(tmp_path)
    open(out, 'wb').write(b'auto')
    M.do(img, out, '', 'ITK', '', '', str(tmp_path / 'diary.txt'))
    assert open(out, 'rb').read() == b'auto' and not os.path.exists(out.replace('.nii.gz', '.json'))


def test_itk_value_opens_itksnap(tmp_path, fake_cmds):
    fake_cmds['viewer'] = 'INFO: Command completed successfully.'
    img, out = _paths(tmp_path)
    M.do(img, out, '', 'ITK', '', '', str(tmp_path / 'diary.txt'))
    assert os.path.isfile(out) and os.path.isfile(out.replace('.nii.gz', '.json'))
