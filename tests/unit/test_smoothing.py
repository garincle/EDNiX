import nibabel as nib
import numpy as np
import pytest

from modalities.fMRI import smoothing


def _img(tmp_path, zooms):
    img = nib.Nifti1Image(np.zeros((4, 4, 4), 'f4'), np.diag(list(zooms) + [1]))
    p = tmp_path / 'grid.nii.gz'
    nib.save(img, str(p))
    return str(p)


@pytest.mark.parametrize('species, zooms, expected', [
    ('Human', (2.3, 2.3, 2.3), 4.0),            # brain term (0.08 x 50 mm)
    ('Human', (3.0, 3.0, 3.6), 4.5),            # voxel term, in-plane
    ('Human', (3.4375, 3.4375, 3.5), 5.15),
    ('Macaque', (1.25, 1.25, 1.375), 1.9),       # 1.875 rounded half up
    ('Macaque', (2.0, 2.0, 2.0), 3.0),
    ('Dog', (1.5, 1.5, 2.4), 2.25),
    ('Marmoset', (0.5, 0.5, 0.5), 0.75),
    ('Rat', (0.4, 0.4, 1.1), 0.6),              # not 0.85 (geometric mean of 3 dims)
    ('Mouse', (0.189, 0.15, 0.4), 0.25),
    ('Mouselemur', (0.312, 0.208, 1.0), 0.4),
])
def test_auto_fwhm_paper_datasets(tmp_path, species, zooms, expected):
    assert smoothing.resolve_fwhm('auto', 'smoothSBA', _img(tmp_path, zooms), species) == pytest.approx(expected)


def test_inplane_voxel_ignores_thick_slices():
    assert smoothing.inplane_voxel_mm((0.4, 1.1, 0.4)) == pytest.approx(0.4)
    assert smoothing.inplane_voxel_mm((0.2, 0.1, 0.5)) == pytest.approx(np.sqrt(0.02))


def test_manual_values_and_off(tmp_path):
    assert smoothing.resolve_fwhm(2, 'smoothSBA', None, 'Macaque') == 2.0
    assert smoothing.resolve_fwhm('1.5', 'blur', None, 'Macaque') == 1.5
    for off in (0, False, None, 'None'):
        assert smoothing.resolve_fwhm(off, 'blur', None, 'Macaque') == 0.0
    with pytest.raises(ValueError):
        smoothing.resolve_fwhm(-1, 'blur', None, 'Macaque')


def test_auto_user_brain_volume_and_unknown_species(tmp_path, capsys):
    img = _img(tmp_path, (1.0, 1.0, 1.0))
    # human-sized brain given by the user: 0.08 x 50 = 4 mm
    assert smoothing.resolve_fwhm('AUTO', 'smoothSBA', img, 'Unicorn', fd_brain_volume_cm3=1508.91) == pytest.approx(4.0)
    # no volume: voxel term only, with a warning
    assert smoothing.resolve_fwhm('auto', 'smoothSBA', img, 'Unicorn') == pytest.approx(1.5)
    assert 'voxel term only' in capsys.readouterr().out


def test_round_half_up():
    assert smoothing.round_mm(1.875) == pytest.approx(1.9)
    assert smoothing.round_mm(2.475) == pytest.approx(2.5)
    assert smoothing.round_mm(5.156) == pytest.approx(5.15)
