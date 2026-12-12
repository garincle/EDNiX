"""Tools.QC_plot.overlay: readable QC png for masks, labels, intensity images, 4D input and missing contour."""
import numpy as np
import nibabel as nib
import pytest

from Tools import QC_plot


def _head(tmp_path, shape=(40, 40, 12), zooms=(0.2, 0.2, 0.6), t=None):
    g = np.indices(shape).astype(float)
    c = [(s - 1) / 2 for s in shape]
    r = np.sqrt(sum(((g[i] - c[i]) / (0.4 * shape[i])) ** 2 for i in range(3)))
    rng = np.random.default_rng(0)
    data = 900.0 * (r < 0.7) + 250.0 * ((r >= 0.7) & (r < 1.0)) + rng.normal(0, 20, shape)
    if t:
        data = np.repeat(data[..., None], t, axis=-1)
    aff = np.diag(list(zooms) + [1.0])
    p = tmp_path / ('epi4d.nii.gz' if t else 'epi.nii.gz')
    nib.save(nib.Nifti1Image(data.astype(np.float32), aff), str(p))
    mask = (r < 0.7).astype(np.uint8)
    labels = mask * (1 + (g[0] > c[0])).astype(np.uint8)
    nib.save(nib.Nifti1Image(mask, aff), str(tmp_path / 'mask.nii.gz'))
    nib.save(nib.Nifti1Image(labels, aff), str(tmp_path / 'labels.nii.gz'))
    return p


def test_otsu_constant_and_bimodal():
    assert QC_plot._otsu(np.ones(100)) < 1
    v = np.r_[np.full(500, 10.0), np.full(500, 100.0)]
    assert 10 <= QC_plot._otsu(v) < 100


def test_bbox_ignores_noise(tmp_path):
    p = _head(tmp_path)
    box = QC_plot._bbox(np.asarray(nib.load(str(p)).dataobj))
    assert box[0][0] > 0 and box[0][1] < 39


@pytest.mark.parametrize('contour, kind', [('mask.nii.gz', 'mask'), ('labels.nii.gz', 'labels'),
                                           ('epi_copy.nii.gz', 'intensity'), ('missing.nii.gz', None), (None, None)])
def test_overlay_writes_png(tmp_path, contour, kind):
    p = _head(tmp_path)
    nib.save(nib.load(str(p)), str(tmp_path / 'epi_copy.nii.gz'))
    out = tmp_path / 'QC' / 'check' / 'sub-01_test.png'
    c = None if contour is None else tmp_path / contour
    assert QC_plot.overlay(str(p), None if c is None else str(c), str(out)) == str(out)
    assert out.stat().st_size > 10000
    if kind:
        assert QC_plot._levels(np.asarray(nib.load(str(c)).dataobj, dtype=float))[0] == kind


def test_overlay_4d_and_mosaic_nonfatal(tmp_path, capsys):
    p = _head(tmp_path, t=3)
    out = tmp_path / 'a.png'
    QC_plot.mosaic(str(p), str(tmp_path / 'mask.nii.gz'), str(out))
    assert out.exists()
    QC_plot.mosaic(str(tmp_path / 'nope.nii.gz'), None, str(tmp_path / 'b.png'))   # must not raise
    assert 'WARNING' in capsys.readouterr().out


def test_qc_names_keep_sessions():
    from Tools import QC_plot as P
    assert P.bids_key('sub-Scooby_ses-3_task-rest_run-4_bold') == 'sub-Scooby_ses-3'
    assert P.bids_key('nothing', 'X') == 'X'
    assert P.id_session('Scooby', '/d/sub-Scooby/ses-3/anat/native/volumes') == 'Scooby_3'
    assert P.id_session('A', '/d/sub-A/anat') == 'A'


def test_report_checks_in_pipeline_order():
    from Tools import QC_report as R
    folders = {'meanIMG_in_template': [1], 'skullstrip_step1': [1], 'zzz': [1], 'check_fmri_mask': [1],
               'native_to_studyTemplate_T1w': [1]}
    labels = [l for l, _, _ in R.ordered_checks(folders)]
    assert labels[0].startswith('anat 1') and labels[1].startswith('anat 4')
    assert labels[2].startswith('func 2') and labels[3].startswith('func 5') and labels[-1] == 'QC/zzz'
