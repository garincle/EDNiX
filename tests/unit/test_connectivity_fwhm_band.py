"""Step 10 Pearson connectivity on uncensored volumes, step 12 FWHM read, launcher band harmonised."""
import glob
import os
import re

import nibabel as nib
import numpy as np


def test_kept_volumes_and_pearson(tmp_path):
    from modalities.fMRI._10_Correl_matrix import kept_volumes, connectivity_measure
    rng = np.random.default_rng(0)
    data = rng.standard_normal((4, 4, 4, 60)).astype(np.float32)
    data[..., [5, 17, 40]] = 0.0                                  # censored volumes (-cenmode ZERO)
    path = str(tmp_path / 'res.nii.gz')
    nib.save(nib.Nifti1Image(data, np.eye(4)), path)
    keep = kept_volumes(path)
    assert keep.sum() == 57 and not keep[[5, 17, 40]].any()

    ts = rng.standard_normal((57, 8))
    ts[:, 1] += 0.8 * ts[:, 0]
    r = connectivity_measure('correlation').fit_transform([ts])[0]
    np.testing.assert_allclose(r, np.corrcoef(ts.T), atol=1e-10)   # Pearson, not Ledoit-Wolf
    pc = connectivity_measure('partial correlation').fit_transform([ts])[0]
    assert pc.shape == (8, 8)


def test_read_fwhm_acf(tmp_path):
    from modalities.fMRI._12_fMRI_QC import read_fwhm_acf
    f = tmp_path / 'res_FWHMx.txt'
    f.write_text(' 0  0  0    0\n 0.890716  0.771929  0.149939    1.64129\n')
    assert abs(read_fwhm_acf(str(f)) - 1.64129) < 1e-9
    assert np.isnan(read_fwhm_acf(str(tmp_path / 'missing.txt')))
    (tmp_path / 'bad.txt').write_text('0 0 0 0\n')
    assert np.isnan(read_fwhm_acf(str(tmp_path / 'bad.txt')))


def test_func_launchers_same_band():
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    files = glob.glob(os.path.join(root, 'Exemples', 'Study_EDNiX', 'Launcher_func', 'Launcher_func_*.py'))
    assert files
    for f in files:
        bands = re.findall(r"\bband\s*=\s*'([^']*)'", open(f).read())
        assert bands == ['0.01 0.25'], (os.path.basename(f), bands)
