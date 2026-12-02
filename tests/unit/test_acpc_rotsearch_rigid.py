"""norm2template.acpc: the rotsearch candidate is a true rigid transform; a non-rigid candidate is rejected and the
default candidate is left exactly as before."""
import numpy as np
import ants
from modalities.anat import norm2template as N


def _phantom(shape=(48, 56, 44)):
    a = np.zeros(shape, dtype='float32')
    z, y, x = np.meshgrid(*[np.arange(s) for s in shape], indexing='ij')
    c = [s / 2 for s in shape]
    a[((z - c[0]) / 16) ** 2 + ((y - c[1]) / 20) ** 2 + ((x - c[2]) / 13) ** 2 < 1] = 60
    a[((z - c[0]) / 10) ** 2 + ((y - c[1]) / 13) ** 2 + ((x - c[2]) / 8) ** 2 < 1] = 100
    a[((z - c[0] - 5) / 4) ** 2 + ((y - c[1] + 9) / 5) ** 2 + ((x - c[2] - 4) / 3) ** 2 < 1] = 20
    return a


def test_rotsearch_on_scaled_phantom_is_rigid(tmp_path, monkeypatch):
    monkeypatch.setenv('ANTS_RANDOM_SEED', '1')          # _acpc_candidate sets it: restored after the test
    fixed = ants.from_numpy(_phantom(), spacing=(0.5, 0.5, 0.5))
    # moving = fixed scaled by 15 % and rotated: the affine initializer would absorb the scale
    th = np.deg2rad(15)
    A = 1.15 * np.array([[1, 0, 0], [0, np.cos(th), -np.sin(th)], [0, np.sin(th), np.cos(th)]])
    c = np.array(fixed.shape) * 0.25
    t = ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=A, center=tuple(c))
    moving = ants.apply_ants_transform_to_image(t.invert(), fixed, fixed, interpolation='linear')
    tx = N._acpc_candidate('rotsearch', 1, fixed, moving, None, str(tmp_path / 'c_'), 'Rigid', 'mattes', 'mattes')
    M = np.asarray(ants.read_transform(tx[0]).parameters[:9]).reshape(3, 3)
    assert np.allclose(np.linalg.svd(M)[1], 1, atol=1e-3) and np.linalg.det(M) > 0
    assert N._is_rigid(tx[0])


def test_is_rigid(tmp_path):
    for M, ok in ((np.eye(3), True), (np.diag([1.1, 1, 1]), False), (np.diag([-1, 1, 1]), False)):
        f = str(tmp_path / ('t' + str(ok) + str(M[0, 0]) + '.mat'))
        ants.write_transform(ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=M), f)
        assert N._is_rigid(f) == ok


def test_non_rigid_rotsearch_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(N.run_cmd, 'msg', lambda *a, **k: None)
    fixed = ants.from_numpy(_phantom(), spacing=(0.5, 0.5, 0.5))
    fp, mp = str(tmp_path / 'f.nii.gz'), str(tmp_path / 'm.nii.gz')
    ants.image_write(fixed, fp)
    ants.image_write(fixed, mp)
    calls = []

    def cand(kind, seed, f, m, mm, prefix, *a):
        calls.append((kind, seed))
        tx = prefix + 'R_0GenericAffine.mat'
        M = np.diag([1.2, 1, 1]) if kind == 'rotsearch' else np.eye(3)
        ants.write_transform(ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=M), tx)
        return [tx]
    scores = iter([(0.5, 0.4), (0.8, 0.6), (0.95, 0.9)])       # default seeds 1, 2, 3 (rotsearch never scored)
    monkeypatch.setattr(N, '_acpc_candidate', cand)
    monkeypatch.setattr(N, '_brain_kept_and_dice', lambda f, m, tx: next(scores))
    out = N.acpc('sub', mp, '', str(tmp_path), fp, str(tmp_path / 'mat'), 'Rigid', 'MI', 'MI', 'linear', None,
                 '_desc-64_T1w')
    assert calls == [('default', 1), ('rotsearch', 1), ('default', 2), ('rotsearch', 2), ('default', 3),
                     ('rotsearch', 3)]
    assert N._is_rigid(out[0])
    assert 'default seed 3' in open(tmp_path / 'sub_space-acpc_desc-64_T1w.json').read()
