"""Align_img_to_template='IntraBIDS': acpc of a session on the acpc brain of a reference session of the same BIDS."""
import os
import glob
import numpy as np
import ants
from modalities.anat import norm2template as N
from modalities.anat.loop1 import _2_clean_anat as C
from modalities.anat import _0_Pipeline_launcher as L


def _brain(shape=(64, 72, 56)):
    a = np.zeros(shape, dtype='float32')
    z, y, x = np.meshgrid(*[np.arange(s) for s in shape], indexing='ij')
    c = [s / 2 for s in shape]
    a[((z - c[0]) / 22) ** 2 + ((y - c[1]) / 28) ** 2 + ((x - c[2]) / 18) ** 2 < 1] = 60        # GM-like
    a[((z - c[0]) / 15) ** 2 + ((y - c[1]) / 20) ** 2 + ((x - c[2]) / 12) ** 2 < 1] = 100       # WM-like
    a[((z - c[0] - 6) / 5) ** 2 + ((y - c[1] + 12) / 6) ** 2 + ((x - c[2] - 5) / 4) ** 2 < 1] = 20  # asymmetric
    a[((z - c[0] + 8) / 4) ** 2 + ((y - c[1] - 14) / 4) ** 2 + ((x - c[2] + 6) / 3) ** 2 < 1] = 30
    return a


def _head(shape=(64, 72, 56)):
    """T2-like head: skull shell + brain, contrast unlike _brain (T1-like)"""
    a = np.zeros(shape, dtype='float32')
    z, y, x = np.meshgrid(*[np.arange(s) for s in shape], indexing='ij')
    c = [s / 2 for s in shape]
    e = lambda r0, r1, r2, dz=0, dy=0, dx=0: (((z - c[0] - dz) / r0) ** 2 + ((y - c[1] - dy) / r1) ** 2 +
                                              ((x - c[2] - dx) / r2) ** 2) < 1
    a[e(27, 33, 23)] = 40
    a[e(24, 30, 20)] = 0
    a[e(22, 28, 18)] = 80
    a[e(15, 20, 12)] = 50
    a[e(5, 6, 4, 6, -12, 5)] = 120
    a[e(4, 4, 3, -8, 14, -6)] = 10
    return a


def _rot(deg, axis=0):
    th = np.deg2rad(deg)
    c, s = np.cos(th), np.sin(th)
    R = np.eye(3)
    i, j = [k for k in range(3) if k != axis]
    R[i, i], R[i, j], R[j, i], R[j, j] = c, -s, s, c
    return R


def _angle(A, B):
    U, _, Vt = np.linalg.svd(A[:3, :3] @ np.linalg.inv(B[:3, :3]))
    return float(np.degrees(np.arccos(np.clip((np.trace(U @ Vt) - 1) / 2, -1, 1))))


def _M(R, t=(0, 0, 0), scale=1.0):
    M = np.eye(4)
    M[:3, :3] = scale * R
    M[:3, 3] = t
    return M


def _warp(img, M_fixed2moving_inv, target):
    """image whose content is img moved by the point mapping M (target point x -> img point M^-1 x)"""
    f = '/tmp/_ednix_test_tx.mat' if False else None
    t = ants.create_ants_transform(transform_type='AffineTransform', dimension=3,
                                   matrix=M_fixed2moving_inv[:3, :3], translation=M_fixed2moving_inv[:3, 3],
                                   center=(0.0, 0.0, 0.0))
    return ants.apply_ants_transform_to_image(t, img, target, interpolation='linear')


def test_root_similarity_keeps_rotation_on_larger_brain(tmp_path, monkeypatch):
    """baboon-like case: brain 1.35 x the template, rotated 15 deg: the rotation is recovered, the scale removed,
    the whole brain kept in the enlarged grid"""
    monkeypatch.setattr(N.run_cmd, 'msg', lambda *a, **k: None)
    sp = (0.5, 0.5, 0.5)
    tpl = ants.from_numpy(_brain(), spacing=sp, origin=(-16.0, -18.0, -14.0))
    grid = str(tmp_path / 'BASE_SS_anat_res.nii.gz')
    ants.image_write(tpl, grid)
    raw = ants.make_image((110, 120, 100), 0.0, spacing=sp, origin=(-27.0, -30.0, -25.0))
    Mtrue = _M(_rot(15), (1.5, -2.0, 1.0), 1.35)              # template point -> subject point
    sub = _warp(tpl, np.linalg.inv(Mtrue), raw)
    subp = str(tmp_path / 'sub.nii.gz')
    ants.image_write(sub, subp)
    big = str(tmp_path / 'BASE_SS_anat_res_IntraBIDS.nii.gz')
    out = N.acpc_root_similarity('sub', subp, '', str(tmp_path), grid, big, str(tmp_path / 'mat'), 'MI', 'MI',
                                 'linear', None, '_desc-64_T1w')
    M = N._affine_4x4(out[0])
    assert np.allclose(np.linalg.svd(M[:3, :3])[1], 1, atol=1e-6)          # rigid
    assert _angle(M, Mtrue) < 2.0                                           # rotation of the similarity kept
    B = ants.image_read(big)
    assert all(b > g for b, g in zip(B.shape, tpl.shape))                  # enlarged grid, same frame
    assert np.allclose(B.spacing, tpl.spacing) and np.allclose(B.direction, tpl.direction)
    kept, _ = N._brain_kept_and_dice(B, sub, out)
    assert kept > 0.97
    assert not [f for f in os.listdir(tmp_path / 'mat') if f.startswith('acpc_try')]
    assert 'ANTS_RANDOM_SEED' not in os.environ


def test_session_link_composes_with_reference_acpc(tmp_path, monkeypatch):
    """reference raw head + its acpc matrix (known); session = reference head moved by a rigid: the acpc of the
    session, from the IntraBIDS skull-strip registration composed with the reference acpc, equals the true one"""
    from modalities.anat.skullstrip import intrabidsmask as IB
    monkeypatch.setattr(N.run_cmd, 'msg', lambda *a, **k: None)
    monkeypatch.setattr(IB.run_cmd, 'msg', lambda *a, **k: None)
    sp = (0.5, 0.5, 0.5)
    space = ants.make_image((80, 88, 72), 0.0, spacing=sp, origin=(-20.0, -22.0, -18.0))
    acpc_head = ants.from_numpy(_head(), spacing=sp, origin=(-16.0, -18.0, -14.0))
    acpc_brain = ants.from_numpy(_brain(), spacing=sp, origin=(-16.0, -18.0, -14.0))
    grid = str(tmp_path / 'grid.nii.gz')
    ants.image_write(acpc_brain, grid)
    A_ref = _M(_rot(12, 1), (1.0, 0.5, -1.0))                  # acpc point -> reference raw point
    ref_head = _warp(acpc_head, np.linalg.inv(A_ref), space)
    ref_mask = ants.threshold_image(_warp(ants.threshold_image(acpc_brain, 1, 1e9), np.linalg.inv(A_ref), space),
                                    0.5, 1e9, 1, 0)
    M_s2r = _M(_rot(-18, 0), (2.0, -1.5, 1.0))                  # session raw point -> reference raw point
    A_true = np.linalg.inv(M_s2r) @ A_ref                       # acpc point -> session raw point
    f = {}
    for k, im in (('refh', ref_head), ('sesh', _warp(acpc_head, np.linalg.inv(A_true), space)),
                  ('sesb', _warp(acpc_brain, np.linalg.inv(A_true), space))):
        f[k] = str(tmp_path / (k + '.nii.gz'))
        ants.image_write(im, f[k])
    f['mat'] = N._write_affine(A_ref, str(tmp_path / 'ref_acpc.mat'))
    calls = {}
    monkeypatch.setattr(IB, '_ref_files', lambda ref, step, mi: calls.setdefault('files', (ref, step, mi)) and
                        (f['refh'], 'final', 'cache', 'masks'))
    monkeypatch.setattr(IB, '_ref_mask', lambda *a: (ants.image_read(f['refh']), ref_mask, 'final'))
    out = N.acpc_intrabids('ses', f['sesb'], f['sesh'], str(tmp_path), ['R', 'T3', 'x'], 'T2w', f['mat'], grid,
                           str(tmp_path / 'm'), '', '', 'linear', None, '_desc-64_T1w')
    assert calls['files'] == (['R', 'T3', 'x'], 1, 'T2w')          # step 1 of the skull strip, BIDS reference
    M = N._affine_4x4(out[0])
    assert _angle(M, A_true) < 1.0 and np.linalg.norm(M[:3, 3] - A_true[:3, 3]) < 0.5
    img = ants.image_read(str(tmp_path / 'ses_space-acpc_desc-64_T1w.nii.gz'))
    assert np.corrcoef(img.numpy().ravel(), acpc_brain.numpy().ravel())[0, 1] > 0.97
    assert not glob.glob(str(tmp_path / 'm' / 'acpc_intra_*'))
    assert 'ANTS_RANDOM_SEED' not in os.environ


def test_affine_4x4_roundtrip(tmp_path):
    t = ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=_rot(30, 2),
                                   translation=(1.0, 2.0, 3.0), center=(4.0, -5.0, 6.0))
    ants.write_transform(t, str(tmp_path / 'a.mat'))
    M = N._affine_4x4(str(tmp_path / 'a.mat'))
    p = np.array([3.0, 1.0, -2.0])
    assert np.allclose((M @ np.r_[p, 1])[:3], t.apply_to_point(tuple(p)))
    N._write_affine(M, str(tmp_path / 'b.mat'))
    assert np.allclose(ants.read_transform(str(tmp_path / 'b.mat')).apply_to_point(tuple(p)), t.apply_to_point(tuple(p)))


def test_rigid_from_affine_projects_to_rotation(tmp_path):
    A = np.array([[1.05, 0.1, 0], [0, 0.96, 0.05], [0, 0, 0.8]])
    aff = ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=A,
                                     translation=(1.0, 2.0, 3.0), center=(4.0, 5.0, 6.0))
    ants.write_transform(aff, str(tmp_path / 'a.mat'))
    r = ants.read_transform(N._rigid_from_affine(str(tmp_path / 'a.mat'), str(tmp_path / 'r.mat')))
    M = np.asarray(r.parameters[:9]).reshape(3, 3)
    assert np.allclose(M @ M.T, np.eye(3), atol=1e-6) and np.isclose(np.linalg.det(M), 1)
    assert np.allclose(r.parameters[9:12], (1, 2, 3)) and np.allclose(r.fixed_parameters, (4, 5, 6))


def test_subject_refs_first_session_in_list():
    refs = L._acpc_subject_refs(['A', 'B', 'A', 'B'], ['1', '3', '2', '1'], ['pa1', 'pb3', 'pa2', 'pb1'])
    assert refs == {'A': ['A', '1', 'pa1'], 'B': ['B', '3', 'pb3']}


def test_template_res_cache_rebuilt_when_template_changes(tmp_path):
    import json, time
    import nibabel as nib
    mac, bab = str(tmp_path / 'Macaque_SS.nii.gz'), str(tmp_path / 'Baboon_SS.nii.gz')
    res = str(tmp_path / 'BASE_SS_anat_res.nii.gz')
    for f in (mac, bab):
        nib.save(nib.Nifti1Image(np.zeros((4, 4, 4), 'float32'), np.diag([0.5, 0.5, 0.5, 1])), f)
    assert C._template_res_stale(res, mac, (0.5, 0.5, 0.5))[0]                        # missing
    time.sleep(0.01)
    nib.save(nib.Nifti1Image(np.zeros((4, 4, 4), 'float32'), np.diag([0.5, 0.5, 0.5, 1])), res)
    assert C._template_res_stale(res, mac, (0.5, 0.5, 0.5)) == (True, '')            # no source recorded
    json.dump({'Sources': mac}, open(res.replace('.nii.gz', '.json'), 'w'))
    assert C._template_res_stale(res, mac, (0.5, 0.5, 0.5)) == (False, mac)          # same template, same res
    assert C._template_res_stale(res, bab, (0.5, 0.5, 0.5))[0]                       # species changed
    assert C._template_res_stale(res, mac, (0.6, 0.6, 0.6))[0]                       # resolution changed
