import numpy as np
import pytest

from modalities.fMRI import fd_censor


def test_human_reproduces_fmriprep():
    v, src = fd_censor.resolve_brain_volume('Human')
    r = fd_censor.fd_radius_mm(v)
    thr, tsrc = fd_censor.fd_threshold_mm(r, 2.0, fd_level='loose')
    assert src == 'species table' and r == pytest.approx(50.0)
    assert thr == pytest.approx(0.5) and tsrc == 'loose level'


def test_macaque_same_relative_threshold():
    v, _ = fd_censor.resolve_brain_volume('Macaque')
    r = fd_censor.fd_radius_mm(v)
    thr, _ = fd_censor.fd_threshold_mm(r, 1.0)
    assert r == pytest.approx(50 * (87.346 / 1508.91) ** (1 / 3))
    assert thr == pytest.approx(0.1934, abs=1e-3)
    assert thr / r == pytest.approx(0.5 / 50)                # same relative displacement as a human


def test_user_threshold_and_volume_win():
    v, src = fd_censor.resolve_brain_volume('Macaque', fd_brain_volume_cm3=65, mask_volume_mm3=1e6)
    assert (v, src) == (65000.0, 'user')
    thr, tsrc = fd_censor.fd_threshold_mm(20.0, 1.0, fd_threshold=0.3)
    assert (thr, tsrc) == (0.3, 'user')


def test_unknown_species_fallback_order():
    assert fd_censor.resolve_brain_volume('Tarsier', mask_volume_mm3=500., epi_volume_mm3=9000.) == (500., 'motion mask')
    assert fd_censor.resolve_brain_volume('Tarsier', epi_volume_mm3=9000.) == (9000., 'mean EPI')
    with pytest.raises(ValueError):
        fd_censor.resolve_brain_volume('Tarsier')


def test_species_lookup_is_case_insensitive():
    assert fd_censor.resolve_brain_volume('mouse_lemur')[1] == 'species table'
    assert fd_censor.resolve_brain_volume('MACAQUE')[0] == pytest.approx(87346.0)


def test_floor_of_a_tenth_of_voxel():
    thr, tsrc = fd_censor.fd_threshold_mm(r_mm=2.0, voxel_min_mm=1.0)   # rule gives 0.02 mm
    assert thr == pytest.approx(0.1) and 'floor' in tsrc


def test_fd_is_power_l1():
    mp = np.zeros((3, 6))
    mp[1, 0] = 0.1                       # 0.1 mm translation
    mp[2, 0] = 0.1
    mp[2, 3] = np.degrees(0.002)         # 0.002 rad at r = 50 mm -> 0.1 mm
    mp[2, 4] = -np.degrees(0.002)
    fd = fd_censor.framewise_displacement(mp, 50.0)
    assert fd == pytest.approx([0.1, 0.2])


def test_fd_files_round_trip(tmp_path):
    fd = np.array([0.1, 0.3])
    info = dict(fd_threshold_mm=np.float64(0.21), brain_volume_source='species table')
    fd_censor.write_fd_files(fd, info, tmp_path / 'fd.1D', tmp_path / 'fd.json')
    fd2, info2 = fd_censor.read_fd_files(tmp_path / 'fd.1D', tmp_path / 'fd.json')
    assert fd2 == pytest.approx([0.0, 0.1, 0.3]) and info2['fd_threshold_mm'] == 0.21
    assert fd_censor.read_fd_files(tmp_path / 'no.1D', tmp_path / 'no.json') == (None, None)


def test_levels_macaque():
    r = fd_censor.fd_radius_mm(87346.0)
    got = [fd_censor.fd_threshold_mm(r, 0.5, fd_level=lv)[0] for lv in ('strict', 'medium', 'loose')]
    assert got == pytest.approx([0.0774, 0.1160, 0.1934], abs=1e-3)
    with pytest.raises(ValueError):
        fd_censor.fd_threshold_mm(r, 0.5, fd_level='very loose')


def test_every_species_has_a_source():
    for sp, (mass, src) in fd_censor.SPECIES_BRAIN_MASS.items():
        assert mass > 0 and src, sp


def test_run_exclusion_rules():
    ex = fd_censor.run_exclusion
    assert ex(dict(n_volumes=300, n_censored=160), 2.0)[0]                 # 53 % censored
    assert not ex(dict(n_volumes=300, n_censored=100), 2.0)[0]             # 10 min -> 6.7 min left
    assert ex(dict(n_volumes=300, n_censored=170), 1.0)[0]                 # 5 min -> 2.2 min left
    assert ex(dict(n_volumes=300, n_censored=60), 1.0)[0]                  # 5 min run, 4 min left
    assert not ex(dict(n_volumes=200, n_censored=60), 1.0)[0]              # 3.3 min by design: fraction only
    assert not ex(dict(n_volumes=300, n_censored=160), 2.0, None, None)[0]
    assert ex({}, 2.0) == (False, '')


def test_header_scale_ratio_flags_x10():
    r_ok = fd_censor.header_scale_ratio(3 * 87346.0, 'Macaque')            # head ~ 3x the brain volume
    r_x10 = fd_censor.header_scale_ratio(3 * 1090.0 * 1000, 'Bat')         # same head, header x10
    assert r_ok < fd_censor.HEADER_SCALE_WARN < r_x10
    assert fd_censor.header_scale_ratio(1e5, 'Tarsier') is None


def test_censor_vector_default_only_the_volume_after_the_displacement():
    fd = np.array([0.0, 0.5, 0.0, 0.0, 0.6])        # 6 volumes; jumps into volumes 2 and 5
    assert fd_censor.FD_CENSOR_PREV_DEFAULT is False
    assert fd_censor.censor_vector(fd, 0.2).tolist() == [1, 1, 0, 1, 1, 0]
    assert fd_censor.censor_vector(fd, 0.2, censor_prev=True).tolist() == [1, 0, 0, 1, 0, 0]
    assert fd_censor.censor_vector(np.zeros(4), 0.2).tolist() == [1] * 5


def test_step1_censor_files_follow_censor_prev(tmp_path):
    from modalities.fMRI import _1_fMRI_preTTT_in_fMRIspace as S1
    import inspect
    fd = np.array([0.0, 0.5, 0.0, 0.0, 0.6])
    c1d, ctxt = str(tmp_path / 'c.1D'), str(tmp_path / 'c.txt')
    censor, n = S1._write_censor_files(fd, 0.2, 6, c1d, ctxt)
    assert n == 2 and np.loadtxt(c1d).astype(int).tolist() == [1, 1, 0, 1, 1, 0]
    assert open(ctxt).read().strip() == '0:2,5'
    _, n_prev = S1._write_censor_files(fd, 0.2, 6, c1d, ctxt, censor_prev=True)
    assert n_prev == 4
    with pytest.raises(ValueError):
        S1._write_censor_files(fd, 0.2, 7, c1d, ctxt)
    assert inspect.signature(S1.preprocess_data).parameters['fd_censor_prev'].default is False
    from modalities.fMRI import _0_Pipeline_launcher as L
    assert inspect.signature(L.preprocess_fmri).parameters['fd_censor_prev'].default is False
