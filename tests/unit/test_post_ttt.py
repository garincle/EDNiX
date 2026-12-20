"""Step 7 (denoising): helpers, and the three methods end to end with AFNI / FSL emulated in numpy."""
import os
import numpy as np
import pytest

import modalities.fMRI._7_post_TTT as N


def test_band_parsing():
    assert N._parse_band('0.01 0.1', 2.0)[4] == ' -passband 0.01 0.1'
    assert N._parse_band('0.01', 2.0)[4] == ' -stopband 0 0.01'
    assert N._parse_band('0.01 0.3', 2.0)[1] is None          # low-pass at or above Nyquist: high-pass only
    for bad in ('0.1 0.01', '0', 'abc', '0.01 0.05 0.1'):
        with pytest.raises(ValueError):
            N._parse_band(bad, 2.0)


def test_filter_degrees_of_freedom():
    # 0.01-0.1 Hz removes most of the spectrum at short TR
    assert N._n_filter_regressors(300, 1.0, 0.01, 0.1) == 243
    assert N._n_filter_regressors(300, 2.0, 0.01, 0.1) == 189
    with pytest.raises(ValueError):
        N._check_dof(117, 28, 97, 'run', os.devnull)


@pytest.fixture
def emu(monkeypatch):
    import _afni_emulator as E
    E.install(monkeypatch)
    return E


@pytest.mark.parametrize('method', ['AFNI', 'Grandjean', 'fMRIPrep_style'])
@pytest.mark.parametrize('normalize', ['zscore', 'Skip'])
def test_methods_end_to_end(emu, method, normalize):
    out, keep, warn = emu.run(method, normalize)
    assert out is not None, warn
    if normalize == 'zscore':
        assert np.all(out[..., keep == 0] == 0)
        assert abs(out[6:10, 6:10, 4][..., keep == 1].std() - 1) < 0.05


def test_min_dof_rule():
    assert N._check_dof(100, 40, 30, 'run', os.devnull) == 30
    with pytest.raises(N.LowDofError):
        N._check_dof(100, 40, 31, 'run', os.devnull)
    assert N._check_dof(100, 40, 59, 'run', os.devnull, min_dof=None) == 1
    with pytest.raises(N.LowDofError):
        N._check_dof(100, 40, 60, 'run', os.devnull, min_dof=None)


def test_too_few_degrees_of_freedom_excludes_the_run(emu):
    # not an error: no residual, the run and the reason are returned to the pipeline
    import modalities.fMRI._7_post_TTT as M
    got = []
    real = M.signal_regression
    M.signal_regression = lambda *a, **k: got.append(real(*a, **k))
    try:
        out, keep, warn = emu.run('fMRIPrep_style', 'zscore', T=120, tr=1.0)
    finally:
        M.signal_regression = real
    assert out is None and any('degrees of freedom' in w for w in warn)
    assert list(got[0]) == ['sub-01_run-1_bold.nii.gz'] and '(< 30)' in got[0]['sub-01_run-1_bold.nii.gz']


def test_low_dof_runs_dropped_for_every_method(tmp_path):
    import json
    from modalities.fMRI import _0_Pipeline_launcher as L
    raw, a, b = (tmp_path / d for d in ('raw', 'postprocessed_rs', 'postprocessed_rs_fMRIPrep_style_GS'))
    for d in (raw, a, b):
        d.mkdir()
    RS = ['sub-01_run-1_bold.nii.gz', 'sub-01_run-2_bold.nii.gz']
    paths = ['/data/' + r for r in RS]
    for r in (1, 2):
        (raw / f'sub-01_run-{r}_bold_space-func_desc-fd.json').write_text(json.dumps(dict(n_volumes=300, n_censored=10, tr_s=2.0)))
        np.savetxt(raw / f'sub-01_run-{r}_bold_space-func_desc-fd.1D', np.zeros(300))
        (a / f'sub-01_run-{r}_bold_space-acpc-func_desc-fMRI_residual.nii.gz').write_text('x')
    diary, warn = str(tmp_path / 'd.txt'), str(tmp_path / 'w.txt')
    got = L._drop_low_dof_runs(paths, RS, {RS[0]: '12 degrees of freedom left (< 30)'}, str(raw), [str(a), str(b)], diary, warn)
    assert got == ([paths[1]], [RS[1]], 1)
    assert [p.name[:12] for p in a.iterdir()] == ['sub-01_run-2']
    fd = raw / 'sub-01_run-1_bold_space-func_desc-fd.json'
    assert json.loads(fd.read_text())['run_excluded'] and '(< 30)' in json.loads(fd.read_text())['exclusion_reason']
    # relaunch from step 8: still left out; step 7 run again: decided again
    args = (paths, RS, str(raw), 2.0, 0.5, 5.0, diary, warn)
    assert L._drop_censored_runs(*args, step7_runs=False)[1] == [RS[1]]
    assert L._drop_censored_runs(*args)[1] == RS
    assert not json.loads(fd.read_text())['run_excluded'] and 'low_dof' not in json.loads(fd.read_text())


def test_manual_mask_with_a_wrong_header_is_refused(tmp_path):
    import nibabel as nib
    from modalities.fMRI._3_mask_fMRI import check_manual_mask_header as check
    d, diary = np.ones((20, 20, 10), np.uint8), str(tmp_path / 'd.txt')

    def save(name, affine, data=d):
        nib.save(nib.Nifti1Image(data, affine), str(tmp_path / name))
        return str(tmp_path / name)
    las = np.array([[-2., 0, 0, 30], [0, 2, 0, -20], [0, 0, 2, 0], [0, 0, 0, 1]])
    ras = np.array([[2., 0, 0, -30], [0, 2, 0, -20], [0, 0, 2, 0], [0, 0, 0, 1]])      # flipped sign: 22 mm away
    ok = np.array([[2., 0, 0, -8], [0, 2, 0, -20], [0, 0, 2, 0], [0, 0, 0, 1]])        # other axes, same field of view
    moved = las + np.array([[0, 0, 0, 6.], [0] * 4, [0] * 4, [0] * 4])
    ref = save('mean.nii.gz', las)
    with pytest.raises(ValueError, match='RAS / LAS'):
        check(save('bad.nii.gz', ras), ref, diary)
    for name, aff in (('same', las), ('ok', ok), ('moved', moved)):
        check(save(name + '.nii.gz', aff), ref, diary)
    check(save('other_grid.nii.gz', ras, np.ones((10, 10, 10), np.uint8)), ref, diary)


def test_exterior_csf_is_not_a_parameter():
    # no step produces its mask and the signals come from skull-stripped data: the option was removed from
    # the denoising step and from preprocess_fmri (a launcher passing it gets the unknown-argument warning)
    import inspect
    from modalities.fMRI import _0_Pipeline_launcher as L
    from modalities.fMRI import _7_post_TTT as N
    assert 'extract_exterior_CSF' not in inspect.signature(N.signal_regression).parameters
    assert 'extract_exterior_CSF' not in inspect.signature(L.preprocess_fmri).parameters


def _out_of_band_fraction(out, tr, lo, hi):
    """Share of the (non-constant) spectral power of the residual outside [lo, hi] Hz."""
    ts = out[6:10, 6:10, 4].reshape(-1, out.shape[-1]).astype(np.float64)
    power = np.abs(np.fft.rfft(ts - ts.mean(axis=1, keepdims=True), axis=1)) ** 2
    f = np.fft.rfftfreq(out.shape[-1], tr)
    outside = (f < lo) | (f > hi)
    return power[:, outside].sum() / power.sum()


@pytest.mark.parametrize('method', ['AFNI', 'Grandjean', 'fMRIPrep_style'])
def test_bandpass_really_filters_both_edges(emu, method):
    """High-pass AND low-pass: the residual has no power outside the band (3dTproject / 1dBport emulated)."""
    out, keep, warn = emu.run(method, 'Skip', censor=False, GS=False, Vc=False)
    assert out is not None, warn
    assert _out_of_band_fraction(out, 2.0, 0.01, 0.1) < 1e-8
    # control: without nuisance filtering the data have most of their power outside the band
    raw = emu.make_subject(censor=False)
    import nibabel as nib
    d = np.asarray(nib.load(os.path.join(raw[0]['proc'], raw[1] + '_space-acpc-func_desc-fMRI_run_inRef.nii.gz')).dataobj)
    assert _out_of_band_fraction(d, 2.0, 0.01, 0.1) > 0.5


def test_high_pass_only_keeps_the_high_frequencies(emu):
    out, keep, warn = emu.run('Grandjean', 'Skip', band='0.01', censor=False, GS=False, Vc=False)
    assert out is not None, warn
    assert _out_of_band_fraction(out, 2.0, 0.01, 0.25) < 1e-8          # nothing below 0.01 Hz
    assert _out_of_band_fraction(out, 2.0, 0.0, 0.1) > 0.2             # but the power above 0.1 Hz is kept


@pytest.mark.parametrize('method', ['Grandjean', 'fMRIPrep_style'])
def test_header_tr_different_from_the_analysis_tr_is_refused(emu, method):
    # an error of step 7 other than the degrees of freedom stops the job, EDNIX_STRICT or not
    with pytest.raises(RuntimeError, match='step 7 failed for 1 run.*wrong frequencies'):
        emu.run(method, 'Skip', header_tr=1.0)


def test_header_tr_units(tmp_path):
    import nibabel as nib
    img = nib.Nifti1Image(np.zeros((2, 2, 2, 5), 'f4'), np.eye(4))
    img.header.set_zooms((1, 1, 1, 2000.0)); img.header.set_xyzt_units('mm', 'msec')
    nib.save(img, tmp_path / 'a.nii.gz')
    assert N._header_tr(str(tmp_path / 'a.nii.gz')) == 2.0
    N._check_header_tr(str(tmp_path / 'a.nii.gz'), 2.0)
    with pytest.raises(ValueError, match='3drefit'):
        N._check_header_tr(str(tmp_path / 'a.nii.gz'), 1.5)


@pytest.mark.parametrize('mode', ['fixed', 'adaptive', 'parallel'])
def test_acompcor_modes_run_and_report_the_parallel_analysis(emu, mode):
    out, keep, warn = emu.run('fMRIPrep_style', 'Skip', GS=False, Vc=False, acompcor_mode=mode)
    assert out is not None, warn
    assert any('parallel analysis' in m for c, m in emu.MSG)
    with pytest.raises(ValueError, match='acompcor_mode'):
        emu.run('fMRIPrep_style', 'Skip', acompcor_mode='variance')


def test_parallel_analysis_counts_shared_sources_not_noise():
    rng = np.random.default_rng(0)
    T, V = 200, 400
    t_basis = np.column_stack([np.ones(T), N._dct_basis(T, 2.0, 0.01)])

    def prepare(X):
        X = X - t_basis @ np.linalg.lstsq(t_basis, X, rcond=None)[0]
        return X / X.std(0)
    noise = prepare(rng.normal(size=(T, V)))
    assert N._n_components_parallel(noise, seed=1)[0] <= 1
    S = rng.normal(size=(T, 3)); S = np.cumsum(S, axis=0); S /= S.std(0)
    A = rng.normal(size=(3, V)); A /= np.sqrt((A ** 2).sum(0))
    mixed = prepare(0.6 * (S @ A) / (S @ A).std(0).mean() + rng.normal(size=(T, V)))
    assert N._n_components_parallel(mixed, seed=1)[0] == 3
    # the variance criterion of aCompCor needs far more components on the same data
    s = np.linalg.svd(mixed, compute_uv=False)
    assert np.searchsorted(np.cumsum(s ** 2 / (s ** 2).sum()), 0.5) + 1 > 15


def test_confounds_table_with_nan_in_the_first_row(tmp_path):
    import numpy as np
    import pandas as pd
    import pytest
    from modalities.fMRI._7_post_TTT import _read_confounds
    n = 50
    # fMRIPrep layout: derivative columns start with NaN; a text column may be present
    pd.DataFrame({'trans_x': np.arange(n, dtype=float),
                  'trans_x_derivative1': [np.nan] + [1.0] * (n - 1),
                  'framewise_displacement': [np.nan] + [0.1] * (n - 1),
                  'label': ['a'] * n}).to_csv(tmp_path / 'c.tsv', sep='\t', index=False)
    df = _read_confounds(str(tmp_path / 'c.tsv'), n)
    assert list(df.columns) == ['trans_x', 'trans_x_derivative1', 'framewise_displacement']
    assert not df.isna().any().any() and df['trans_x_derivative1'].iloc[0] == 0.0
    with pytest.raises(ValueError):
        _read_confounds(str(tmp_path / 'c.tsv'), n + 1)


def _shrink_mask(monkeypatch, name, n_voxels):
    """make_subject writes Wmask / Vmask; keep only the first n_voxels of one of them (small brain, eroded mask)."""
    import _afni_emulator as E
    import nibabel as nib
    original = E.make_subject

    def make(*a, **k):
        dirs, rs, keep = original(*a, **k)
        path = os.path.join(dirs['masks'], name + '.nii.gz')
        img = nib.load(path); m = np.asarray(img.dataobj) > 0
        idx = np.argwhere(m)[:n_voxels]
        small = np.zeros_like(m, dtype='u1'); small[tuple(idx.T)] = 1
        nib.save(nib.Nifti1Image(small, img.affine), path)
        return dirs, rs, keep
    monkeypatch.setattr(E, 'make_subject', make)


@pytest.mark.parametrize('method', ['AFNI', 'Grandjean', 'fMRIPrep_style'])
def test_tiny_ventricle_mask_is_skipped_and_reported(emu, monkeypatch, method):
    _shrink_mask(monkeypatch, 'Vmask', 3)
    out, keep, warn = emu.run(method, 'Skip', GS=False, Vc=True)
    assert out is not None, warn
    assert any('CSF mask has 3 voxel' in w and 'NOT used' in w for w in warn)
    assert not np.isnan(out).any()


def test_tissue_report_is_written_for_each_run(emu, monkeypatch):
    import glob
    import json
    _shrink_mask(monkeypatch, 'Vmask', 3)
    seen = {}
    original = N._tissue_too_small

    def spy(label, mask_path, root_RS, diary_file, report):
        r = original(label, mask_path, root_RS, diary_file, report); seen.update(report); return r
    monkeypatch.setattr(N, '_tissue_too_small', spy)
    emu.run('Grandjean', 'Skip', GS=False, Vc=False)
    assert seen['CSF']['voxels'] == 3 and seen['CSF']['used'] is False
    assert seen['WM']['used'] is True and seen['WM']['voxels'] > N.MIN_TISSUE_VOXELS


def test_none_method_copies_the_input_as_residual(emu):
    # post_treatment_method='None' replaces do_not_correct_signal=True: the residual is the input of step 7
    out_none, _, _ = emu.run('None', 'zscore')
    dirs, rs, _ = emu.make_subject()
    raw = emu._load(os.path.join(dirs['proc'], rs + '_space-acpc-func_desc-fMRI_run_inRef.nii.gz'))
    assert out_none is not None and np.allclose(out_none, raw)
    out_flag, _, _ = emu.run('fMRIPrep_style', 'zscore', do_not_correct_signal=True)
    assert np.allclose(out_flag, raw)


def test_post_treatment_method_string_or_list():
    from modalities.fMRI._0_Pipeline_launcher import resolve_post_treatment as R
    assert R('fMRIPrep_style') == (['fMRIPrep_style'], None)          # a string: one method, as before
    assert R('fmriprep_style')[0] == ['fMRIPrep_style']                # case ignored
    assert R(['Grandjean', 'fMRIPrep_style'])[0] == ['Grandjean', 'fMRIPrep_style']
    assert R(None)[0] == R('none')[0] == ['None']
    methods, msg = R(['Grandjean', 'AFNI'], do_not_correct_signal=True)  # deprecated flag still wins
    assert methods == ['None'] and 'deprecated' in msg
    for bad in ('Grandjan', [], ['AFNI', 'afni']):
        with pytest.raises(ValueError):
            R(bad)


def test_gsr_sensitivity_method():
    from modalities.fMRI._0_Pipeline_launcher import resolve_post_treatment as R, post_treatment_dirs as D, \
        step7_method as M
    assert R(['fMRIPrep_style', 'fmriprep_style_gs'])[0] == ['fMRIPrep_style', 'fMRIPrep_style_GS']
    # step 7 runs fMRIPrep_style with the global signal, whatever extract_GS says; the others keep extract_GS
    assert M('fMRIPrep_style_GS', False) == ('fMRIPrep_style', True)
    assert M('fMRIPrep_style', False) == ('fMRIPrep_style', False)
    assert M('AFNI', True) == ('AFNI', True)
    base = ('/s/func/acpc-func/postprocessed_rs', '/s/func/acpc-anat/postprocessed_rs',
            '/s/func/templates/EDNiX/postprocessed_rs')
    assert D(1, 'fMRIPrep_style_GS', *base) == tuple(b + '_fMRIPrep_style_GS' for b in base) + \
        ('Stats_fMRIPrep_style_GS', 'QC_fMRIPrep_style_GS')


def test_first_method_keeps_the_usual_folders():
    from modalities.fMRI._0_Pipeline_launcher import post_treatment_dirs as D
    base = ('/s/func/acpc-func/postprocessed_rs', '/s/func/acpc-anat/postprocessed_rs',
            '/s/func/templates/EDNiX/postprocessed_rs')
    assert D(0, 'Grandjean', *base) == base + ('Stats', 'QC')
    assert D(1, 'fMRIPrep_style', *base) == tuple(b + '_fMRIPrep_style' for b in base) + \
        ('Stats_fMRIPrep_style', 'QC_fMRIPrep_style')


def test_steps_10_11_13_default_to_the_usual_folders():
    import inspect
    from modalities.fMRI import _10_Correl_matrix, _11_Seed_base_many_regionsatlas, _14_fMRI_QC_matrix, _0_Pipeline_launcher as L
    assert inspect.signature(_10_Correl_matrix.correl_matrix).parameters['stats_name'].default == 'Stats'
    assert inspect.signature(_11_Seed_base_many_regionsatlas.SBA).parameters['stats_name'].default == 'Stats'
    p = inspect.signature(_14_fMRI_QC_matrix.fMRI_QC_matrix).parameters
    assert p['stats_name'].default == 'Stats' and p['qc_name'].default == 'QC'
    assert inspect.signature(L.preprocess_fmri).parameters['post_treatment_method'].default == 'fMRIPrep_style'


# ---- aCompCor masks away from grey matter, PCA on uncensored volumes ----------------------------

def test_compcor_mask_keeps_away_from_grey_matter():
    from modalities.fMRI import compcor_masks as C
    shape = (20, 20, 20)
    gm = np.zeros(shape, bool); gm[2:18, 2:18, 2:18] = True; gm[4:16, 4:16, 4:16] = False   # 2-voxel shell
    wm = np.zeros(shape, bool); wm[4:16, 4:16, 4:16] = True                                  # touches the shell
    mask, rep = C.refine(wm, gm, (1.0, 1.0, 1.0), min_distance=2.0)
    assert rep['distance'] == 2.0 and rep['fraction_within_1_voxel_of_gm'] > 0.4
    assert mask.sum() == 10 ** 3                                     # 12^3 cube minus its outer layer
    d = C.distance_to_gm(gm, (1.0, 1.0, 1.0))
    assert d[mask].min() >= 2.0 and not (mask & gm).any()
    # anisotropic voxels: the distance is in in-plane voxels
    assert C.voxel_unit((1.25, 1.25, 1.375)) == 1.25
    # too few voxels: relaxed, then the mask as given
    small = np.zeros(shape, bool); small[4:7, 4:7, 4:7] = True
    m2, r2 = C.refine(small, gm, (1.0, 1.0, 1.0), min_distance=2.0, min_voxels=10)
    assert r2['distance'] is None and m2.sum() == 27
    assert C.candidate_distances(3.0) == [3.0, 2.5, 2.0, 1.5, None]
    for off in (None, 0, 'none', False):
        assert C.resolve(off) is None
        assert C.refine(wm, gm, (1, 1, 1), off)[0].sum() == wm.sum()


def test_acompcor_on_uncensored_volumes_ignores_the_spikes():
    import nibabel as nib, tempfile
    rng = np.random.default_rng(0)
    T, shape = 200, (8, 8, 4)
    from scipy.signal import detrend
    slow = detrend(np.cumsum(rng.normal(size=T))); slow /= slow.std()
    keep = np.ones(T, bool); spikes = rng.choice(T, 20, replace=False); keep[spikes] = False
    spike_ts = np.zeros(T); spike_ts[spikes] = 30 * rng.choice([-1, 1], 20)
    w = rng.normal(1, 0.2, shape)
    data = (w[..., None] * slow + rng.normal(0, 1, shape)[..., None] * spike_ts
            + rng.normal(0, 0.5, shape + (T,)) + 100).astype('f4')
    mpath = os.path.join(tempfile.mkdtemp(), 'm.nii.gz')
    nib.save(nib.Nifti1Image(np.ones(shape, 'u1'), np.eye(4)), mpath)
    all_c, _ = N._acompcor(data, mpath, 1, tr_sec=2.0, hp_cutoff=0.0)
    kept_c, _ = N._acompcor(data, mpath, 1, tr_sec=2.0, hp_cutoff=0.0, keep=keep)
    r_all = abs(np.corrcoef(all_c[keep, 0], slow[keep])[0, 1])
    r_kept = abs(np.corrcoef(kept_c[keep, 0], slow[keep])[0, 1])
    assert r_kept > 0.95 and r_all < 0.5, (r_kept, r_all)
    assert kept_c.shape == (T, 1) and np.all(kept_c[~keep] == 0)


def test_fmriprep_style_writes_the_acompcor_masks_and_report(emu):
    out, _, warn = emu.run('fMRIPrep_style', 'Skip', GS=False, Vc=False)
    assert out is not None, warn
    msgs = [m for c, m in emu.MSG]
    assert any('aCompCor WM mask' in m and 'from grey matter' in m for m in msgs)
    assert any('uncensored volumes' in m for m in msgs)


def test_sba_seed_by_region_name(tmp_path):
    # panda_files_SBA accepts region names: the ID is read from the label file of the species
    from atlases import atlas4func
    lut = tmp_path / 'Atlases_library'
    (lut / 'atlas' / 'Primate' / 'Macaque').mkdir(parents=True)
    code = lut / 'atlas' / 'Primate' / 'Macaque' / 'label_code'
    code.mkdir()
    (code / 'EDNIxCSC_label.txt').write_text('BA_26_29_30\n162 1 2 3 0\nThalamus\n57 4 5 6 0\nPutamen\n164 7 8 9 0\n'
                                             'Posteromedial_cortex_(PMC)\n33 1 1 1 0\nPrefrontal_cortex_(PFC)\n21 1 1 1 0\n'
                                             'Orbitofrontal_cortex_(oFC)\n22 1 1 1 0\n')
    (code / 'EDNIxCSCLR_label.txt').write_text('L_BA_26_29_30\n162 1 2 3 0\nR_BA_26_29_30\n1162 1 2 3 0\n')
    out = atlas4func.setup(str(tmp_path), 'Macaque', 'EDNiX', [['EDNIxCSC'], [2]], 'all',
                           [['EDNIxCSCLR', 3], ['EDNIxCSC', 3], ['EDNIxCSC', 2]],
                           [[162, 1162], [162], ['PFC', 'PMC', 'Thalamus', 'Pulvinar_absent']], '')
    panda = out[-1]
    assert panda[0]['label'].tolist() == [162, 1162]
    assert panda[1]['label'].tolist() == [162]
    assert sorted(panda[2]['label'].tolist()) == [21, 33, 57]          # PFC, PMC, Thalamus; not oFC
    assert atlas4func.seed_name_matches('Prefrontal_cortex_(PFC)', 'Prefrontal_cortex')
    assert not atlas4func.seed_name_matches('Orbitofrontal_cortex_(oFC)', 'FC')
    with pytest.raises(ValueError):
        atlas4func.setup(str(tmp_path), 'Macaque', 'EDNiX', [['EDNIxCSC'], [2]], 'all',
                         [['EDNIxCSC', 2]], [['Pulvinar_typo']], '')


def test_acompcor_prefilter_matches_band(tmp_path):
    """The aCompCor time series are filtered with the analysis band: no power above lp, unchanged at Nyquist."""
    import nibabel as nib
    rng = np.random.default_rng(1)
    n, tr = 400, 0.7
    t = np.arange(n) * tr
    slow = np.sin(2 * np.pi * 0.05 * t)
    fast = np.sin(2 * np.pi * 0.45 * t)                          # respiration-like, above 0.25 Hz
    data = (slow[None, None, None, :] + 3 * fast[None, None, None, :]
            + 0.1 * rng.standard_normal((3, 3, 3, n))).astype(np.float32)
    mpath = str(tmp_path / 'm.nii.gz')
    nib.save(nib.Nifti1Image(np.ones((3, 3, 3), np.uint8), np.eye(4)), mpath)

    ts_hp = N._tissue_timeseries(data, mpath, tr, 0.01)
    ts_bp = N._tissue_timeseries(data, mpath, tr, 0.01, lp_cutoff=0.25)
    f = np.fft.rfftfreq(n, tr)
    p_hp = np.abs(np.fft.rfft(ts_hp, axis=0)) ** 2
    p_bp = np.abs(np.fft.rfft(ts_bp, axis=0)) ** 2
    above = f > 0.3
    assert p_bp[above].sum() / p_bp.sum() < 0.01                   # high frequencies removed
    assert p_hp[above].sum() / p_hp.sum() > 0.5                    # they dominated before
    # first component now follows the in-band signal
    comps, _ = N._acompcor(data, mpath, n_components=1, tr_sec=tr, hp_cutoff=0.01, lp_cutoff=0.25)
    assert abs(np.corrcoef(comps[:, 0], slow)[0, 1]) > 0.9

    # lp at / above Nyquist (TR 2 s, 0.25 Hz): identical to the high-pass only version
    a = N._tissue_timeseries(data, mpath, 2.0, 0.01)
    b = N._tissue_timeseries(data, mpath, 2.0, 0.01, lp_cutoff=0.25)
    np.testing.assert_array_equal(a, b)

    # with censoring: rows of the kept volumes only
    keep = np.ones(n, bool); keep[::7] = False
    assert N._tissue_timeseries(data, mpath, tr, 0.01, keep, 0.25).shape == (int(keep.sum()), 27)
