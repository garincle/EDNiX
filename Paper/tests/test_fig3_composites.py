"""Fig. 3 a-f composites (library/longitudinal.py): primary / association cortex per species."""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip('statsmodels')
from Paper.analysis.library import longitudinal as LG


def _morph():
    rows = []
    for sub in ('a', 'b'):
        for ses in ('1', '2'):
            for i, reg in enumerate(LG.PRIMARY_REGIONS + LG.ASSOCIATION_REGIONS + ['Extra_striate_Cx']):
                for hemi in ('left', 'right'):
                    rows.append(dict(subject=sub, session=ses, region=reg, hemisphere=hemi, atlas_level=3,
                                     surface_area_mm2=100.0 * (i + 1), volume_mm3=10.0 * (i + 1),
                                     thickness_mm=1.0 + i))
            rows.append(dict(subject=sub, session=ses, region='Isocortex', hemisphere='left',
                             atlas_level=1, surface_area_mm2=1e4, volume_mm3=1e3, thickness_mm=2.0))
    df = pd.DataFrame(rows)
    return {k: df[['subject', 'session', 'region', 'hemisphere', 'atlas_level', c]]
            for k, c in (('surface', 'surface_area_mm2'), ('volume', 'volume_mm3'),
                         ('thickness', 'thickness_mm'))}


def test_sum_and_weighted_thickness():
    m = _morph()
    s, info = LG.composite_region_rows(m, 'surface', 'Primary')
    assert info['level'] == 3 and info['hemisphere'] == 'left' and not info['missing']
    assert info['matched'] == LG.PRIMARY_REGIONS                 # not Extra_striate_Cx
    assert np.allclose(s['surface_area_mm2'], 100 + 200 + 300 + 400)
    t, info = LG.composite_region_rows(m, 'thickness', 'Association')
    w = np.array([500., 600.]); x = np.array([5., 6.])
    assert info['weighting'] == 'surface-weighted mean'
    assert np.allclose(t['thickness_mm'], (w * x).sum() / w.sum())
    assert set(t['region']) == {'Association'} and len(t) == 4


def test_incomplete_session_dropped():
    m = _morph()
    m['volume'] = m['volume'][~((m['volume'].subject == 'a') & (m['volume'].session == '2')
                                & (m['volume'].region == 'PFC'))]
    v, _ = LG.composite_region_rows(m, 'volume', 'Association')
    assert len(v) == 3


def test_main_and_supp_sets_are_complementary():
    for sp in ('Human', 'Macaque'):
        assert {LG.FIG3_MAIN_REGIONS[sp], LG.FIG3_SUPP_REGIONS[sp]} == {'Primary', 'Association'}


def _long_morph(driver=None, n_sub=12, n_ses=4, seed=0):
    """Left level-3 regions, linear % change per year: association -2 %/yr, primary 0,
    except `driver` (a primary region) at -6 %/yr."""
    rng = np.random.default_rng(seed)
    rows, ages = [], []
    for i in range(n_sub):
        base = rng.normal(1000, 50)
        for s in range(1, n_ses + 1):
            age = 60 + 2 * i + s
            ages.append(dict(subject=str(i), session=str(s), age=age))
            for reg in LG.PRIMARY_REGIONS + LG.ASSOCIATION_REGIONS:
                r = -0.02 if reg in LG.ASSOCIATION_REGIONS else (-0.06 if reg == driver else 0.0)
                v = base * np.exp(r * (age - 60)) * rng.normal(1, 0.002)
                rows.append(dict(subject=str(i), session=str(s), region=reg, hemisphere='left',
                                 atlas_level=3, surface_area_mm2=v))
    return {'surface': pd.DataFrame(rows)}, pd.DataFrame(ages)


def test_region_stats_annual_change_and_loro():
    from Paper.analysis.library import longitudinal_regions as LR
    morph, age = _long_morph(driver='Striate_Cx')
    st = LR.region_stats([('Human', morph, age, 'age', 'Human')],
                         modalities=[LG.FIG3_MODALITIES[0]])
    t = st['table'].set_index('estimate')
    assert t.loc['PFC', 'pct_per_year'] == pytest.approx(100 * np.expm1(-0.02), abs=0.1)
    assert t.loc['Striate_Cx', 'pct_per_year'] == pytest.approx(100 * np.expm1(-0.06), abs=0.1)
    assert abs(t.loc['Primary without Striate_Cx', 'pct_per_year']) < 0.1      # driver removed
    assert t.loc['Primary', 'pct_per_year'] < -0.5                        # driven by V1
    assert any('OVERLAP' in l for l in st['lines'])
    assert any('sign change without' in l and 'Striate (V1)' in l for l in st['lines'])
    assert 'Association without PFC' not in t.index      # 1 region left = PPC alone


def test_bic_curve_choice():
    from Statistics.Group_fMRI.EDNiX_longitudinal import fit_gamm
    rng = np.random.default_rng(3)
    rows = []
    for i in range(10):                        # small sample, as BIDS_Park
        b = rng.normal(0, 1)
        for s in range(2):
            age = 20 + 7 * i + 3 * s
            rows.append(dict(subject=str(i), age=age, lin=b + 0.05 * age + rng.normal(0, .3),
                             quad=b + 0.004 * (age - 50) ** 2 + rng.normal(0, .3)))
    df = pd.DataFrame(rows)
    assert fit_gamm(df, 'lin', 'age', spline_df='bic')['edf'] == 1
    assert fit_gamm(df, 'quad', 'age', spline_df='bic')['edf'] >= 2
    assert fit_gamm(df, 'lin', 'age')['edf'] == 4                     # former default kept


def test_fit_lme_boundary_fallback():
    """Subject variance ~0 (statsmodels singular): exact ML fallback gives the OLS slope."""
    from Statistics.Group_fMRI.EDNiX_longitudinal import fit_lme
    rng = np.random.default_rng(5)
    rows = [dict(subject=str(i), age=20 + 7 * i + 3 * s,
                 y=0.01 * (20 + 7 * i + 3 * s) + rng.normal(0, 0.05))
            for i in range(10) for s in range(2)]
    df = pd.DataFrame(rows)
    r = fit_lme(df, 'y', 'age')
    ols = np.polyfit(df['age'], df['y'], 1)[0]
    assert r and r['slope_per_unit'] == pytest.approx(ols, rel=0.05)


def test_curve_needs_sessions_within_subject():
    """2026-12-07: with ~2 sessions per subject a curved age term is fitted from differences
    between subjects (age-cohort confound): curve_min_sessions makes the curve linear; with
    enough sessions per subject the BIC choice is unchanged."""
    from Statistics.Group_fMRI.EDNiX_longitudinal import fit_gamm
    rng = np.random.default_rng(5)
    two, many = [], []
    for i in range(10):
        b = rng.normal(0, 1)
        for s in range(2):                      # subject-level offsets that look like a wiggle
            age = 85 + 1.2 * i + 0.5 * s
            two.append(dict(subject=str(i), age=age,
                            y=b + np.sin(age) + rng.normal(0, .05)))
        for s in range(6):
            age = 2.5 + 0.1 * i + 0.5 * s
            many.append(dict(subject=str(i), age=age,
                             y=b + 0.8 * (age - 4) ** 2 + rng.normal(0, .05)))
    g = fit_gamm(pd.DataFrame(two), 'y', 'age', spline_df='bic', curve_min_sessions=3)
    assert g['edf'] == 1 and g['curve_capped'] and 'linear: median 2' in g['method']
    g = fit_gamm(pd.DataFrame(many), 'y', 'age', spline_df='bic', curve_min_sessions=3)
    assert g['edf'] >= 2 and not g['curve_capped']
