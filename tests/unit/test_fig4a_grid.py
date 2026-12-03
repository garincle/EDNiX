from Paper.analysis.fmri_fingerprints.figure4_panels import _auto_wrap_cols, _wrap_cells


def test_no_radar_alone_on_last_row():
    for n in range(3, 25):
        c = _auto_wrap_cols(n)
        cells, _ = _wrap_cells(n, c)
        last = cells[n - 1][0]
        alone = last >= 2 and sum(1 for i, _ in cells[:n] if i == last) == 1
        assert not alone or c == 5, (n, c)


def test_twelve_datasets_use_six_columns():
    assert _auto_wrap_cols(12) == 6
    assert _auto_wrap_cols(11) == 5
