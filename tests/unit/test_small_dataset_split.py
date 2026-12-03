from Statistics.Group_fMRI.run_selection import consensus as fa


def test_n_keep_for_rules():
    assert fa.n_keep_for(10, 13, split="floor") == 6
    assert fa.n_keep_for(10, 13, split="ceil") == 7
    assert fa.n_keep_for(10, 13, split=False) == 10          # any other value: former rule
    assert fa.n_keep_for(10, 25, split="floor") == 10      # >= 2 x N: unchanged
    assert fa.n_keep_for(10, 20, split="floor") == 10
    assert fa.n_keep_for(10, 19, split="floor") == 9
    assert fa.n_keep_for(10, 1, split="floor") == 1


def test_default_is_former_rule():
    old = fa.SMALL_DATASET_SPLIT
    try:
        fa.SMALL_DATASET_SPLIT = None
        assert fa.n_keep_for(10, 13) == 10
        assert fa.n_keep_for(10, 4) == 4
    finally:
        fa.SMALL_DATASET_SPLIT = old
