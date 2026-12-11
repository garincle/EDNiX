"""Supp. Fig. 16b (F8b by arousal state, paper=True): above each state of a dataset holding both states, its runs
among the runs kept by the selection (k / n kept) instead of the 'ns' bracket (Clément 2026-12-11)."""
import numpy as np
import pandas as pd


def _data():
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    rng = np.random.default_rng(0)
    rows = []
    for lab, sp, states in (("Marmoset_Hori", "Marmoset", (ff.AWAKE, ff.ANESTH)), ("Mouse", "Mouse", (ff.AWAKE, ff.ANESTH)),
                            ("Rat", "Rat", (ff.ANESTH,))):
        for st in states:
            for i in range(15):
                rows.append(dict(label=lab, species=sp, state_class=st, pearson_r=rng.uniform(0, 1)))
    d = pd.DataFrame(rows)
    d["is_kept"] = False
    for lab, (ka, kn) in (("Marmoset_Hori", (6, 4)), ("Mouse", (3, 7)), ("Rat", (0, 10))):
        for st, k in ((ff.AWAKE, ka), (ff.ANESTH, kn)):
            idx = d.index[(d.label == lab) & (d.state_class == st)][:k]
            d.loc[idx, "is_kept"] = True
    return d, {"Marmoset_Hori": dict(p_subject=0.4), "Mouse": dict(p_subject=0.6)}


def test_kept_counts_replace_bracket(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    texts = []
    monkeypatch.setattr(fa, "save_paper", lambda fig, out: texts.extend(t.get_text() for t in fig.axes[0].texts))
    d, tests = _data()
    ff.plot_f8b_by_state(d, tests, str(tmp_path / "f8b"), paper=True)
    assert sorted(texts) == sorted(["6/10", "4/10", "3/10", "7/10"])
    assert not any("ns" in t or "*" in t for t in texts)
    plt.close("all")
