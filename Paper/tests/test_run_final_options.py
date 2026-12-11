"""run_final.py --root-suffix / --paper-name (2026-12-11): figures of an existing selection of another tag into a new
paper folder, never over an existing one."""
import os

import pytest


def test_root_suffix_and_paper_name(tmp_path, monkeypatch):
    from Paper.run_selection import run_final as rf
    from Paper.analysis import paper_data as pdat
    monkeypatch.setattr(pdat, "FIGURES_ROOT", str(tmp_path))
    for k in ("FMRI_SELECTION_ROOT", "PAPER_DIR"):            # configure() sets them: restored after the test
        monkeypatch.setattr(pdat, k, getattr(pdat, k))
    for d in (rf.cfg.SELECTION_CONFIG, rf.cfg.CONTROL_SELECTION_CONFIG):
        monkeypatch.setattr(rf.cfg, "SELECTION_CONFIG" if d is rf.cfg.SELECTION_CONFIG else "CONTROL_SELECTION_CONFIG",
                            dict(d))
    tag, root, paper_dir = rf.configure(0.5, "acompcor", "Paper_x")
    assert tag == "final50" and root == f"{rf.BASE_ROOT}_final50_acompcor"
    assert paper_dir == os.path.join(str(tmp_path), "Paper_x") and pdat.FMRI_SELECTION_ROOT == root
    tag, root, paper_dir = rf.configure(0.8)
    assert root == f"{rf.BASE_ROOT}_final80" and paper_dir.endswith("Paper_final80")
    os.makedirs(tmp_path / "Paper_old")
    with pytest.raises(SystemExit, match="already exists"):
        rf.main(["0.5", "paper", "--root-suffix", "acompcor", "--paper-name", "Paper_old"])
