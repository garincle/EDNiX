"""Night run of the paper for one INVARIANCE_VALUE: run selection, then EVERY figure
(Fig. 1-6, Supp. Fig. 1-18 except 8, Supp. Table 1) on that selection.

    python Paper/run_selection/run_final.py 0.8          # select -> paper
    python Paper/run_selection/run_final.py 0.8 paper    # figures only (selection exists)
    steps: select | paper | all (default)

    # figures only, on an existing selection of another tag, into a NEW paper folder (2026-12-11):
    python Paper/run_selection/run_final.py 0.5 paper --root-suffix acompcor \
        --paper-name Paper_final50_acompcor_20261211_supp15
  --root-suffix S   selection root <OUTPUT_ROOT>_final<XX>_S (the roots of rerun_func_motion_then_paper.py --tag S)
  --paper-name N    paper folder <FIGURES_ROOT>/N instead of Paper_final<XX>; refused if it already exists
                    (an earlier paper run is never overwritten)

  select  run selection (main + common-target control) into NEW roots
              <OUTPUT_ROOT of config_ednix>_final<XX>[_control_common_target]
          (XX = 100 x INVARIANCE_VALUE; the reference OUTPUT_ROOT is not touched)
  paper   every section of the paper (paper_stats.SECTIONS, Figure 1 first) on that root
              -> <FIGURES_ROOT>/Paper_final<XX>/<Figure>/  (Supp. Fig. 8, FreeSurfer, is
              validation/supp_freesurfer_comparison.py, not part of this run)

Only the two configuration dicts of config_ednix are changed (INVARIANCE_VALUE and
OUTPUT_ROOT), before any module reads them; nothing else differs from launcher.py.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from Paper.run_selection import config_ednix as cfg  # noqa: E402

BASE_ROOT = cfg.SELECTION_CONFIG["OUTPUT_ROOT"]


def configure(inv, root_suffix=None, paper_name=None):
    """Point the selection and the paper at the root of this invariance value (root_suffix: root of another tag,
    paper_name: other paper folder name)."""
    if not 0 < inv <= 1:
        raise SystemExit(f"INVARIANCE_VALUE must be in (0, 1], got {inv}")
    tag = f"final{int(round(100 * inv))}"
    root = f"{BASE_ROOT}_{tag}" + (f"_{root_suffix}" if root_suffix else "")
    cfg.SELECTION_CONFIG.update(INVARIANCE_VALUE=inv, OUTPUT_ROOT=root)
    cfg.CONTROL_SELECTION_CONFIG.update(INVARIANCE_VALUE=inv,
                                        OUTPUT_ROOT=root + "_control_common_target")
    from Paper.analysis import paper_data as pdat
    pdat.FMRI_SELECTION_ROOT = root
    paper_dir = os.path.join(pdat.FIGURES_ROOT, paper_name or f"Paper_{tag}")
    pdat.PAPER_DIR = paper_dir
    return tag, root, paper_dir


def select(root):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection.selection import run_selection
    qc = cfg.load_qc_by_label()
    run_selection(sri, cfg.BIDS_CONFIGS, config=cfg.SELECTION_CONFIG, df_qc_by_label=qc)
    regions = cfg.read_common_regions(root)
    if regions is None:
        print("  [CONTROL] no common_regions.xlsx from the main run -- control skipped")
        return
    run_selection(sri, cfg.BIDS_CONFIGS,
                  config=dict(cfg.CONTROL_SELECTION_CONFIG, COMMON_REGIONS_OVERRIDE=regions),
                  df_qc_by_label=qc)


def paper(root, paper_dir):
    from Paper.analysis import paper_stats as pst
    from Paper.analysis import run_paper
    run_paper.main(pst.SECTIONS, fmri_root=root, paper_dir=paper_dir)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("invariance", type=float)
    ap.add_argument("step", nargs="?", default="all", choices=("select", "paper", "all"))
    ap.add_argument("--root-suffix", default=None, help="selection root <OUTPUT_ROOT>_final<XX>_<suffix>")
    ap.add_argument("--paper-name", default=None, help="paper folder name under FIGURES_ROOT (must not exist)")
    a = ap.parse_args(argv)
    tag, root, paper_dir = configure(a.invariance, a.root_suffix, a.paper_name)
    if a.paper_name and a.step in ("paper", "all") and os.path.exists(paper_dir):
        raise SystemExit(f"{paper_dir} already exists: choose another --paper-name (nothing is overwritten)")
    print(f"INVARIANCE_VALUE = {a.invariance}; selection {root}; paper {paper_dir}; "
          f"step {a.step}", flush=True)
    steps = (("select", lambda: select(root)), ("paper", lambda: paper(root, paper_dir)))
    for name, fn in steps:
        if a.step not in (name, "all"):
            continue
        if name != "select" and not os.path.isdir(os.path.join(root, "07_state")):
            raise SystemExit(f"{root}: no 07_state -- run the 'select' step first")
        t0 = time.time()
        print(f"\n=== {name} ===", flush=True)
        fn()
        print(f"=== {name} done ({(time.time() - t0) / 3600:.1f} h)", flush=True)


if __name__ == "__main__":
    main()
