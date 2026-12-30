"""
paper_figures.py -- every figure of the EDNiX paper, in figure order, drawn from the
results of paper_stats.py (nothing is computed here).

One function per figure, same names as in paper_stats. Multi-panel figures: the
panels are drawn at print size into <PAPER_DIR>/<Figure>/panels/ and laid out, with
their letters, as <PAPER_DIR>/<Figure>/<Figure>.pdf|png (paper_style.compose_images).
Nature widths: 89 / 120 / 183 mm; text 5-7 pt; PDF with TrueType fonts, PNG 600 dpi.

  figure1  atlas surfaces + hierarchy (sunburst)          library/figure1_surfaces.py, atlas_sunburst.py
  figure2  cortical morphometry, level 2                  library/morphometry_figure.py
  figure3  longitudinal morphometry, association cortex   library/longitudinal.py
  figure4  a common profile + datasets, b K_mult, c residual similarity, d sibling hits +
           harmonisation (fig4_maps/paper_panels.py; a: fmri_fingerprints/figure4_panels.py)
  figure5  seed maps, selected vs excluded runs (5a)
  figure6  multimodal profile, Human / Macaque (former Figure XX) library/multimodal_figure.py
  supp18   FDG difference, every pair of datasets          library/multimodal_figure.py
  fdg_pairs (retired) FDG profile similarity between subjects  library/multimodal_figure.py
  supp1-3  pipeline schematics (anat, fMRI, FDG-PET + CT)  library/schematic_*.py
  supp4    acquisition parameters (<= 4, all datasets)    library/acquisition_table.py
  supp5/6  anatomical / functional QC                     library/qc_figures.py
  supp7   head-motion censoring scaled to brain size         library/fd_censoring_figure.py
  supp9    Fig. 3 with primary cortex (both species)  library/longitudinal.py
  supp10   Fig. 3 region by region (trajectories, annual change, leave-one-region-out)  library/longitudinal_regions.py
  supp11   seed maps of all runs (Fig. 5 renders, colour range per dataset)
  supp12    a convergence (F1e), b consensus by dataset (F1c), c region invariance (F5)
  supp13    selection vs variability levels (F20)
  supp14   a proximity rows (F16b), b raw similarity
  supp15   values used / not used by the selection: fingerprints, residual similarity, K vs random halves
           (fig4_maps/paper_panels.supp15_figure)
  supp16    a selection scores (F3), b r with the criterion by arousal state (6c)
  supp17   a SD of run r with the kept map (F9), b QC vs that r (F10)
  state_maps (retired) awake vs anaesthetised: state maps, fingerprints, profile similarity
           (fmri_fingerprints/state_maps_figure.py; maps: Paper/run_selection/state_group_maps.py)
  stable1  Supplementary Table 1, acquisition parameters (library/acquisition_table.py)
fMRI panels: fmri_fingerprints/ (fingerprints.py, profile_stats.py, paper_panels.py,
supp_panels.py), the drawing functions of the former Fig5 pipeline.

Run with the statistics: run_paper.py.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

from Paper.analysis import paper_style as ps
from Paper.analysis import paper_stats as pst

opj = os.path.join


def _panel(section, name, paper_dir=None):
    d = opj(os.path.dirname(pst.out_base(section, paper_dir)), "panels")
    os.makedirs(d, exist_ok=True)
    return opj(d, name)


def _png(path):
    """<path>.png when the panel was written, else None (empty cell)."""
    p = path + ".png"
    return p if os.path.isfile(p) else None


def _try(name, fn, *a, **k):
    """A panel failing leaves an empty cell; the error is printed."""
    try:
        return fn(*a, **k)
    except Exception as e:
        import traceback
        traceback.print_exc()
        print(f"  [{name}] [WARN] panel failed: {e}")
        return None


# ═══════════════════════════════════════════════════════════════════════════
def figure1(res, inp, paper_dir=None):
    """a surfaces of the atlas levels per species (Workbench scenes of the atlas library, rendered by
    library/figure1_surfaces.py), b/c cortical and non-cortical sunbursts + abbreviations (atlas_sunburst)."""
    from Paper.analysis.library import atlas_sunburst as asb
    from Paper.analysis.library import figure1_surfaces as f1s
    base = pst.out_base("figure1", paper_dir)
    parts = opj(os.path.dirname(base), "parts")
    asb.write_sunburst_figures(out_dir=parts, paper_out=opj(parts, "Figure_1bc_sunburst"))
    f1s.figure1(parts, base)
    return base


def figure2(res, inp, paper_dir=None):
    from Paper.analysis.library import morphometry_figure as mf
    d = res["draw"]
    return mf.plot_figure2(d["morpho"], d["regions"], pst.out_base("figure2", paper_dir))


def figure3(res, inp, paper_dir=None):
    from Paper.analysis.library import longitudinal as lg
    base = pst.out_base("figure3", paper_dir)
    return lg.draw_figure3(res["draw"]["stats"], os.path.dirname(base),
                           name=os.path.basename(base))


FIG4_LETTER_DX = (3.0, 1.5)          # letters a-e moved right and up (mm), Clément 2026-11-30
FIG4_A_COLS = "auto"                 # a: dataset radars wrap around the large one, 5 cells per row, 6 or 4 when 5 leaves one
#                                      radar alone on the last row (Clément 2026-12-03); (2026-12-02,
#                                      larger fingerprints; None = former layout, grid on the right of the large radar)


def figure4(res, inp, paper_dir=None):
    """Layout of 2026-12-07 (Clément), three rows drawn at 183 mm, letters drawn in the rows:
    a dataset radars (all vs selected) + b phylogenetic signal on the right; common profile (part of a, left) + c
    residual similarity (right); d held-out split-half test (violins) + e r same / different species, profiles and
    residuals, all runs and selected (former e and f merged)."""
    from Paper.analysis.fig4_maps import paper_panels as pp4
    f = res["draw"]
    ctx, ph, pr = f["ctx"], f["ph"], f["pr"]
    pab, pcd, pde = (_panel("figure4", n, paper_dir) for n in
                     ("ab_datasets_and_phylogenetic_signal", "c_common_profile_and_similarity",
                      "de_heldout_and_species_gap"))
    _try("4ab", pp4.panel_ab, ctx, pr, ph, pab, pr_sel=f.get("pr_sel"))
    _try("4c", pp4.panel_cd, ctx, pr, pcd)
    _try("4de", pp4.panel_de, ctx, f["ho"], f["sib"]["sibling"], f["ss"], pde)
    base = pst.out_base("figure4", paper_dir)
    ps.compose_images([_png(pab), _png(pcd), _png(pde)], base, layout=[[0], [1], [2]], letters="   ")
    return base


def figure5(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    c, d = inp.fmri(), res["draw"]
    cfg, sol = c["cfg"], c["species_of_label"]
    labels = ff.order_labels([b["label"] for b in c["bids_configs"] if b["label"] in sol],
                             sol, c["divergence"])
    p = _panel("figure5", "5a_surface_maps_selected_vs_excluded", paper_dir)
    _try("5", fpp.fig5a_surfaces, p, cfg, d["maps"], d["pics"], d["ranges"], labels, sol,
         tuple(cfg.get("SURFACE_PNG_KEEP") or ("",)), supp_out=None, levels=d.get("levels"))
    base = pst.out_base("figure5", paper_dir)
    ps.compose_images([_png(p)], base, letters=" ")
    return base


def figure6(res, inp, paper_dir=None):
    from Paper.analysis.library import multimodal_figure as mmf
    return mmf.draw_figure6(res["draw"]["stats"], pst.out_base("figure6", paper_dir))


def supp1(res, inp, paper_dir=None):
    from Paper.analysis.library import schematic_anat as sa
    return sa.make(pst.out_base("supp1", paper_dir))


def supp2(res, inp, paper_dir=None):
    from Paper.analysis.library import schematic_func as sfu
    return sfu.make(pst.out_base("supp2", paper_dir))


def supp3(res, inp, paper_dir=None):
    from Paper.analysis.library import schematic_pet_ct as spc
    return spc.make(pst.out_base("supp3", paper_dir))


def supp4(res, inp, paper_dir=None):
    from Paper.analysis.library import acquisition_table as acq
    return acq.plot_acquisition(res["draw"]["runs"], res["draw"]["chosen"],
                                pst.out_base("supp4", paper_dir))


def supp5(res, inp, paper_dir=None):
    from Paper.analysis.library import qc_figures as qf
    return qf.plot_supp4(res["draw"]["df"], pst.out_base("supp5", paper_dir))


def supp6(res, inp, paper_dir=None):
    from Paper.analysis.library import qc_figures as qf
    return qf.plot_supp5(res["draw"]["df"], pst.out_base("supp6", paper_dir))


def supp9(res, inp, paper_dir=None):
    from Paper.analysis.library import longitudinal as lg
    base = pst.out_base("supp9", paper_dir)
    return lg.draw_figure3(res["draw"]["stats"], os.path.dirname(base),
                           name=os.path.basename(base))


def supp10(res, inp, paper_dir=None):
    from Paper.analysis.library import longitudinal_regions as lr
    return lr.draw_regions(res["draw"]["stats"], pst.out_base("supp10", paper_dir))


def supp12(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    c = inp.fmri()
    cfg, ss = c["cfg"], c["ss"]
    pa, pb, pc = (_panel("supp12", n, paper_dir) for n in
                  ("a_F1e_convergence", "b_F1c_consensus_by_dataset", "c_F5_region_invariance"))
    if c.get("conv_df") is not None and not c["conv_df"].empty:
        _try("S7a", fsp.f1e_convergence, c["conv_df"], pa)
    _try("S7b", fsp.f1c_consensus_by_dataset, c["ana_species_profiles"], c["common"],
         c["species_of_label"], cfg["VALUE_COL"], cfg["ZSCORE"], pb)
    _try("S7c", fsp.f5_region_invariance, ss["invariance"], ss["common"], ss["region_mask"], pc)
    base = pst.out_base("supp12", paper_dir)
    ps.compose_images([_png(pa), _png(pb), _png(pc)], base, layout=[[0, 1], [2]])
    return base


def supp11(res, inp, paper_dir=None):
    """Group seed maps of all runs of every dataset (Clément 2026-12-07)."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    c, d = inp.fmri(), res["draw"]
    cfg, sol = c["cfg"], c["species_of_label"]
    labels = ff.order_labels([b["label"] for b in c["bids_configs"] if b["label"] in sol], sol, c["divergence"])
    p = _panel("supp11", "all_runs_seed_maps", paper_dir)
    _try("all-runs maps", fpp.all_runs_surfaces, p, cfg, d["maps"], d["pics"], d["ranges"], labels, sol,
         tuple(cfg.get("SURFACE_PNG_KEEP") or ("",)), levels=d.get("levels"))
    base = pst.out_base("supp11", paper_dir)
    ps.compose_images([_png(p)], base, letters=" ")
    return base


def supp16(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    c, d = inp.fmri(), res["draw"]
    pa, pb = (_panel("supp16", n, paper_dir) for n in
              ("a_F3_score_distributions", "b_6c_arousal_state_F8b"))
    _try("S8a", fsp.f3_score_distributions, c["sel"]["rankings"], c["selections"], pa)
    if not d["d"].empty:
        _try("S8b", ff.plot_f8b_by_state, d["d"], d["tests"], pb + ".png", paper=True)
    base = pst.out_base("supp16", paper_dir)
    ps.compose_images([_png(pa), _png(pb)], base, layout=[[0], [1]])
    return base


def supp14(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    from Paper.analysis.fig4_maps import paper_panels as pp4
    c, f = inp.fmri(), inp.fig4()
    pr = f["pr"]
    pa, pb = (_panel("supp14", n, paper_dir) for n in ("a_proximity_rows", "b_raw_similarity"))
    _try("S12a", fsp.f16b_proximity_rows, pr["D"], pr["dist"], c["species_of_label"],
         res["draw"]["sibling"], pa, show_p=False)
    _try("S12b", pp4.supp14_matrix, f["ctx"], pr, pb)
    base = pst.out_base("supp14", paper_dir)
    ps.compose_images([_png(pa), _png(pb)], base, layout=[[0, 1]], letters="ab")
    return base


def supp15(res, inp, paper_dir=None):
    """Values used (A) / not used (B) by the selection score: fingerprints, residual similarity, K and gaps vs
    random halves (fig4_maps/paper_panels.supp15_figure, one figure with its letters) + legend text."""
    from Paper.analysis.fig4_maps import paper_panels as pp4
    v, ctx = res["draw"]["halves"], inp.fig4()["ctx"]
    base = pst.out_base("supp15", paper_dir)
    p = _panel("supp15", "abc_value_halves", paper_dir)
    if not _try("S15", pp4.supp15_figure, ctx, v, p):
        return None
    ps.compose_images([_png(p)], base, letters=" ")
    with open(base + "_legend.txt", "w", encoding="utf-8") as fh:
        fh.write(pp4.supp15_legend(ctx, v) + "\n")
    return base


def supp13(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    c, d = inp.fmri(), res["draw"]
    p = _panel("supp13", "F20_variability_levels", paper_dir)
    if d and not d["vt"].empty:
        _try("S13", fsp.f20_variability_levels, d["vt"], d["vdraws"], c["species_of_label"], p)
    base = pst.out_base("supp13", paper_dir)
    ps.compose_images([_png(p)], base, letters=" ")
    return base


def supp17(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    c, d = inp.fmri(), res["draw"]
    pa, pb = (_panel("supp17", n, paper_dir) for n in
              ("a_F9_run_distance_sd", "b_F10_qc_vs_distance"))
    if d.get("dist") is not None and not d["dist"].empty:
        _try("S11a", fsp.f9_run_distance_sd, d["dist"], pa)
    if d.get("meta") is not None and not d["meta"].empty:
        _try("S11b", fsp.f10_qc_vs_distance, d["meta"], pb, alpha=c["cfg"]["QC_META_ALPHA"])
    base = pst.out_base("supp17", paper_dir)
    ps.compose_images([_png(pa), _png(pb)], base, layout=[[0, 1]])
    return base


def supp18(res, inp, paper_dir=None):
    from Paper.analysis.library import multimodal_figure as mmf
    return mmf.draw_supp_pair_differences(res["draw"]["pairs"], pst.out_base("supp18", paper_dir))


def fdg_pairs(res, inp, paper_dir=None):
    from Paper.analysis.library import multimodal_figure as mmf
    return mmf.draw_supp_pairs(res["draw"]["pet"], pst.out_base("fdg_pairs", paper_dir))


def supp7(res, inp, paper_dir=None):
    from Paper.analysis.library import fd_censoring_figure as fdf
    d = res.get("draw") or {}
    if d.get("df") is None or d["df"].empty:
        print("  [supp7] no FD file found: figure skipped")
        return None
    return fdf.plot_supp7(d["df"], d["fd_pct"], pst.out_base("supp7", paper_dir))


def state_maps(res, inp, paper_dir=None):
    from Paper.analysis.fmri_fingerprints import state_maps_figure as smf
    if not res.get("draw"):
        return None
    c = inp.fmri()
    return smf.draw(res["draw"]["stats"], c["common"], c["order"], c["region_mask"],
                    pst.out_base("state_maps", paper_dir), pct=res["draw"]["pct"])


def stable1(res, inp, paper_dir=None):
    from Paper.analysis.library import acquisition_table as acq
    return acq.plot_table(res["draw"]["summary"], pst.out_base("stable1", paper_dir))


def run(results, inputs, paper_dir=None):
    """Draw every figure of `results` (output of paper_stats.run)."""
    out = {}
    for s in pst.SECTIONS + pst.RETIRED:
        if s not in results:
            continue
        print(f"\n{'=' * 70}\n  figure: {pst.FOLDER[s]}\n{'=' * 70}")
        out[s] = _try(s, globals()[s], results[s], inputs, paper_dir)
    return out
