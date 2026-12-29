"""
paper_stats.py -- every statistic of the EDNiX paper, in figure order.

One function per figure. Each one computes the numbers of its figure, writes them to
<PAPER_DIR>/<Figure>/<Figure>_stats.xlsx (one sheet per table) and _stats.txt (result
lines), and returns them with what paper_figures.py needs to draw the figure.

  figure1   atlas hierarchy                 no statistic
  figure2   cortical morphometry, level 2   per species median, IQR, n subjects
  figure3   longitudinal morphometry        spline LMM, linear LME (association cortex, both
                                            species); association vs primary, Human g-i (former
                                            Supp. Fig. 11) and Macaque j-l
  figure4   retrosplenial fingerprint       one message: a profile shared by mammals, departures
            (3D group maps, fig4_maps)         that follow the phylogeny, reproducible across sites
                                            a  r of every dataset with the LOSO consensus
                                            b  K_mult of the all-runs maps, exact P (7! perm.)
                                            c  residual dataset x dataset similarity
                                            d  sibling hits vs label shuffles; amplitude ratio
                                               same / between species, selected vs random
  figure5   seed maps after selection       runs kept / not kept per dataset, colour ranges
  figure6   multimodal profile (PET, FC,    a-b bratio of 2 human + 1 macaque FDG datasets, each human
            morphometry), Human / Macaque      dataset vs macaque (permutation, BH-FDR); c agreement of the
                                               human datasets (r, CCC, noise ceiling, pair classes);
                                               d z-scored profiles, cross-species / cross-modal r
  supp1-3   pipeline schematics (anat MRI,  no statistic
            fMRI, FDG-PET with the CT path)
  supp4     acquisition parameters          the <= 4 parameters reported for every fMRI dataset
  supp5     anatomical QC                   per dataset summary of every panel
  supp6     functional QC                   per dataset summary of every panel
  supp7     head-motion censoring scaled    per dataset: FD (Power) in % of the brain radius, % censored
            to brain size (2026-12-02)         at strict / medium / loose, runs excluded at loose
  (supp8    FreeSurfer vs EDNiX, human      validation/supp_freesurfer_comparison.py, not here)
  supp9     Fig. 3 with primary cortex      spline LMM, linear LME, both species (Fig. 3 a-f
                                            shows association cortex)
  supp10    Fig. 3 region by region         annual change (log LMM) of every region, every
                                            composite and every leave-one-region-out composite
  supp11    seed maps of all runs           per dataset: n runs, colour range (renders of Figure 5)
            (Clément 2026-12-07)
  supp12    behaviour of the selection      convergence, consensus by dataset, invariance
  supp13    selection vs variability levels animal / session gaps vs random subsets
  supp14    proximity of the datasets       sibling rank of every dataset, raw similarity
                                            (all-runs 3D maps); K with the datasets as tips in
                                            the tables only
  supp15    values used / not used by the   per half (A: values of the selection score, the INVARIANCE_VALUE
            selection (Clément 2026-12-11)     most invariant across species; B: the others): species
                                               fingerprints, dataset similarity, K_mult (exact P), same /
                                               between species gap; vs random partitions of the values
  supp16    scores and arousal state        selection scores; r with the criterion by state;
                                            units kept per state
  supp17    run dispersion and QC           SD of r with the kept map; QC meta-analysis
  supp18    FDG difference, every pair of   difference of the group means a - b and region-wise test
            datasets (Clément 2026-12-02)      (BH-FDR within pair): each human - each macaque, and the
                                               two datasets of each species
  (retired 2026-11-29, not in SECTIONS, runnable by name:)
  fdg_pairs FDG profile similarity          pairs of subjects by class, label-permutation test
            (former supp15, renamed 2026-12-02 when supp15, now supp18, became the pair differences)
  state_maps awake vs anaesthetised         per state (datasets with both): n runs / animals,
                                            r between state profiles, animal-pair r (descriptive)
  stable1   acquisition parameters          per dataset: n, field, scanner, TR, TE, flip, voxel,
                                            volumes, duration, arousal state; implausible TRs flagged

fMRI statistics (figure4, figure5, supp11-supp17) read only the saved run selection
(Statistics/Group_fMRI/run_selection, <FMRI_SELECTION_ROOT>/07_state), with the settings
of fmri_fingerprints/settings.py: the functions and the settings are those of the former
Fig5 pipeline (sensitivity_analysis/fmri_selection/exploration_pipeline.py), so every
number is the one that pipeline wrote (checked on synthetic data: validation/).

    python paper_stats.py                  # every figure
    python paper_stats.py figure4 supp14   # some figures
Everything (statistics and figures): run_paper.py.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, '/home/cgarin/PycharmProjects/EDNiX/')

from Paper.analysis import paper_data as pdat

opj = os.path.join

# Figure 4 (2026-11-29): random draws of the size controls (selected vs random runs) and
# the maps behind panels a-c ('all' = all-runs 3D maps, as the K of b; 'selected' = kept)
FIG4_DRAWS = 100
FIG4_AMP_DRAWS = 1000
FIG4_HELDOUT_SPLITS = 50
FIG4_HELDOUT_DRAWS = 200
FIG4_PROFILES = "all"
# Supp. Fig. 15 (Clément 2026-12-11): random partitions of the profile values into halves of the sizes of the
# values used / not used by the selection
SUPP15_RANDOM_HALVES = 1000

# Order of the supplementary figures (Clément 2026-12-07): head-motion censoring right after the functional QC
# (supp7, was supp16); FreeSurfer = Supp. 8 (standalone script); supp11 = NEW seed maps of all runs.
SECTIONS = ("figure1", "figure2", "figure3", "figure4", "figure5", "figure6", "supp1", "supp2",
            "supp3", "supp4", "supp5", "supp6", "supp7", "supp9", "supp10", "supp11", "supp12", "supp13",
            "supp14", "supp15", "supp16", "supp17", "supp18", "stable1")
# Removed from the paper on 2026-11-29 (Clément); still runnable by name: run(("fdg_pairs",))
RETIRED = ("fdg_pairs", "state_maps")
FOLDER = dict(figure1="Figure_1", figure2="Figure_2", figure3="Figure_3",
              figure4="Figure_4", figure5="Figure_5", figure6="Figure_6", supp1="Supp_Fig_01",
              supp2="Supp_Fig_02", supp3="Supp_Fig_03", supp4="Supp_Fig_04",
              supp5="Supp_Fig_05",
              supp6="Supp_Fig_06", supp7="Supp_Fig_07", supp9="Supp_Fig_09", supp10="Supp_Fig_10",
              supp11="Supp_Fig_11", supp12="Supp_Fig_12", supp13="Supp_Fig_13", supp14="Supp_Fig_14",
              supp15="Supp_Fig_15", supp16="Supp_Fig_16", supp17="Supp_Fig_17", supp18="Supp_Fig_18",
              state_maps="Supp_Fig_awake_anaesthetised_retired",
              fdg_pairs="Supp_Fig_FDG_pair_similarity_retired",
              stable1="Supp_Table_01")


def out_base(section, paper_dir=None):
    """<PAPER_DIR>/<Figure>/<Figure>: path of a figure without extension."""
    name = FOLDER[section]
    return opj(paper_dir or pdat.PAPER_DIR, name, name)


# ═══════════════════════════════════════════════════════════════════════════
# Inputs, loaded once and shared by the sections
# ═══════════════════════════════════════════════════════════════════════════
class Inputs:
    """Lazy loader: each input is read the first time a section asks for it.
    fmri_root: folder of the run selection (07_state inside)."""

    def __init__(self, fmri_root=None, refresh=False):
        self.fmri_root = fmri_root or pdat.FMRI_SELECTION_ROOT
        self.refresh = refresh
        self._cache = {}

    def _get(self, key, fn):
        if key not in self._cache:
            self._cache[key] = fn()
        return self._cache[key]

    def morphometry(self):
        from Paper.analysis.library import morphometry_figure as mf

        def load():
            regions = pdat.CORTICAL_REGIONS[mf.LEVEL]
            morpho = pdat.load_morphometry(level=mf.LEVEL, refresh=self.refresh)
            morpho = {m: pdat.select_regions(df, regions) if not df.empty else df
                      for m, df in morpho.items()}
            return morpho, regions
        return self._get("morphometry", load)

    def figure3_rows(self):
        from Paper.analysis.library import longitudinal as lg
        return self._get("figure3_rows", lg.load_figure3_data)

    def longitudinal_ablation(self):
        from Paper.analysis.library import longitudinal_ablation as la
        return self._get("longitudinal_ablation", la.load_ablation_data)

    def human_park(self):
        from Paper.analysis.library import human_assoc_primary as hap
        return self._get("human_park", hap.load_supp6_data)

    def qc(self, kind):
        from Paper.analysis.library import qc_figures as qf
        if kind == "anat":
            return self._get("qc_anat", lambda: qf.add_subcortical_snr(
                pdat.load_qc(pdat.ANAT_DATASETS, 'qc_anat', refresh=self.refresh)))
        return self._get("qc_func", lambda: qf.add_fd_pct_r(
            pdat.load_qc(pdat.FUNC_DATASETS, 'qc_func', refresh=self.refresh)))

    def acquisition(self):
        from Paper.analysis.library import acquisition_table as acq
        return self._get("acquisition", lambda: acq.load(refresh=self.refresh))

    def multimodal(self):
        from Paper.analysis.library import multimodal_figure as mmf
        return self._get("multimodal", lambda: mmf.figure6_stats(fmri=self.fmri))

    def fmri(self):
        """Saved selection + shared objects (fmri_fingerprints.context) + the group
        fingerprints used by Figure 4 and Supp. 12 (fmri_group)."""
        def load():
            from Paper.analysis.fmri_fingerprints import context
            c = context.prepare(context.load_state(self.fmri_root))
            c.update(fmri_group(c))
            return c
        return self._get("fmri", load)

    def fig4(self):
        """Figure 4 / Supp. 14 analyses on the 3D group maps of the selection
        (fig4_maps): phylogenetic signal of the all-runs maps, dataset profiles,
        K with the datasets as tips, sibling test, amplitude harmonisation, held-out
        split-half test of the selection (run vectors)."""
        def load():
            from Paper.analysis.fig4_maps import analyses as fa4
            c = self.fmri()
            n = FIG4_DRAWS
            ctx = fa4.Context(c, n_bins=1)
            ph = fa4.phylogeny(ctx, n)
            return dict(ctx=ctx, ph=ph, pr=fa4.profiles(ctx, ph, FIG4_PROFILES), ss=fa4.site_similarity(ctx, ph),
                        pr_sel=fa4.profiles(ctx, ph, "selected"),
                        dk=fa4.dataset_leaf_k(ctx, ph), sib=fa4.siblings(ctx, ph),
                        am=fa4.amplitude(ctx, FIG4_AMP_DRAWS),
                        ho=fa4.heldout_split(ctx, FIG4_HELDOUT_SPLITS, FIG4_HELDOUT_DRAWS))
        return self._get("fig4", load)

    def value_halves(self):
        """Supp. Fig. 15: Fig. 4 measures on the profile values used / not used by the selection."""
        def load():
            from Paper.analysis.fig4_maps import analyses as fa4
            f = self.fig4()
            return fa4.value_halves(f["ctx"], f["ph"], SUPP15_RANDOM_HALVES)
        return self._get("value_halves", load)


# ═══════════════════════════════════════════════════════════════════════════
# Shared fMRI objects (same code as fingerprints.make_fingerprint_figures)
# ═══════════════════════════════════════════════════════════════════════════
def fmri_group(c):
    """Group fingerprints of every dataset and what Figure 4 and Supp. 12 share:
      vecs_all   {label: scaled group profile} of the Figure 4 group maps
                 (context.prepare: round-final KEPT maps, PHYLOGENY_USE_FINAL_ROUND)
      dist_all   per dataset r / 1 - r with the LOSO consensus and with Human
      order      region order of the radars (lobes, Figure 1)
      D, sibling dataset x dataset 1 - r, sibling test
      resolvers, dataset_state   arousal state of every run / dataset"""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    cfg = c["cfg"]
    value_col, norm = cfg["VALUE_COL"], cfg["ZSCORE"]
    sol, common, div = c["species_of_label"], c["common"], c["divergence"]
    ref = cfg["REFERENCE_SPECIES"]
    cfg_by_label = {b["label"]: b for b in c["bids_configs"]}
    resolvers = {lab: ff.StateResolver(cfg_by_label.get(lab, {})) for lab in c["runs_by_label"]}
    ds_state = {lab: ff.dataset_state(resolvers[lab], list(c["runs_by_label"][lab]))
                for lab in c["runs_by_label"]}
    vecs_all = ff.group_vectors(c["phylo_profiles"], common, value_col, norm)
    dist_all = ff.dataset_distances(vecs_all, sol, div, ref)
    matrix_mode = cfg.get("PROFILE_KIND", "seed") == "matrix" or ff.is_edge_profile(common)
    vecs_f1 = ff.group_vectors(c["ana_species_profiles"], common, value_col, norm)
    if matrix_mode or not vecs_f1:
        order = np.arange(len(common))
    else:
        order = ff._region_order(ff.consensus(vecs_f1, sol), common)
    D, sibling = None, None
    if len(vecs_all) >= 3:
        labels = ff.order_labels(vecs_all, sol, div)
        D = ff.distance_matrix(vecs_all, labels)
        sibling = ff.sibling_test(D, sol, n_perm=cfg["N_PERM_PHYLOGENY"])
    return dict(vecs_all=vecs_all, dist_all=dist_all, order=order, matrix_mode=matrix_mode,
                D=D, sibling=sibling, resolvers=resolvers, dataset_state=ds_state)


def _sibling_tables(sibling):
    if not sibling:
        return {}
    return dict(sibling_ranks=sibling["per_dataset"],
                sibling_test=pd.DataFrame([{k: v for k, v in sibling.items()
                                            if k != "per_dataset"}]))


def _sibling_lines(sibling):
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    if not sibling:
        return ["sibling test: not computed (fewer than 3 datasets or no species with "
                "two datasets)"]
    lines = [f"sibling test: mean 1 - r same species {sibling['mean_same']:.3f} "
             f"({sibling['n_same']} pairs) vs different species {sibling['mean_cross']:.3f} "
             f"({sibling['n_cross']} pairs); difference {sibling['statistic']:+.3f}, "
             f"one-sided p = {ff._fmt_p(sibling['p_one_sided'])} ({sibling['n_perm']} "
             f"permutations of the species labels across datasets)"]
    for r in sibling["per_dataset"].itertuples():
        if r.sibling is not None:
            lines.append(f"  {r.label}: sibling {r.sibling} at 1 - r = {r.d_sibling:.3f}, "
                         f"rank {r.sibling_rank:.0f} of {r.n_others}; nearest "
                         f"{r.nearest_neighbour} ({r.d_nearest:.3f})")
    return lines


# ═══════════════════════════════════════════════════════════════════════════
# Figures
# ═══════════════════════════════════════════════════════════════════════════
def figure1(inp):
    """Atlas hierarchy: drawing only."""
    return dict(tables={}, lines=["Figure 1 has no statistic (atlas hierarchy)."])


def figure2(inp):
    """Per species, region and modality: n subjects, median, quartiles (the values of
    the violins; one value per subject, sessions averaged, bilateral)."""
    from Paper.analysis.library import morphometry_figure as mf
    morpho, regions = inp.morphometry()
    table = mf.figure2_table(morpho, regions)
    lines = [f"atlas level {mf.LEVEL}, {len(regions)} regions, bilateral values, one value per "
             f"subject (sessions averaged); y axis log10"]
    for mod, g in table.groupby("modality", sort=False) if not table.empty else ():
        n = g.groupby("species")["n"].max()
        lines.append(f"{mod}: subjects per species " + ", ".join(f"{k} {v}" for k, v in n.items()))
    return dict(tables=dict(values_by_species=table), lines=lines,
                draw=dict(morpho=morpho, regions=regions))


def figure3(inp):
    """Trajectories (spline LMM + linear LME) and association vs primary (paired t)."""
    from Paper.analysis.library import longitudinal as lg
    st = lg.figure3_stats(inp.figure3_rows())
    return dict(tables=dict(panels=st["table"]), lines=st["report"], text=st["text"],
                draw=dict(stats=st))


def figure4(inp):
    """One message: retrosplenial connectivity follows a profile shared by mammals, its
    departures follow the phylogeny, and EDNiX measures them reproducibly across sites.
    Layout of 2026-12-07 (Clément):
       a  every dataset, all runs (dashed) vs selected runs (species colour), r(all) / r(sel) with the LOSO
          consensus, grouped by species; below, no letter: common profile with the IQR across species
       b  K_mult of the all-runs maps (profiles, LOSO residuals), exact P over 7! perm. (right of a)
       c  dataset x dataset similarity of the residuals (right of the common profile)
       d  held-out split-half test: runs chosen on half of the regions, measured on the
          other half (within-dataset run-to-run r, r with the other species), vs random
          runs of the same number (violins)
       e  mean r same species (other site) / different species, profiles and residuals, all runs and selected
          (bars, dots = dataset pairs); bracket = gap with its P (species labels shuffled, sibling test). The gap of
          random runs and the erosion P are written in the stats only (former e/f merged 2026-12-07)
    The amplitude ratio stays in the tables. a-c, e: 3D group maps (fig4_maps);
    d: per-run vectors (the objects the selection scores). Former panels in
    Paper/analysis/archive/fig4_exploration."""
    f = inp.fig4()
    ctx, ph, pr, sib, am, ho, ss = f["ctx"], f["ph"], f["pr"], f["sib"], f["am"], f["ho"], f["ss"]
    from Paper.analysis.fig4_maps import paper_panels as pp4
    lines = list(ctx.log.lines) + pp4.site_gap_lines(ss, sib["sibling"])
    tables = dict(
        a_distances=pr["dist"].merge(f["pr_sel"]["dist"][["label", "r_consensus"]].rename(
            columns={"r_consensus": "r_consensus_selected"}), on="label", how="left"),
        b_phylogeny=ph["table"][ph["table"].analysis == "3D maps"],
        c_residual_similarity_matrix=_labelled(1 - pr["D_res"]),
        e_sibling=sib["table"],
        d_heldout_summary=ho["table"],
        d_heldout_per_dataset=ho["per_dataset"],
        e_site_similarity=ss["table"],
        amplitude_ratio=am["table"][am["table"].measure == "amp_ratio_within_between"],
        amplitude_per_dataset=am["amp"].reset_index().rename(columns={"index": "dataset"}))
    return dict(tables=tables, lines=lines, draw=f)


def _labelled(M):
    return M if isinstance(M, pd.DataFrame) else pd.DataFrame(M)


def figure5(inp):
    """Seed maps: per dataset, units kept by the final round, maps drawn (all / kept /
    same number not kept) and the colour range shared by the three maps."""
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    c = inp.fmri()
    maps = fpp.surface_maps_for_5a(c["all_units_index"], c["map_index_final"])
    ranges, levels = c.get("surface_ranges") or {}, c.get("surface_levels") or {}
    rows = []
    for lab in ff.order_labels(list(c["profiles_by_label"]), c["species_of_label"],
                               c["divergence"]):
        rows.append(dict(label=lab, species=c["species_of_label"].get(lab),
                         n_units=len(c["profiles_by_label"][lab]),
                         n_kept_final=len(c["selections_final"].get(lab, [])),
                         map_all=maps.get(lab, {}).get("all"),
                         map_kept_final=maps.get(lab, {}).get("kept_final"),
                         map_not_kept_final=maps.get(lab, {}).get("not_kept_final"),
                         mean_z_all=levels.get((lab, "all"), np.nan),
                         mean_z_kept_final=levels.get((lab, "kept_final"), np.nan),
                         mean_z_not_kept_final=levels.get((lab, "not_kept_final"), np.nan),
                         colour_range=ranges.get(lab, np.nan)))
    t = pd.DataFrame(rows)
    lines = [f"final round {c['final_round']}; one symmetric colour range per dataset "
             f"(+/- P{c['cfg'].get('SURFACE_COMMON_PCT', 90.0):g} of |z|, shared by its maps)"
             + ("; maps centred, mean_z_* = mean Fisher z over the regions of the analysis, subtracted before drawing"
                if levels else "; maps not centred")]
    lines += [f"  {r.label}: {r.n_kept_final} kept of {r.n_units} {c['cfg']['UNIT']}s; range "
              f"+/-{r.colour_range:.3g}; mean z removed, all {r.mean_z_all:.3f}, kept {r.mean_z_kept_final:.3f}, "
              f"not kept {r.mean_z_not_kept_final:.3f}" for r in t.itertuples()]
    return dict(tables=dict(datasets=t), lines=lines,
                draw=dict(maps=maps, pics=c.get("surface_pics") or {}, ranges=ranges, levels=levels))


def figure6(inp):
    """Multimodal profile: a-c bratio of the FDG datasets (two human, one or two macaque), b / d reproducibility within
    each species, e regional bratio vs the macaques pooled, f human - macaque, g multimodal fingerprints
    (library/multimodal_figure.py, library/pet_datasets.py)."""
    from Paper.analysis.library import multimodal_figure as mmf
    st = inp.multimodal()
    pet = st["pet"]
    w, sb = pet["w"], pet["stats"]
    lines = [f"level {mmf.LEVEL}, {len(pet['regions'])} regions (a-c), {len(st['regions_c'])} regions (d); "
             f"test {mmf.TEST} ({mmf.N_PERM} permutations), BH-FDR within dataset; reference {mmf.POOLED} "
             f"({', '.join(mmf.macaque_datasets())})"]
    lines.append("B  n subjects: " + ", ".join(f"{d} {w.loc[d].shape[0]}" for d in pet["labels"]
                                               if d in w.index.get_level_values(0)))
    lines += [f"  {r.dataset} | {r.region}: {r.dataset} - {r.reference} = {r.difference:+.3f} "
              f"(g = {r.hedges_g:+.2f}), q = {r.q_fdr:.3g}" for r in sb.itertuples()]
    g = pet["agree"].iloc[0]
    lines.append(f"C  agreement {g.dataset_a} vs {g.dataset_b} ({int(g.n_regions)} regions, n {int(g.n_a)} / "
                 f"{int(g.n_b)}): Pearson r = {g.pearson_r:.3f} [{g.pearson_r_ci_low:.3f}, {g.pearson_r_ci_high:.3f}], "
                 f"Spearman = {g.spearman_r:.3f}, Lin CCC = {g.lin_ccc:.3f} [{g.lin_ccc_ci_low:.3f}, "
                 f"{g.lin_ccc_ci_high:.3f}], mean |diff| = {g.mean_abs_difference:.3f}; split-half "
                 f"{g.reliability_a:.3f} / {g.reliability_b:.3f}, disattenuated r = {g.pearson_r_disattenuated:.3f}")
    gm = pet.get("agree_mac")
    if gm is not None:
        g = gm.iloc[0]
        lines.append(f"D  agreement {g.dataset_a} vs {g.dataset_b} ({int(g.n_regions)} regions, n {int(g.n_a)} / "
                     f"{int(g.n_b)}): Pearson r = {g.pearson_r:.3f} [{g.pearson_r_ci_low:.3f}, "
                     f"{g.pearson_r_ci_high:.3f}], Spearman = {g.spearman_r:.3f}, Lin CCC = {g.lin_ccc:.3f} "
                     f"[{g.lin_ccc_ci_low:.3f}, {g.lin_ccc_ci_high:.3f}], mean |diff| = {g.mean_abs_difference:.3f}")
    sd = pet["species_diff"]
    lines.append(f"F  {mmf.SPECIES[0]} - {mmf.REFERENCE_SPECIES} (dataset means averaged within species): "
                 + ", ".join(f"{k} {v:+.3f}" for k, v in sd.sort_values().items()))
    bt = pet["between"]
    lines.append(f"C  {bt.dataset.iat[0]} - {bt.reference.iat[0]}: {int((bt.q_fdr < mmf.ALPHA).sum())} of {len(bt)} "
                 f"regions q < {mmf.ALPHA}")
    lines += [f"  {r.region}: {r.difference:+.3f} (g = {r.hedges_g:+.2f}), q = {r.q_fdr:.3g}"
              for r in bt.itertuples() if r.q_fdr < mmf.ALPHA]
    pr = pet["pairs"]
    if len(pr):
        lines += [f"C  pairs {c}: n = {len(v)}, median r = {v.median():.3f} [IQR {v.quantile(.25):.3f}-"
                  f"{v.quantile(.75):.3f}]" for c, v in pr.groupby("pair_class", sort=False)["r"]]
    for t in pet["ptest"].itertuples():
        lines.append(f"C  {t.test}: {t.statistic:+.4f} (null {t.null_mean:+.4f} +- {t.null_sd:.4f}), "
                     f"P = {t.p_permutation:.3g}, {t.n_subjects} subjects")
    lines += [f"D  {r.species} {r.modality_a}-{r.modality_b}: Spearman r = {r.spearman_r:.2f}"
              for r in st["cmc"].itertuples()]
    summ = st.get("summ")
    if summ is not None and len(summ):
        lines.append("D  summary (Spearman over regions; P permutation, CI bootstrap, Holm over all rows)")
        lines += [f"  {r.analysis} | {r.species} | {r.modality} (n={r.n_regions}): r = {r.r:+.2f} "
                  f"[{r.ci_low:+.2f}, {r.ci_high:+.2f}], P = {r.p:.3g}, Holm P = {r.p_holm:.3g}"
                  for r in summ.itertuples()]
    return dict(tables=mmf.stats_tables(st), lines=lines, draw=dict(stats=st))


def _schematic(n, what):
    return dict(tables={}, lines=[f"Supplementary Figure {n} has no statistic (schematic of the {what})."])


def supp1(inp):
    """Anatomical MRI module: drawing only."""
    return _schematic(1, "anatomical MRI module")


def supp2(inp):
    """fMRI module: drawing only."""
    return _schematic(2, "fMRI module")


def supp3(inp):
    """FDG-PET module with the CT path: drawing only."""
    return _schematic(3, "FDG-PET module with the CT path")


def _qc_section(df, metrics, unit):
    from Paper.analysis.library import qc_figures as qf
    summ = qf.qc_summary(df, metrics)
    lines = [f"one point per {unit}; n per dataset and median [IQR] of every panel"]
    for (col, label), g in summ.groupby(["metric", "label"], sort=False):
        lines.append(f"{label} ({col}): " + "; ".join(
            f"{r.bids_dir} n={r.n} {r.median:.3g} [{r.q25:.3g}-{r.q75:.3g}]"
            for r in g.itertuples()))
    missing = [m[0] for m in metrics if m is not None and m[0] not in df.columns]
    if missing:
        lines.append(f"no column for: {missing} (panel empty: re-run the EDNiX QC step)")
    return summ, lines


def supp4(inp):
    """Acquisition parameters of the fMRI datasets: at most 4, only those reported for
    every dataset (library/acquisition_table.ACQ_CANDIDATES gives the order of interest)."""
    from Paper.analysis.library import acquisition_table as acq
    f = acq.acq_runs(inp.acquisition())
    chosen, dropped = acq.acq_metrics(f)
    summ = acq.summary_per_metric(f, chosen)
    return dict(tables=dict(summary=summ), lines=acq.acq_lines(f, chosen, dropped),
                draw=dict(runs=f, chosen=chosen))


def supp5(inp):
    from Paper.analysis.library import qc_figures as qf
    df = inp.qc("anat")
    metrics = qf.anat_metrics(df)
    summ, lines = _qc_section(df, metrics, "(subject, session)")
    cols = ['species', 'bids_dir', 'subject', 'session'] + [m for m, _ in metrics]
    return dict(tables=dict(summary=summ, values=df[[c for c in cols if c in df.columns]]),
                lines=lines, draw=dict(df=df))


def supp6(inp):
    from Paper.analysis.library import qc_figures as qf
    df = inp.qc("func")
    metrics = qf.func_metrics(df)
    summ, lines = _qc_section(df, metrics, "BOLD run")
    cols = ['species', 'bids_dir', 'subject', 'session', 'run'] + [
        m[0] for m in metrics if m is not None]
    return dict(tables=dict(summary=summ, values=df[[c for c in cols if c in df.columns]]),
                lines=lines, draw=dict(df=df))


def supp9(inp):
    """Figure 3 a-f with primary cortex (lg.FIG3_SUPP_REGIONS), both species; same data,
    models and inset rule as Figure 3."""
    from Paper.analysis.library import longitudinal as lg
    st = lg.figure3_stats(inp.figure3_rows(), region=lg.FIG3_SUPP_REGIONS, assoc_species='',
                          title='SUPPLEMENTARY FIGURE 9')
    return dict(tables=dict(panels=st["table"]), lines=st["report"], text=st["text"],
                draw=dict(stats=st))


def supp10(inp):
    """Every region of the Fig. 3 composites, both species and measures: spline-LMM
    trajectories, annual change, leave-one-region-out (library/longitudinal_regions.py)."""
    from Paper.analysis.library import longitudinal_regions as lr
    st = lr.region_stats(inp.figure3_rows())
    return dict(tables=dict(annual_change=st["table"]), lines=st["lines"],
                text=lr.stats_text(st), draw=dict(stats=st))


def supp12(inp):
    """a  convergence of the iterative selection (F1e)
       b  regional profile of every dataset (all runs) and the consensus (F1c)
       c  invariance of every region; regions used by the score (F5)"""
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    c = inp.fmri()
    cfg, ss = c["cfg"], c["ss"]
    conv = c.get("conv_df")
    conv = conv if conv is not None else pd.DataFrame()
    lines = []
    if not conv.empty:
        last = conv[conv["round"] == conv["round"].max()]
        lines.append(f"a  final round {int(conv['round'].max())}: kept runs unchanged from the "
                     f"previous round " + ", ".join(
                         f"{r.label} {r.n_overlap_with_previous}/{r.n_select}"
                         for r in last.itertuples()))
    per, cons = fsp.f1c_values(c["ana_species_profiles"], c["common"], c["species_of_label"],
                               cfg["VALUE_COL"], cfg["ZSCORE"])
    f1c = pd.DataFrame(per, index=c["common"]) if per else pd.DataFrame()
    if per:
        f1c["consensus"] = cons
        lines.append(f"b  {len(per)} datasets, {len(c['common'])} regional values (all runs)")
    inv = pd.DataFrame(dict(region=ss["common"], invariance=np.asarray(ss["invariance"], float),
                            used_by_selection=(np.asarray(ss["region_mask"], bool)
                                               if ss["region_mask"] is not None else True)))
    lines.append(f"c  {int(inv['used_by_selection'].sum())} of {len(inv)} regional values used "
                 f"by the selection score ({cfg['INVARIANCE_MODE']} = {cfg['INVARIANCE_VALUE']})")
    return dict(tables=dict(a_convergence=conv, b_consensus_by_dataset=f1c.reset_index(
        names="region") if per else f1c, c_region_invariance=inv), lines=lines, draw={})


def supp11(inp):
    """Group seed maps of all runs (no selection), one per dataset: n runs, map path, colour range (the renders of
    Figure 5, so the colours of a dataset read the same in both figures)."""
    r = figure5(inp)
    t = r["tables"]["datasets"][["label", "species", "n_units", "map_all", "mean_z_all", "colour_range"]]
    lines = [r["lines"][0]] + [f"  {x.label}: all {x.n_units} runs; range +/-{x.colour_range:.3g}; mean z "
                               f"removed {x.mean_z_all:.3f}" for x in t.itertuples()]
    return dict(tables=dict(datasets=t), lines=lines, draw=r["draw"])


def supp16(inp):
    """a  selection score of every unit, per dataset (F3)
       b  r of every run with its dataset's final-round selection criterion, by arousal
          state; within-animal sign-flip test (F8b / 6c)
       c  units kept in each state (datasets holding both states)"""
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    from Paper.analysis.fmri_fingerprints import paper_panels as fpp
    c = inp.fmri()
    cfg, sol = c["cfg"], c["species_of_label"]
    rk = []
    for lab, df in c["sel"]["rankings"].items():
        kept = {fpp._key(k) for k in c["selections"].get(lab, [])}
        d = df.copy()
        d.insert(0, "label", lab)
        d["kept_round1"] = [fpp._key(k) in kept for k in
                            zip(d["subject"], d["session"], d["run"], d["seed"])]
        rk.append(d)
    rk = pd.concat(rk, ignore_index=True) if rk else pd.DataFrame()
    lines = ["a  round-1 score (Pearson r with the leave-one-species-out consensus); cutoff = "
             f"score of the {cfg['N_SELECT']}th best unit"]
    for lab, df in c["sel"]["rankings"].items():
        v = pd.to_numeric(df["pearson_r"], errors="coerce").dropna()
        lines.append(f"  {lab}: {len(v)} units, median r = {v.median():.3f}, kept "
                     f"{len(c['selections'].get(lab, []))}")
    ref_crit = {lab: (sol.get(lab), ref) for lab, ref in c["final_criterion"].items()
                if ref is not None}
    dist_b = fa.compute_run_distance_to_reference(c["runs_by_label"], ref_crit, c["common"],
                                                  value_col=cfg["VALUE_COL"],
                                                  kept_keys_by_label=c["kept_runs_final"])
    d, tests, pooled, slines = (fpp.f8b_state_stats(dist_b, c["bids_configs"],
                                                    n_perm=cfg["N_PERM_PHYLOGENY"])
                                if not dist_b.empty else (pd.DataFrame(), {}, None, []))
    lines.append(f"b  r with the round-{c['final_round']} selection criterion, by state")
    lines += ["  " + ln for ln in slines]
    state_t = pd.DataFrame([dict(label=k, **{kk: vv for kk, vv in v.items()
                                             if kk != "subject_diffs"})
                            for k, v in tests.items()])
    kept_t, klines = _kept_by_state(d, list(tests))
    lines += klines
    return dict(tables=dict(a_selection_scores=rk, b_run_r_by_state=d, b_state_tests=state_t,
                            c_kept_by_state=kept_t),
                lines=lines, draw=dict(d=d, tests=tests))


def _kept_by_state(d, labels):
    """Number of units (run x seed) kept by the selection in each arousal state, for the
    datasets holding both states (Clément, V4 comment: 'XX awake and XX anaesthetised runs
    kept'). Fisher exact test (two-sided) of kept vs not kept x awake vs anaesthetised per
    dataset; it treats units as independent, so it is descriptive only (runs are nested in
    animals; the within-animal test of section b is the inferential one)."""
    from scipy.stats import fisher_exact
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    if d is None or d.empty or "is_kept" not in d or "state_class" not in d:
        return pd.DataFrame(), ["c  kept units by state: not computed (no state or kept column)"]
    rows, lines = [], ["c  units kept by the selection, by arousal state (datasets with both "
                       "states; Fisher exact test, descriptive)"]
    for lab in labels:
        g = d[d["label"] == lab]
        cnt = {}
        for st in (ff.AWAKE, ff.ANESTH):
            s_ = g[g["state_class"] == st]
            cnt[st] = (int(s_["is_kept"].sum()), int(len(s_)))
        (ka, na), (kn, nn) = cnt[ff.AWAKE], cnt[ff.ANESTH]
        p = (fisher_exact([[ka, na - ka], [kn, nn - kn]])[1]
             if min(na, nn) > 0 else np.nan)
        rows.append(dict(label=lab, kept_awake=ka, n_awake=na, kept_anaesthetised=kn,
                         n_anaesthetised=nn, p_fisher=p))
        lines.append(f"  {lab}: kept {ka}/{na} awake, {kn}/{nn} anaesthetised; "
                     f"Fisher p = {ff._fmt_p(p) if p == p else 'n/a'}")
    tot = pd.DataFrame(rows)
    if not tot.empty:
        lines.append(f"  total: kept {int(tot['kept_awake'].sum())} awake and "
                     f"{int(tot['kept_anaesthetised'].sum())} anaesthetised units")
    return tot, lines


# pool of state_maps: "kept" = runs kept by the final round (as the maps of
# Paper/run_selection/state_group_maps.py, default), "all" = every run
STATE_MAPS_POOL = "kept"


def supp7(inp):
    """Head-motion censoring scaled to the brain of each species (library/fd_censoring_figure.py):
    per dataset, FD in % of the brain radius, % of volumes censored and runs left out at the
    strict / medium / loose levels, from the FD files of EDNiX step 1."""
    from Paper.analysis.library import fd_censoring_figure as fdf
    df, fd_pct = fdf.fd_stats(pdat.FUNC_DATASETS)
    summ = fdf.summary(df) if not df.empty else df
    lines = ["one row per dataset; FD (Power 2012) in % of the brain radius r = 50 mm (M / M_human)^(1/3); "
             "censored = volume above the threshold + the previous one; excluded = > 50 % censored or "
             "< 5 min left from a run of >= 5 min"]
    for r in summ.itertuples():
        lines.append(f"{r.species} {r.bids_dir}: {r.runs} runs, r = {r.r_mm:.1f} mm, median FD "
                     f"{r.fd_median_pct_r:.2f} % of r; censored strict / medium / loose "
                     f"{r.censored_pct_strict:.1f} / {r.censored_pct_medium:.1f} / {r.censored_pct_loose:.1f} %; "
                     f"runs excluded at loose {int(r.excluded_runs_loose)}/{r.runs}")
    return dict(tables=dict(summary=summ, runs=df), lines=lines, draw=dict(df=df, fd_pct=fd_pct))


def state_maps(inp):
    """Awake vs anaesthetised inside the datasets holding both states (Mouse, Marmoset_Hori):
       a  group seed map of each state (state_group_maps.py, read from 08_state_maps/)
       b  median run profile of each state + LOSO consensus
       c  r between animal-mean profiles (other animal / same state, same animal / other
          state, other animal / other state), r between the state profiles, voxelwise r
    Descriptive only (state nested in sessions; small pools)."""
    from Paper.analysis.fmri_fingerprints import state_maps_figure as smf
    c = inp.fmri()
    idx = smf.read_map_index(inp.fmri_root)
    pool = (idx or {}).get("pool", STATE_MAPS_POOL)
    runs, vecs = smf.runs_from_context(c, pool=pool)
    if runs.empty:
        return dict(tables={}, lines=["no dataset holds both states"], draw=None)
    res = smf.compute(runs, vecs, c["vecs_all"], c["species_of_label"],
                      (idx or {}).get("rows"))
    lines = [f"pool = {pool} runs (final round {c['final_round']}); maps: "
             + ("08_state_maps/state_maps.json" if idx else
                "NOT computed -- run Paper/run_selection/state_group_maps.py")] + res["lines"]
    return dict(tables=dict(a_maps_and_counts=res["summary"], c_pairs=res["pairs"],
                            runs=runs.drop(columns=["key"])),
                lines=lines, draw=dict(stats=res, pct=(idx or {}).get("pct", 90.0)))


def supp14(inp):
    """Proximity of the datasets (all-runs 3D maps, as Fig. 4): a every dataset row by row
    with its sibling (F16b) and sibling test on 1 - r; b similarity of the raw profiles;
    c K_mult with the datasets as tips (polytomy per species), all / random / selected."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    f = inp.fig4()
    c, pr, dk = inp.fmri(), f["pr"], f["dk"]
    sib = ff.sibling_test(pr["D"], c["species_of_label"], n_perm=c["cfg"]["N_PERM_PHYLOGENY"])
    lines = _sibling_lines(sib) + [ln for ln in f["ctx"].log.lines
                                   if "datasets as tips" in ln or ln.startswith("  raw ")
                                   or ln.startswith("  resLOSO ")]
    return dict(tables=dict(distances=pr["dist"], distance_matrix=_labelled(pr["D"]),
                            k_dataset_tips=dk["table"], **_sibling_tables(sib)),
                lines=lines, draw=dict(sibling=sib))


def supp15(inp):
    """Values used (A) / not used (B) by the selection score (fig4_maps.analyses.value_halves): per half, the
    species fingerprints and common profile, dataset x dataset similarity, K_mult and the same / between species
    gap of the all-runs 3D maps (as Fig. 4), against random partitions of the values into halves of the same
    sizes. The invariance is computed across species, so A is less species-specific by construction."""
    v = inp.value_halves()
    lines = list(v["lines"])
    tables = dict(summary=v["table"], values=v["values"], fingerprints=v["fingerprints"])
    for tag in ("A", "B"):
        tables[f"{tag}_raw_similarity_matrix"] = _labelled(1 - v[tag]["D"])
        tables[f"{tag}_residual_similarity_matrix"] = _labelled(1 - v[tag]["D_res"])
    return dict(tables=tables, lines=lines, draw=dict(halves=v))


def supp13(inp):
    """a  inter-run / inter-session / inter-animal similarity, selected runs vs random
          subsets of the same size (F20)"""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    c = inp.fmri()
    cfg = c["cfg"]
    if c["matrix_mode"]:
        return dict(tables={}, lines=["matrix profiles: not computed"], draw={})
    vt, vdraws = ff.variability_levels(c["runs_by_label"], c["kept_runs_final"],
                                       c["resolvers"], c["common"], cfg["VALUE_COL"],
                                       cfg["ZSCORE"], n_draw=min(cfg["N_PERM_PHYLOGENY"], 2000))
    pooled = ({k: ff.pooled_gap_test(vdraws, k) for k in ("gap_animal", "gap_session")}
              if not vt.empty else {})
    lines = ff.variability_result_lines(vt, pooled) if not vt.empty else ["no dataset with "
                                                                          "several runs per animal"]
    pooled_t = pd.DataFrame([dict(gap=k, **t) for k, t in pooled.items() if t])
    # b (raw species gap, selected vs random) archived 2026-11-29 with the other
    # selected-vs-random analyses (archive/fig4_exploration)
    return dict(tables=dict(variability_levels=vt, pooled=pooled_t), lines=lines,
                draw=dict(vt=vt, vdraws=vdraws))


def supp17(inp):
    """a  SD across runs of r with the dataset's kept group map (F9)
       b  external QC vs that r: per-dataset correlations, meta-analysis (F10)"""
    from Paper.analysis.fmri_fingerprints import profile_stats as fa
    c = inp.fmri()
    cfg = c["cfg"]
    mif = c["map_index_final"]
    use_final = (c["final_round"] >= 2 and not mif.empty and cfg["DISTANCE_REF_GROUP"] == "kept")
    ref_group = "kept_final" if use_final else cfg["DISTANCE_REF_GROUP"]
    ref_sel = c["kept_runs_final"] if use_final else c["kept_runs_r1"]
    ref_profiles = dict(c["group_map_profiles"].get(ref_group, {}))
    lines = [f"reference = {ref_group} group map of each dataset"]
    if not ref_profiles:
        lines.append(f"no '{ref_group}' group-map profile in the saved selection")
        return dict(tables={}, lines=lines, draw={})
    dist = fa.compute_run_distance_to_reference(c["runs_by_label"], ref_profiles, c["common"],
                                                value_col=cfg["VALUE_COL"],
                                                kept_keys_by_label=ref_sel)
    tables, draw = dict(a_run_r_to_kept_map=dist), dict(dist=dist)
    if not dist.empty:
        sd = dist.groupby("label")["pearson_r"].agg(["count", "mean", "std"]).reset_index()
        tables["a_sd_by_dataset"] = sd
        lines += [f"a  {r.label}: {r.count} runs, mean r = {r.mean:.3f}, SD = {r.std:.3f}"
                  for r in sd.itertuples()]
        if c["df_qc_by_label"]:
            corr = fa.correlate_qc_with_distance(dist, c["df_qc_by_label"],
                                                 qc_metrics=cfg["QC_METRICS_FOR_CORRELATION"])
            tables["b_qc_correlation_per_dataset"] = corr
            if not corr.empty:
                meta = fa.meta_analyze_qc_correlations(corr, min_bids=cfg["QC_META_MIN_BIDS"],
                                                       alpha=cfg["QC_META_ALPHA"])
                tables["b_qc_meta_analysis"] = meta
                draw["meta"] = meta
                if not meta.empty:
                    lines.append("b  meta-analysis across datasets (Fisher z, random effects)")
                    lines += ["  " + ", ".join(f"{k}={v:.3g}" if isinstance(v, float) else
                                               f"{k}={v}" for k, v in r.items())
                              for r in meta.to_dict("records")]
        else:
            lines.append("b  no external QC table in the saved selection")
    return dict(tables=tables, lines=lines, draw=draw)


def supp18(inp):
    """Regional FDG difference between every pair of datasets (Clément 2026-12-02): each human dataset minus each
    macaque dataset (sign of Figure 6f) and the two datasets of each species; difference of the group means and
    region-wise test of a vs b (multimodal_figure.TEST, BH-FDR across regions within the pair)."""
    from Paper.analysis.library import multimodal_figure as mmf
    pet = inp.multimodal()["pet"]
    pairs = mmf.pair_differences(pet)
    lines = [f"level {mmf.LEVEL}, {pairs.region.nunique()} regions, test {mmf.TEST} ({mmf.N_PERM} permutations), "
             f"BH-FDR within pair; difference = mean of the first dataset - mean of the second"]
    for pair, g in pairs.groupby("pair", sort=False):
        lines.append(f"{pair} (n {int(g.n_a.iloc[0])} / {int(g.n_b.iloc[0])}): q < {mmf.ALPHA:g} in "
                     f"{int((g.q_fdr < mmf.ALPHA).sum())}/{len(g)} regions; difference median "
                     f"{g.difference.median():+.3f}, range {g.difference.min():+.3f} to {g.difference.max():+.3f}")
        lines += [f"  {r.region}: {r.difference:+.3f} (g = {r.hedges_g:+.2f}), q = {r.q_fdr:.3g}"
                  for r in g.itertuples()]
    return dict(tables=dict(pair_differences=pairs), lines=lines, draw=dict(pairs=pairs))


def fdg_pairs(inp):
    """Similarity of the regional FDG profiles between pairs of subjects (former right half of Figure 6c):
    classes same subject / other session, within a dataset, between the human datasets, human vs macaque."""
    pet = inp.multimodal()["pet"]
    pr, lines = pet["pairs"], []
    if len(pr):
        lines += [f"{c}: n = {len(v)} pairs, median r = {v.median():.3f} [IQR {v.quantile(.25):.3f}-"
                  f"{v.quantile(.75):.3f}]" for c, v in pr.groupby("pair_class", sort=False)["r"]]
    for t in pet["ptest"].itertuples():
        lines.append(f"{t.test}: {t.statistic:+.4f} (null {t.null_mean:+.4f} +- {t.null_sd:.4f}), "
                     f"P = {t.p_permutation:.3g}, {t.n_subjects} subjects, {t.n_perm} permutations")
    return dict(tables=dict(pairs=pr, test=pet["ptest"], sessions_used=pet["sessions"]), lines=lines,
                draw=dict(pet=pet))


def stable1(inp):
    """Supplementary Table 1: acquisition parameters of every dataset (BIDS sidecars and
    NIfTI headers), fMRI then anatomy; implausible sidecar TRs flagged, not corrected."""
    from Paper.analysis.library import acquisition_table as acq
    df = inp.acquisition()
    s = acq.summary(df)
    flagged = df[df["TR_check"].fillna("") != ""] if "TR_check" in df else df.iloc[:0]
    return dict(tables=dict(summary=s, per_image=df, TR_flagged=flagged),
                lines=acq.lines(s, df), draw=dict(summary=s))


# ═══════════════════════════════════════════════════════════════════════════
def write(section, res, paper_dir=None):
    """<Figure>_stats.xlsx (one sheet per table) and <Figure>_stats.txt."""
    base = out_base(section, paper_dir)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    tables = {k: v for k, v in res.get("tables", {}).items()
              if isinstance(v, pd.DataFrame) and not v.empty}
    written = []
    if tables:
        with pd.ExcelWriter(base + "_stats.xlsx") as xw:
            for name, t in tables.items():
                t.to_excel(xw, sheet_name=name[:31], index=name.endswith("matrix"))
        written.append(base + "_stats.xlsx")
    text = res.get("text")
    if text is None:
        text = f"{FOLDER[section]} -- statistics (paper_stats.{section})\n\n" + \
               "\n".join(res.get("lines", [])) + "\n"
    with open(base + "_stats.txt", "w", encoding="utf-8") as fh:
        fh.write(text)
    written.append(base + "_stats.txt")
    return written


def run(sections=SECTIONS, inputs=None, paper_dir=None, write_files=True):
    """Statistics of `sections`; {section: result}. A section failing (missing input)
    is reported and the others run."""
    inp = inputs or Inputs()
    out = {}
    for s in sections:
        if s not in SECTIONS + RETIRED:
            raise KeyError(f"unknown section {s!r}; one of {SECTIONS + RETIRED}")
        print(f"\n{'=' * 70}\n  statistics: {FOLDER[s]}\n{'=' * 70}")
        try:
            out[s] = globals()[s](inp)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"  [{s}] [ERROR] {e}")
            continue
        if write_files:
            for p in write(s, out[s], paper_dir):
                print(f"  [saved] {p}")
    return out


if __name__ == "__main__":
    run(tuple(sys.argv[1:]) or SECTIONS)
