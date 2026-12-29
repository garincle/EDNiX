# EDNiX paper -- analysis scripts

This folder holds the paper and nothing else at its top level: statistics, figures and one
runner. Every other analysis is filed by category below.

    python run_paper.py                    # statistics + figures, every figure
    python run_paper.py figure4 supp14     # some figures (stable1 = Supp. Table 1)
    python run_paper.py --stats-only       # numbers only
    python run_paper.py --refresh          # re-read the EDNiX outputs (no cache)

Before Figures 4-5 / Supp. 11-16: the run selection must exist
(`python Paper/run_selection/launcher.py` from the repository root; it writes
`<OUTPUT_ROOT>/07_state`, read by the paper, `OUTPUT_ROOT` from `config_ednix.SELECTION_CONFIG`).

Outputs: `/scratch2/EDNiX/results/EDNiX_Figures/Paper/<Figure>/` (`paper_data.PAPER_DIR`):
`<Figure>.pdf|png|svg` (fonts embedded, PNG 600 dpi, Nature widths 89 / 120 / 183 mm),
`<Figure>_stats.xlsx` + `<Figure>_stats.txt` (every number quoted in the text and legend),
`panels/` (single panels of multi-panel figures).

## Paper files

| File | Role |
|---|---|
| `run_paper.py` | runner: `paper_stats.run` then `paper_figures.run` |
| `paper_stats.py` | every statistic, one function per figure, in figure order (`SECTIONS`); `Inputs` = lazy, cached inputs |
| `paper_figures.py` | every figure, drawn from the results of `paper_stats` (nothing computed there) |
| `paper_style.py` | colours (species, contrasted palette of 2026-12-02: Human vermilion, Macaque purple; a dataset = its species colour + its own marker), lobes, species / region order, Nature sizes, panel letters, `compose_images` |
| `paper_data.py` | datasets, paths, loading with cache, one value per subject, bilateral values |

## Figure -> functions

| Figure | Content | Statistics / drawing engine |
|---|---|---|
| Fig. 1 | atlas surfaces (Workbench scenes) + hierarchy (sunburst) | `library/figure1_surfaces.py`, `library/atlas_sunburst.py` |
| Fig. 2 | cortical morphometry, atlas level 2, bilateral, log10 | `library/morphometry_figure.py` |
| Fig. 3 | longitudinal morphometry (association cortex, BIDS_Park and BIDS_Zhu_Garin; macaque association vs primary) | `library/longitudinal.py` |
| Fig. 4 | one message on the 3D group maps (layout 2026-12-07): a dataset radars, all runs vs selected, common profile below; b K_mult of the all-runs maps (exact 7! P), right of a; c residual similarity, right of the common profile; d held-out split-half test; e r same / different species, profiles and residuals, all runs and selected, gap P (species labels shuffled, residuals recomputed with the shuffled labels) on the brackets; random-run gap and erosion P in `Figure_4_stats.txt` only; exploration archived in `archive/fig4_exploration/` | `fig4_maps/` (`paper_panels.py`), `fmri_fingerprints/figure4_panels.py` |
| Fig. 5 | its result: seed maps, selected vs excluded runs (5a) | `fmri_fingerprints/paper_panels.py` |
| Fig. 6 | multimodal profile: a-c FDG bratio (human, macaque), b / d reproducibility within species, e regional bratio vs the pooled macaques, f human - macaque (since 2026-12-02), g multimodal fingerprints | `library/multimodal_figure.py`, `library/multimodal_profiles.py`, `library/pet_datasets.py` |
| Supp. 1 | schematic: spatial registration of the anatomical module (example session of BIDS_Zhu_Garin, else synthetic) | `library/schematic_anat.py` |
| Supp. 2 | schematic: spatial registration of the fMRI module | `library/schematic_func.py` |
| Supp. 3 | schematic: FDG-PET registration, scenarios 1v1 / 1v2a / 1v2b with the CT path (BIDS_Tremblay, BIDS_Merida) | `library/schematic_pet_ct.py` |
| Supp. 4 | acquisition parameters reported for every fMRI dataset (at most 4: TR, run duration, voxel volume, B0 / TE) | `library/acquisition_table.py` |
| Supp. 5 / 6 | anatomical / functional QC (6 f: mean Power FD in % of the brain radius) | `library/qc_figures.py` |
| Supp. 7 | head-motion censoring scaled to the brain of each species: a FD (Power) in % of the brain radius r per dataset with the strict / medium / loose levels (0.4 / 0.6 / 1 % of r), b volumes censored per level and runs excluded (loose), c FD threshold vs r | `library/fd_censoring_figure.py` (EDNiX rule: `modalities/fMRI/fd_censor.py`) |
| Supp. 8 | EDNiX vs FreeSurfer recon-all, human (BIDS_Park); standalone script, not a `run_paper` section (writes `Supp_Fig_08/`) | `validation/supp_freesurfer_comparison.py` |
| (removed) | longitudinal vs cross-sectional processing of the Fig. 3 datasets (former Supp. 8, removed 2026-11-29; code kept) | `library/longitudinal_ablation.py` |
| Supp. 9 | Fig. 3 a-f with primary cortex, both species | `library/longitudinal.py` (`FIG3_SUPP_REGIONS`) |
| Supp. 10 | Fig. 3 region by region: trajectory (linear when < 3 sessions per subject, else BIC linear / quadratic) and annual change (log LMM) of every association and primary region, every composite and every leave-one-region-out composite, both species | `library/longitudinal_regions.py` |
| Fig. 3 g-i | human association vs primary cortex (BIDS_Park; former Supp. 11) | `library/human_assoc_primary.py` |
| Supp. 11 | retrosplenial seed maps of all runs of every dataset (group mean Fisher z, Fig. 5 renders and colour ranges) | `fmri_fingerprints/paper_panels.py` (`all_runs_surfaces`) |
| Supp. 12 | a convergence (F1e), b consensus by dataset (F1c), c region invariance (F5) | `fmri_fingerprints/supp_panels.py` |
| Supp. 13 | selection vs variability levels (F20): inter-run / inter-session / inter-animal r, selected vs random subsets | `fmri_fingerprints/` |
| Supp. 14 | a proximity rows (F16b), b raw similarity matrix (same colour bar as Fig. 4c) | `fmri_fingerprints/supp_panels.py`, `fig4_maps/paper_panels.py` |
| Supp. 15 | species signature in the profile values used (A, the `INVARIANCE_VALUE` most invariant across species) and not used (B) by the selection score: a/b species fingerprints + common profile and residual similarity of each half, c K_mult, same / different species gap and r with the common profile of A and B vs random partitions of the values (all-runs 3D maps, as Fig. 4) | `fig4_maps/analyses.py` (`value_halves`), `fig4_maps/paper_panels.py` (`supp15_figure`) |
| Supp. 16 | a selection scores (F3), b r with the criterion by arousal state (6c), c kept units per state | `fmri_fingerprints/` |
| Supp. 17 | a SD of run r with the kept map (F9), b QC vs that r (F10, random-effects meta-analysis) | `fmri_fingerprints/supp_panels.py` |
| Supp. 18 | FDG difference map of every pair of datasets (each human − each macaque, Castrillon − Merida, Garin − Tremblay), region-wise test per pair | `library/multimodal_figure.py` (`pair_differences`, `draw_supp_pair_differences`) |
| (retired) | similarity of the regional FDG profiles between pairs of subjects: section `fdg_pairs`, runnable by name | `library/multimodal_figure.py` |
| (retired) | awake vs anaesthetised inside the datasets holding both states (former Supp. 16): section `state_maps`, runnable by name, maps from `Paper/run_selection/state_group_maps.py` | `fmri_fingerprints/state_maps_figure.py` |
| Supp. Table 1 | acquisition parameters per dataset (BIDS sidecars + NIfTI headers; a fMRI, b anatomy of every paper dataset, c FDG-PET; scanner names shortened, multi-site datasets summarised per manufacturer) | `library/acquisition_table.py` |

Numbering of 2026-12-07 (Clément): head-motion censoring moved right after the functional QC (old Supp. 16 -> 7), FreeSurfer 7 -> 8, old 8-9 -> 9-10, NEW Supp. 11 = seed maps of all runs, old 10 -> 12, old 11-15 -> 13-17. Before: V5 manuscript order (2026-12-02: Supp. 15 = FDG pair differences, Supp. 16 = head-motion censoring).
Numbering of 2026-12-11 (Clément): NEW Supp. 15 = values used / not used by the selection, right after the Fig. 4 supplements; old 15-17 -> 16-18.
The section names of `run_paper.py` are the figure numbers (`supp9` -> `Supp_Fig_09/`); the
authoritative list is `paper_stats.SECTIONS` / `FOLDER` and the docstring of `paper_figures.py`.

The panel codes (F15b, 5b, ...) are those of the former Fig5 pipeline, kept so that its outputs
and the paper can be matched.

## Folders

| Folder | Content |
|---|---|
| `library/` | statistics and drawing engines of Figures 1-3, 6, Supp. 1-7, 9-10, 17 and Supp. Table 1, called by the paper files. `pipeline_schematic.py` is the drawing engine of Supp. 1-3 (frames from a processed session, else from a synthetic brain built on the MNI ICBM152 template of nilearn, tagged 'synthetic'); each `schematic_*.py` also runs alone with `--synthetic` / `--out DIR` |
| `fmri_fingerprints/` | fMRI statistics and panels from the saved run selection: `context.py` (loads `07_state`), `settings.py`, `figure4_panels.py`, `fingerprints.py`, `profile_stats.py`, `paper_panels.py`, `supp_panels.py`, `phylo.py` |
| `validation/` | `paper_vs_pipeline.py`: checks on synthetic data that the paper numbers equal those of the former Fig5 pipeline. `paper_claims.py` + `paper_claims_registry.py`: traceability of the manuscript (see below). `run_half_selection.py`: run selection made on one temporal half of every run and measured on the other half (standalone, after the selection; the held-out regions of Fig. 4d share the spatially smooth noise of the regions used, the halves do not). `run_network_contrast.py`: same halves; mean Fisher z of the seed map inside the network minus outside, kept against random runs, with the figure of the maps (standalone; definition fixed on 2026-12-28, before the outputs of the December relaunch were examined; second rule in the same run: other species weighted by the dated tree instead of equal weights, against random runs and against equal weights, with the decision rule written in the script; `--processing fMRIPrep_style_GS` runs everything on the outputs with global signal regression, in its own output folder). `run_degradation.py`: randomized degradation experiment, half of the runs of every dataset are degraded by a known amount (noise, artefact bursts, shortening, global signal, run replaced by smoothed noise; negative control: artefact shared by all species) and the whole selection is rerun (standalone). `run_seed_dependence.py`: same selection made with each seed of step 11 (RSC, PMC, PFC, Thalamus, V1); overlap of the kept runs and correlation of the scores between seeds, against chance and against the ceiling set by two halves of the runs (standalone). `run_matrix_criterion.py`: smallest number of connections of the region x region matrices (step 10) that finds the runs kept by the run selection, chosen without the species tested, with and without the seed region (standalone; provisional while a relaunch is running). `run_grades.py`: two graded qualities per run, similarity to the other animals of the dataset and to the other species, against one noise level for all datasets (reads the runs.pkl of `run_matrix_criterion.py`) |
| `sensitivity_analysis/morphometry/` | `morphometry_all_levels.py`: levels 2-4, raw/log/normalised, L/R, cross-modality correlations; `outlier_rates.py`: regional outlier rates (former Supp. 6-8) |
| `sensitivity_analysis/fmri_qc/` | `qc_all_metrics.py`, `fmri_acquisition_parameters.py`, `check_fd_inputs.py` |
| `sensitivity_analysis/longitudinal/` | `longitudinal_all_outputs.py`: every Fig. 3 output besides the paper figure |
| `sensitivity_analysis/fmri_selection/` | exploration of the run selection (every F-panel, matrices, seed vs matrix): `Launcher_exploration.py` |
| `phylo_preliminary/` | `PGLS_frontal_scaling.py` |
| `multimodal_PET/` | PET group launchers (CERMEP, Tremblay), PET inter-species profiles |
| `Archives/` | former Figure 4 (network QC) and older exploratory scripts |

Engines kept unchanged at this level: `ednix_bids_tools.py`, `EDNiX_figures.py`,
`_0_extract_data_for_analysis.py`.

The run selection itself (AFNI group maps, consensus selection, `07_state`) is a standalone
module at the repository root: `Statistics/Group_fMRI/run_selection/` (`launcher.py`,
`config_ednix.py`, `compare_states.py`).

## Traceability: manuscript number -> stats cell -> code line -> data

    python run_paper.py                                         # (re)compute every stats file
    python validation_morphometry.py                            # Fig. 2 validation numbers
    python paper_extra_stats.py                                 # Fig. 2 scaling, Fig. 6c
    python validation/paper_claims.py /path/to/EDNiX_PaperV3_Claude_v11.docx

`validation/paper_claims_registry.py` lists each number of the text (the words just before
it, the stats file / sheet / row / column that holds it, the function and line that writes
it, the datasets it must come from) and the Methods statements to check against the code.
`paper_claims.py` reads the .docx (tracked insertions included), finds each number, compares
it with the stats file at the precision written, locates the code line (AST), flags stats
older than the code, and lists every number of the Results and legends that no entry
covers. Report: `<PAPER_DIR>/Traceability/paper_claims_report.xlsx|md`.
Status: OK, MISMATCH, PENDING ([XX] in the text: the computed value is given), NOT_IN_TEXT
(sentence rewritten: update the prefix), NO_SOURCE (stats not computed yet).
Covered now: Fig. 2 validation, Fig. 3, Fig. 4 b-e, Fig. 6, Supp. 8, 9, 13, 13b, 17c. To add: Fig. 4a, 5, Supp. 12, 14, 16, 17 (2026-12-07 numbering).
