# Changelog

## fMRI: runs without enough degrees of freedom excluded, high-pass only, V1 seed, manual mask header, December 2026

- **Degrees of freedom**: a run left with fewer than 30 degrees of freedom at step 7 (uncensored volumes - regressors - filter regressors; new parameter `run_min_dof`) is now excluded like a run with too much censoring: no residual, `run_excluded` and `exclusion_reason` in its FD json, steps 8-11 and 13 without it, QC of step 12 kept. The exclusion holds for every denoising method (same runs with and without GSR): step 7 now runs for all the methods before step 8. Before, only a negative or null count was detected, the run was logged as failed and step 8 stopped the whole job on its missing residual (Mouse, Zhu). Any other error of step 7 now stops the job at step 7 with its cause, whatever `EDNIX_STRICT` says.
- **Band**: the func launchers use `band='0.01'` (high-pass only) again instead of `'0.01 0.25'`. At short TR the low-pass took more degrees of freedom than the censored runs had (TR 1 s: 74 of 110 volumes). The frequencies kept therefore go up to the Nyquist of each dataset. **Results change at TR < 2 s: step 7 and later.**
- **Seeds**: V1 (131, `['EDNIxCSC', 3]`) added to the retrosplenial seed of the func launchers (not Bat, which has no EDNiX atlas).
- **Manual functional mask (step 3)**: a `*_final_mask` with the matrix and voxel size of the mean image but other axes and another field of view (header lost when the mask was saved) is refused: it was mirrored and shifted by `3dresample`, up to 80 mm in two dog datasets. Same axes but more than one voxel away: warning.
- **PET**: `Launcher_fdg_Macaque_FDG_Garin.py` runs step 1 (`Skip_step = ['pvc', 9]`, as the other PET launchers); its outputs were missing after a reset.

## fMRI: aCompCor components chosen on the analysis band, December 2026

- The WM / CSF time series of aCompCor were only high-passed before the PCA, while the regression keeps the band (`'0.01 0.25'` since #147). At TR < 2 s the components followed the noise above 0.25 Hz that the filter removes anyway, and captured less in-band noise (same mechanism as the old pre-filter issue). `_tissue_timeseries` now also removes the frequencies above the low-pass (orthonormal DCT-II on all volumes, `_lowpass_dct`) before the high-pass and the PCA. No change when the low-pass is at or above Nyquist (TR 2 s datasets: identical results). **Results change: step 7 and later for TR < 2 s.**

## fMRI: one band for all species, Pearson matrices on uncensored volumes, FWHM in QC, December 2026

- **Band**: every func launcher now uses `band='0.01 0.25'` (was `'0.01'`, high-pass only). With a high-pass alone each dataset kept frequencies up to its own Nyquist (0.25 Hz at TR 2 s, 0.71 Hz at TR 0.7 s with respiration in the band), a dataset-dependent difference in what the correlations measure. 0.25 Hz = lowest Nyquist of the paper datasets: no change at TR 2 s, high frequencies removed at shorter TR (more filter regressors: check the DOF lines of the step-7 log). **Results change: step 7 and later.**
- **Step 10 matrices**: `'correlation'` (and `'covariance'`) now use the sample (Pearson) estimate; nilearn's default Ledoit-Wolf shrinkage, whose amount depends on the number of volumes and regions, is kept only for `'partial correlation'`. Censored volumes (exact zeros of `3dTproject -cenmode ZERO`) are dropped before the estimate (`kept_volumes`). Seed maps (step 11) were not affected (their kept volumes have zero mean). **Results change: step 10 and later.**
- **Step 12 FWHM**: `fwhm` is now the effective FWHM in mm of `3dFWHMx -acf` (last value of line 2 of `*_FWHMx.txt`, `read_fwhm_acf`). It was the 4th column of the 2nd row of the `.acf.txt` curve, a unitless ACF value (~0.2; e.g. 0.20 instead of 1.64 mm in an awake macaque run).

## Manual masks kept on relaunch, CT launcher, December 2026

- **Manual study-template mask carried over**: `existing_template.check` (study template rebuilt, `stytemplate_existing` 'backup' or 'delete') moved the whole `sty_template`, the hand-drawn template mask included; with `template_skullstrip='Manual'` the template was then skull-stripped with a whole field-of-view mask, without any error (Zhu, Zhu_nolong, Bat). The manual mask (first found: `derivatives/acpc/volumes/masks/studyTemplate_final_mask`, `derivatives/tmp/studyTemplate_mask_desc-manual`, `derivatives/tmp/studyTemplate_mask` when `template_skullstrip='Manual'` or its sidecar says manual) is now copied into the new `sty_template` as `studyTemplate_final_mask`, which the skull strip takes first and resamples onto the new template. Check the template QC: the mask was drawn on the previous template.
- **`skullstrip/manualmask.do`**: `preftool='ITK'` (default, all launchers) now opens ITK-SNAP (it matched nothing: no editor was ever opened). When a manual mask is needed, none exists and no editor can be opened (no display, run_all / nohup), an error is raised instead of going on with the whole field of view. An automatic mask shown for checking (`check_visualy_final_mask=True`) is kept as it is when no editor opens. Dog and Dog_Knee anat launchers: `check_visualy_final_mask=False` (it was a no-op; with 'ITK' recognised it would open ITK-SNAP for every dog).
- **CT CERMEP launcher**: `Skip_step=[2]` (was `[1, 2]`: after a reset the reoriented CT of step 1 was missing and every session failed at step 3).

## fMRI: censoring without the previous volume, GSR sensitivity method, step 12 guard, December 2026

- **Censoring "LN"**: by default only the volume that ends a displacement above the FD threshold is censored (`fd_censor_prev=False`, new launcher parameter; `fd_level='loose'` unchanged). Before, the volume before it was censored too, which nearly doubled the censoring of the runs that move (Scooby 44 % vs 32 %). Between-run QC-FC (edges with P < 0.05, Spearman FC vs run mean FD, Parkes et al. 2018; 10 runs per dataset): awake macaque BenHamed 13.3 % -> 8.0 %, dog Boch_K9 3.2 % -> 3.6 %. `fd_censor_prev=True` restores the previous rule (sensitivity analysis). The rule is in `fd_censor.censor_vector` (step 1 and Supp. Fig. 7 use it), and `censor_prev` is written in the FD json of each run. **Results change: step 1 (censor files) and every later step must be run again.**
- **GSR sensitivity**: new denoising method `'fMRIPrep_style_GS'` = `'fMRIPrep_style'` + global signal (mean in the brain mask), whatever `extract_GS` says. The paper launchers (all except Bat and Human Park) now use `post_treatment_method=['fMRIPrep_style', 'fMRIPrep_style_GS']`: the main outputs are unchanged, GSR goes to the `*_fMRIPrep_style_GS` folders (`postprocessed_rs_fMRIPrep_style_GS`, `Stats_fMRIPrep_style_GS`, `QC_fMRIPrep_style_GS`). Steps 7-11 and 13 run twice. Warning when `extract_GS=True` makes both methods identical.
- **SBA seeds**: `panda_files_SBA` accepts region names of the label file of the species (exact name, abbreviation in brackets or name before the brackets: 'PFC' matches 'Prefrontal_cortex_(PFC)'; ID read per species; a name missing in a species gives a warning and no map). Func launchers: bilateral retrosplenial 162 (`['EDNIxCSC', 3]`, the `Paper/` seed) kept; left/right retrosplenial (`EDNIxCSCLR` 162/1162) and Putamen 164 removed; `['EDNIxCSC', 2]` + `['PFC', 'PMC', 'Thalamus']` (level 3, bilateral) added, not used by `Paper/`.
- **Step 12**: no crash when the template labels of step 9 are missing (every run of the session left out by the censoring: step 9 skipped); the template-space QC values are NaN and the rest of the QC is written.

## Paper: Supp. Fig. 15, values used / not used by the run selection, December 2026

- New section `supp15` (`fig4_maps/analyses.value_halves`, `fig4_maps/paper_panels.supp15_figure`): the profile values are split into A, those the selection score uses (the `INVARIANCE_VALUE` most invariant across species), and B, the others. For each half, on the all-runs 3D maps as Fig. 4: species fingerprints and common profile, dataset x dataset similarity of the LOSO residuals, K_mult (exact P over the 7! species permutations), r same / different species, sibling hits; against 1000 random partitions of the same values into halves of the same sizes (A - B vs the random differences, two-sided). Selected runs in the tables only. The invariance is computed across species, so A is the least species-specific half by construction (said in the legend, `Supp_Fig_15_legend.txt`).
- Supplementary figures 15-17 become 16-18 (sections, folders, claims registry labels, validation).
- `run_final.py --root-suffix S --paper-name N`: figures of the selection `<root>_final<XX>_S` into a new paper folder; an existing folder is refused.

## fMRI: aCompCor masks away from grey matter, PCA on uncensored volumes, December 2026

- The aCompCor white-matter and ventricle masks were eroded by one *anatomical* voxel, then resampled to the functional grid: at the functional resolution 56-89 % of their voxels touch grey matter (awake macaque 1.25 mm, dog, marmoset), and in the macaque the components removed neuronal signal (V1 homotopic r 0.74 with motion regressors only, 0.12 after step 7).
- `fMRIPrep_style` now keeps the voxels at least `acompcor_gm_distance` functional voxels (in-plane size, default 2) from the grey matter (`WBGmask` ∪ `Gmask` of the functional space), relaxed by 0.5 voxel down to 1.5, then the mask as given, below 10 voxels (`modalities/fMRI/compcor_masks.py`). Masks used: `<run>_desc-acompcor{WM,CSF}_mask.nii.gz`; counts and distance in `*_tissue_regressors.json`.
- The PCA is computed on the uncensored volumes only (`acompcor_exclude_censored=True`; components 0 at censored volumes, which 3dTproject ignores): the censored high-motion volumes dominated the leading components (macaque V1 homotopic r 0.12 -> 0.44 with this change alone).
- `acompcor_gm_distance=None, acompcor_exclude_censored=False` restores the previous behaviour. **Results change: step 7 and every later step must be run again.**

## fMRI: relative erosion of the atlas regions (steps 10 and 11), December 2026

- Step 10 eroded every region by 2 voxels as soon as one voxel was left (`erode_atlas_labels(max_iter=2, min_voxels=1)`): at the functional resolution the cortex (1-3 voxels thick) was reduced to a skeleton of a few voxels and the matrices fell to r ~ 0 in every species (macaque BenHamed run: 1647 voxels left for 60 regions, mean r 0.009 against 0.080 with the regions whole). Step 11 eroded the seed by 1 voxel whenever more than 10 voxels were left (marmoset / rodent retrosplenial seed: 12-30 % of its voxels kept).
- New rule, both steps (`modalities/fMRI/roi_erosion.py`, launcher parameter `roi_erosion`, default 0.5): each region is eroded by the largest number of voxels (<= 2) that keeps at least 50 % of it and at least 10 voxels, else it is kept whole. `roi_erosion=None`: no erosion. `erod_seed=False` still keeps the seeds whole. Voxels kept per region in the diary and in `*_filtered_eroded.json`.
- **Results change: steps 10-11 (then 13-14) and every analysis of `Paper/` reading the matrices or the seed maps must be run again.**

## fMRI: head-motion censoring at the scale of each species, December 2026 (PR #124)

- Framewise displacement is the FD of Power et al. (2012) (L1 norm of the 6 changes, rotations as arcs on a sphere of radius r), with r = 50 mm for a human (fMRIPrep) scaled by the linear size of the brain, r = 50 mm × (M / M_human)^(1/3), M from a table of adult brain masses (`modalities/fMRI/fd_censor.py`, `SPECIES_BRAIN_MASS`). The threshold scales with r: `fd_level` `'strict'` / `'medium'` / `'loose'` (default) = 0.2 / 0.3 / 0.5 mm in a human (macaque 0.077 / 0.116 / 0.193 mm). `fd_threshold` (mm) and `fd_brain_volume_cm3` override the rule. Floor: 0.1 voxel.
- Before: Euclidean FD, r = radius of the sphere of the brain volume, threshold 0.5 mm × (r / 65.9)^0.5 clipped to [0.1, 0.5] mm (more lenient than fMRIPrep, 1.5 times more in a macaque than in a human). **Results change: step 1 and every later step must be run again.**
- Run exclusion after censoring: more than 50 % of the volumes censored (`run_max_censored`), or a run of at least 5 min with less than 5 min left (`run_min_minutes`, Power et al. 2014) -> left out of steps 7-11 and 13, QC still written; a session without any run left skips those steps.
- Step 1 writes `<run>_space-func_desc-fd.1D` / `.json` and warns when the head in the EPI is more than 4 times the species brain in linear size (header voxel size not in mm).
- QC: step 12 `mean_fd` is the Power FD (Jenkinson FD in `mean_fd_jenkinson`), with the threshold, level, r and exclusion; FD panel scaled to the threshold with an axis in % of r, rotations in mm at r; step 14 violins not cut, p < 0.001.
- Documentation: `docs/functional_pipeline.md` (Motion and censoring), `docs/quality_control.md`, `docs/guide/fmri.html`, parameter reference regenerated.

## Anatomy: AC-PC and skull strip within the BIDS, study-template overwrite guard, December 2026 (PR #125)

- `Align_img_to_template='IntraBIDS'`: only the reference session is aligned to the template (similarity, scale removed); the other sessions through the `IntraBIDS` skull-strip registration composed with the reference AC-PC. The AC-PC rotation search is rigid (it was affine: AC-PC matrices could contain a scale).
- Skull strip `IntraBIDS` / `IntraBIDS_<n>` (`modalities/anat/skullstrip/intrabidsmask.py`): mask of the reference session carried to each subject (step 1 rigid + dilation, step 2 affine + SyN + closing).
- `stytemplate_existing='backup'` (default) / `'delete'`: what to do with an existing `sty_template` when it is rebuilt; no prompt, works with `nohup`.
- `BASE_SS_anat_res.nii.gz` rebuilt when the template changes (it was reused from another template); `itk_1` QC drawn on the native mask.

## Paper: final figures, December 2026 (PR #123, this PR)

- Fig. 4: one message on the 3D group maps (a common profile + dataset radars wrapped around it, b K_mult + c residual similarity as one figure, d held-out split-half, e amplitude ratio). Fig. 3 g-l: association vs primary cortex (former Supp. 11). Fig. 6 f = human - macaque (painted on the human brain), g short spoke names.
- Contrasted species palette (`paper_style.SPECIES_COLORS`: Human vermilion, Macaque purple; minimum CAM02-UCS distance 30.0, deuteranopia 19.8 instead of 3.7): every species-coloured figure changes.
- Supp. 15 = FDG difference of every pair of datasets (the subject-pair similarity is retired as section `fdg_pairs`). Supp. 16 = head-motion censoring at the scale of each species (`library/fd_censoring_figure.py`, numbered 17 in PR #124); the awake / anaesthetised figure is retired as section `state_maps` (runnable by name).
- Supp. 16 was not drawn with matplotlib < 3.10 (lock of `venvEDNiX`: 3.9.2, `boxplot(orientation=...)` TypeError; the statistics were written): horizontal boxes now use `vert=False` before 3.10. Test `Paper/tests/test_fd_censoring_figure.py`.

## Cross-species U-Net V2 skull-strip, November 2026

- Two anatomical skull-strip methods, `muSkullStrip_cross_speciesV2` and `muSkullStrip_cross_speciesV2_dil`: same post-processing as `muSkullStrip_cross_species` / `_dil` (hole filling, and for `_dil` a 10-voxel dilation followed by a 10-voxel erosion), with the fine-tuned model `model-legacy-ep9` (to place in `NHP-BrainExtraction/UNet_Model/models/`). The V1 methods are unchanged.
- `Unetmask.do` stops with a clear error naming the expected path when the model file is missing (before, `muSkullStrip.py` failed and the run stopped later on a missing `*_pre_mask.nii.gz`).

## FreeSurfer licence supplied by the user, November 2026

- The released `freesurfer_NHP.sif` no longer contains a FreeSurfer licence key (a key is personal and may not be redistributed). `Tools/Load_EDNiX_requirement.py` looks for the user's licence (`FS_LICENSE`, `~/license.txt`, `~/.freesurfer/license.txt`, `<EDNiX>/license.txt`, `Singularity_library/Singularity/license.txt`), mounts its folder and passes it to every container as `FS_LICENSE`. When none is found it prints a warning and keeps the previous behaviour, so older images that carry their own key still work. The FreeSurfer binaries are unchanged.
## PET / CT QC contour refreshed, November 2026

- `coreg2anat.qc_contour` (PET step 6, CT registration QC): the head contour of a target without brain mask (study template) is cached in `QC/<target>_desc-qccontour_mask.nii.gz`; it is now recomputed when it is older than the target image or not on its grid. Before, a study template rebuilt after the first run kept the contour of the old template (large, shifted outline on `*_space-studyTemplate_pet.png` although the registration was correct; seen on the macaque FDG 3v2 sessions). QC images only, no result changes.
- Test `test_qc_contour_follows_a_rebuilt_study_template`.

## PyTorch build matched to the NVIDIA driver, November 2026

- `Tools/setup_venv.sh --freeze` records the build of the frozen venv's torch in the lock (`# torch-index: https://download.pytorch.org/whl/cuXYZ`); the install takes torch from that index, so the CUDA build of the validated environment is reproduced instead of the default PyPI build (CUDA 13.2 for torch 2.15, unusable with a CUDA 12.0 driver such as gpu-07-01's: `torch.cuda.is_available()` False).
- `pip check` no longer stops the install when pip itself cannot parse a wheel tag (InvalidTag on `itk-5.4.4.post1`, abi3 tag, with recent pip): warning; real dependency conflicts still stop it.
- `--torch-index URL` to choose the torch build; warning at the end of the install when a GPU is present but torch cannot use it.

## fMRI: several denoising methods in one run, November 2026

- `post_treatment_method` takes a string (as before) or a list, e.g. `['fMRIPrep_style', 'Grandjean']`: steps 7-11 and 13 run once per method. The first method writes the usual folders (`postprocessed_rs`, `Stats`, `QC`), so the analyses that read them are unchanged; each other method writes `postprocessed_rs_<method>` (acpc-func, acpc-anat, templates/<reference>), `Stats_<method>` and `QC_<method>`. Step 12 runs for the first method only. Names are checked (case ignored, no duplicate) before any subject is processed.
- Default of `preprocess_fmri` is now `'fMRIPrep_style'` (was `'Grandjean'`; every example launcher already set `'fMRIPrep_style'`).
- `post_treatment_method='None'` = no denoising (input copied as residual), replacing `do_not_correct_signal=True`; the flag still works, with a deprecation warning, and still overrides the method(s).
- `_10_Correl_matrix.correl_matrix`, `_11_Seed_base_many_regionsatlas.SBA`: optional `stats_name='Stats'`; `_14_fMRI_QC_matrix.fMRI_QC_matrix`: optional `stats_name='Stats'`, `qc_name='QC'`. GUI: `'None'` added to the choices. Docstring of `preprocess_fmri` lists every method.

## Paper: V4 figure numbering in the documentation, November 2026

- `Paper/analysis/README.md`: figure -> code table rewritten with the V4 numbering (Supp. 7 FreeSurfer, 8 longitudinal vs cross-sectional, 9 human association vs primary, 10-14 run selection, 15 FDG pairs), current Fig. 1, 4 and 6 panels, coverage of `paper_claims`.
- `run_paper.py`, `paper_data.py`, `sensitivity_analysis/fmri_selection/README.md`: run selection feeds Supp. 10-14 (was 8-12).
- `paper_claims_registry.py`: display labels of the human association claims (Supp. Fig. 7 -> 9) and of the ablation claims (Supp. Fig. 15g/h -> 8g/h); ids and sources unchanged.

## Reproducible Python environment, November 2026

- `requirements.txt` now lists every third-party import of the code: added `torch` (U-Net skull-stripping `muSkullStrip_*`, run with the venv's `python3`, used by the Bat, Lemur and Macaque imagina launchers; `Tools/UNet_Model_training.py`), `nitransforms` (`modalities/fMRI/motion.py`) and `lxml` (`paper_claims.py`); `pybids` and `tqdm` removed (no longer imported after the release cleanup); compatible lower bounds for every package.
- `requirements-lock.txt`: exact versions of all packages (direct and transitive). `Tools/setup_venv.sh` builds `venvEDNiX` from it (`--cpu`, `--dev`, `--unlocked`, `--venv`, `--python`), checks it (`pip check`, imports; works without `ensurepip`: falls back to virtualenv or to pip from its PyPI wheel) and, with `--freeze`, rewrites the lock from a validated venv.
- `Tools/check_requirements.py` + `tests/unit/test_requirements.py`: AST scan of every import; fails when a package is missing from either file.
- CI (`tests.yml`) installs the lock through `setup_venv.sh` instead of the unpinned `requirements.txt`.
- `docs/installation.md`: setup, lock update, table of the programs outside pip.

## Public release cleanup, November 2026

- Development residue removed (kept on branch `dev-archive` = master `b77008e`): every `Archives/` folder, `Exemples/Study_Zhu_Garin`, `EDNiX_orchestrator.py` (replaced by `run_all_ednix.py`), the quick-test launcher, `Launcher_anat_Macaque_imagina_custom.py` (byte-identical copy saved by the interface), calibration and diagnostic scripts of `analysis/validation`, unreferenced modules (`old_orient_correct`, `FS_modif`, `WB_nuclei`, `EDNiXpath`, `check_timing`, `WB_matrices`, `Clean_BIDS`, `add_atlas_to_spec`, `fille_atlases_whole`, `Plot_intespecies_surfaces`, `adapt_template.ipynb`, `_Group_anal_3dLME_dvt_SBA`), `docs/PET_CT_review_journal.md`. `*_custom.py` (launchers saved by the interface) is git-ignored.
- `Paper/`: the code of the article moved out of the examples: `Exemples/Study_EDNiX/analysis` -> `Paper/analysis`, `Exemples/Study_EDNiX/atlases` -> `Paper/library_build`, `rebuild_all_ednix.py` -> `Paper/`, `run_selection/config_ednix.py`, `launcher.py`, `validation/` -> `Paper/run_selection/`, figure tests -> `Paper/tests` (in `testpaths`). Imports `Exemples.Study_EDNiX.analysis` -> `Paper.analysis`.
- Shared by the pipeline and the paper, moved to the core: `ednix_bids_tools.py` -> `Tools/`, `Atlas_nomenclature.py` -> `atlases/`.
- No machine-specific path left outside `Paper/`: example launchers find `MAIN_PATH` from their location and read the datasets under `DATA_ROOT` (`EDNIX_DATA`, default `<EDNiX>/data`; `Tools/ednix_paths.py`), `opj(DATA_ROOT, '<Species>/<BIDS>/')`; `run_all_ednix.py` and the interface resolve it the same way. `run_selection`: `selection.CONFIG` has no local default (`OUTPUT_ROOT` required; `CLASSIFICATION_PATH`, `TREE_PATH`, `BRAIN_MASS_XLSX` = None), `group_maps.configure()` sets datasets / output / Singularity binds (paper values in `Paper/run_selection/config_ednix.py`, identical to before), `compare_states.py OUTPUT_ROOT`, dead copy of `main()` removed from `group_maps.py`. `UNet_Model_training.py`, `label_translate.py`, GUI docs: generic paths.
- `Check_pet_boundary.py` -> `Tools/pet_boundary_summary.py <bids_dir> [--fwhm]` (dataset-level 95 % CI of the boundary offsets; the per-session check stays in PET step 6).
- `LICENSE` (Apache-2.0), `CITATION.cff`, `Paper/README.md`; README and `docs/launchers.md` updated.

## PET / CT study template start, November 2026

- `studyT.initial_template`: `ants.build_template` now starts from the mean of the session images registered rigidly to the first one, on a grid of its spacing and axes, of the largest extent of the images + 15 mm per side, centred on the centre of mass of the first image (order of sammba-mri `anats_to_common`: centring, rigid, then affine / non-linear). ANTsPy's default start, the unaligned sum of the images on the grid of the first one, made shifted copies of the brain when the heads sat at different scanner positions; the template drifted out of that grid (macaque FDG brain template cut on 3 faces by ~12 mm; reproduced on the phantom with 15 mm offsets, with SyNRA and TRSAA). Used by the PET (step 2) and CT (step 2) study templates; CT images are shifted to >= 0 for the start only.
- Test `test_brain_study_template_is_not_cut_when_the_heads_are_offset` (fails on the previous start).

## PET brain study template and 3v2 bridge, November 2026

- Step 2: when every session has a manual brain mask (`use_manual_mask=True`), the PET study template is built from the brain of the session means (`manualmask.masked_image`: mean x manual mask dilated by `pet_mask_dilate_mm`, cropped to its bounding box + 5 mm, same world coordinates; `<session>_desc-reorient-mean-brain_pet.nii.gz`), sidecar `BrainMasked: true` (`studyT.is_brain_masked`). Before, the template was built on the whole field of view (bed, body, extracerebral uptake) even with `crop_for_MoCo='mask'`, whose box only restricted the MoCo metric. Masks for some sessions only: whole-FOV template, warning.
- Step 6, scenario 3v2: with a brain template, the brain of each motion-corrected session mean (`<session>_desc-MoCo-mean-brain_pet.nii.gz`) is registered to it.
- `preprocess_pet(pet_template_bridge=True)`: group step `bridge` for scenario 3v2 (no CT, no anatomy). The skull-stripped reference template is registered to the PET study template (`bridge.run(pet_template=...)`, no CT step), every session receives the reference target and the atlases / brain mask of the reference template in its PET space, and steps 9-10 also export to `templates/<reference>`, as for the anatomy. `False` keeps the previous behaviour (study template only, no atlas). 2v2 and 3v2 sessions in the same run are refused (one bridge per study template).
- Tests: `test_pet_study_template_bridged_to_the_reference_3v2`, `test_masked_image_keeps_the_world_coordinates`, 3v2 manual-mask test extended.

## Beginner / developer guides, November 2026

- `docs/guide/`: one HTML guide per modality (`anat.html`, `fmri.html`, `pet.html`, `ct.html`) and an index. Each stage: why, inputs, outputs, method, what to inspect, next stage, module and entry point. Checked against master of 13 November 2026 (sphere step, V2h surfaces, pial cap, `tissue_relabel`, `SyNadaptive`, surface QC, one-shot SDC in fMRI step 5, fMRIPrep_style without DCT regressors, MELODIC 1-based selection, PET manual masks, resets, `run_all_ednix.py`, `QC_report`).
- `docs/index.md`: landing page for GitHub Pages (source: `master`, folder `/docs`).

## PET manual brain masks, November 2026

- Brain mask drawn by hand on the raw PET of a session, stored like the functional masks (`func/raw/masks/`): `<BIDS>/sub-*/ses-*/pet/raw/masks/<session>_desc-manual_mask.nii.gz` (`<session>` = `sub-X_ses-Y_trc-FDG`). New module `modalities/pet/manualmask.py`: the mask is brought into the reoriented space after step 1 (`pet/orig/masks/<session>_space-orig_desc-manual_mask.nii.gz`; voxel array kept when step 1 only rewrote the header, world transform + nearest neighbour when it resampled the image).
- `preprocess_pet(use_manual_mask=True)`: the manual mask becomes the brain mask of the PET space (bratio, skull-stripped dynamic image) and replaces the brain of the atlas. Before, scenario 3v2 (PET study template, no anatomy, no atlas) had no brain mask at all: `bratio=True` only wrote a WARNING.
- `crop_for_MoCo='mask'`: head box of steps 4-6 = bounding box of the manual mask + 10 mm (no freeview, step 3 skipped); `'auto'` uses it when there is no crop of the study template. `pet_coreg_mask='manual'`: dilated manual mask as moving mask of the PET -> anatomy / CT registration.
- Tests `tests/unit/test_pet_manualmask.py`.
## Faster relaunches, cleaners, QC reports, adaptive human registration, library V2, November 2026

- Anat: the spherical registration (`mris_sphere`, `mris_register`, `mris_jacobian`, `mris_ca_label`) is a separate step `sphere` (`FS_surf.Wsphere`); step 11 keeps white, inflation and curvature. `sphere` is added to `Skip_step` of the example anat launchers. Without it, steps 14–15 skip the fs_LR / BALSA resampling and `fs_extras` (warning) and the T2w pial runs with `-noaparc`. `atlases/template.modif` (library) still runs it.
- Checkpoints (`Tools/ednix_checkpoint`): step 14 checked `sphere.reg` (now `ribbon.mgz` + `?h.mid`), `flat_map` checked `lh.flat`, which is never written (now `?h.full.flatten.patch.3d`); new `sphere` check; step 11 also checks `?h.sulc`.
- Cleaners before a relaunch for anat, PET and CT (`modalities/<modality>/_000_Data_Reset`, engine `Tools/data_reset`), same rules as the func cleaner: raw BIDS and manual files kept, one preview, one `YES` per batch; anat `scope='surfaces'`, PET/CT `keep_registration`. Reset block (`RESET_BEFORE_RUN`, `RESET_DRY_RUN`) in every example launcher; `EDNIX_SKIP_RESET=1` disables every reset.
- `Exemples/Study_EDNiX/run_all_ednix.py`: runs all example launchers as a dependency graph (anat → CT → PET, anat → func per BIDS folder), split by subject within a core budget, longest first, one log per job, then the QC reports.
- `Tools/QC_report`: subject recap pages, an all-subjects page (robust-z outliers, thumbnails), a dataset page and `QC/EDNiX_BIDS_summary.xlsx` (acquisition with TR checks, status, metrics); surface QC figure at step 16; `study_summary` across datasets.
- `SyNadaptive` registration (`modalities/anat/registration_adaptive.py`): SyNCC, refined by a compliant masked SyN only when the overlap / folding checks fail; decisions in `*_adaptive_QC.json`. Experimental: in the BIDS_Park calibration on independent labels (`validation/calibrate_synadaptive.py`) the refinement did not improve the overlap, so the human launchers keep `SyNCC`.
- `tissue_relabel` option of the `coreg` block (`modalities/anat/tissue_relabel.py`, step 8): GM/WM/sulcal CSF of the warped seg-4FS ribbon re-decided by a prior-guided intensity mixture (T1w/T2w), parameters in cortical-thickness units, skipped when GM/WM are not separable; QC in `QC/tissue_relabel/`. Off by default; enabled in the Human and Macaque example launchers (Human calibration: label Dice +0.025 in 5/5; degraded Rat and Marmoset, low GM/WM contrast).
- Surface method `V2h` (default, `modalities/anat/freesurfer/preFS.py`): synthetic `brain.mgz` with non-overlapping CSF/GM/WM intensities, hippocampus/amygdala in the GM class, pial search capped at 3 real mm (`FS_surf.Pcreate(max_fs_mm=...)`), for the subjects (step 10/12) and the library templates (`atlases/template.modif`); Marmoset template now rescaled as a small brain in `build_library_V2.py`. `preFS.SURFACE_METHOD = 'legacy'` keeps the v1 behaviour. Existing surfaces must be rebuilt (steps 10–12) to benefit.
- `Exemples/Study_EDNiX/rebuild_all_ednix.py`: library V2 build → verify → swap → BIDS reset → `run_all_ednix.py`, one confirmation, detached, stops before any reset if the library fails.
- `Exemples/Study_EDNiX/atlases/build_library_V2.py`: versioned copy of the atlas library, surfaces rebuilt per species in parallel, surface QC per species, manifest (git commit, versions, parameters, sha256), `--verify`. `template.modif` gains `library_path`, `smallbrain_factor`, `sphere`.

## Figure XX: multimodal multi-species profiles, October 2026

- `Exemples/Study_EDNiX/analysis/Figure_XX_multimodal.py` + `multimodal_profiles.py`: (A) group-mean bratio surfaces of human and macaque on one shared colour scale; (B) cross-species bratio of the level-2 cortical regions (bilateral), bars and permutation / FDR statistics of `Plot_interspecies_regional_profiles`; (C) one radar per species with the within-subject z-scored profiles of morphometry (% of brain volume, ventricles / CSF excluded), FC (average connectivity, mean Fisher z) and metabolism (bratio). Region names mapped to the canonical names of `Atlas_nomenclature`; `LEVEL` is the 1-based hierarchy level (volume `LEVEL-1` of the 4D atlases). Article species colours. Tests `tests/unit/test_multimodal_profiles.py`.
- `Plot_interspecies_regional_profiles.draw_bars` (axis-level bars, used by `plot_bars` and panel B) and `colors=` overrides of the species colours.
- `pet_surface.render_pet_surfaces(ranges=...)`: fixed colour scale per map (same bratio scale across species).

## PET group means for small groups, October 2026

- `pet_group.run_group_mean`: group mean, SD and coefficient-of-variation maps of PET images in a template space (any n >= 1, no statistics), with the analysis mask and smoothing of `run_group_analysis` and one value per subject; `pet_roi_group.run_roi_mean`: regional means / SD / CV per region (regions of >= `min_voxels` PET voxels). For a species with a few animals, e.g. the mean brain ratio projected on the surfaces (`pet_surface.render_pet_surfaces(..., maps=['mean_all', 'cv_all'])`).
- Design names with `_` (`'one_sample'`) are accepted by `run_group_analysis` / `run_roi_analysis`; an unknown design lists the valid ones.
- `Launcher_PET_group_Tremblay.py`: group mean of the brain ratio, its surfaces and the regional means; the GLM runs only with `RUN_GLM = True` and at least `MIN_SUBJECTS` animals.

## PET group analyses: nilearn-independent resampling, October 2026

- `Statistics/Group_PET` resampled with `nilearn.image.resample_to_img(..., force_resample=True, copy_header=True)`: these keywords exist only from nilearn 0.11, so with an older nilearn (`requirements.txt`: `nilearn>=0.9`) the analysis stopped with `TypeError: unexpected keyword argument 'copy_header'`. Resampling now uses `nibabel.processing.resample_from_to` (`pet_group.resample_to_ref`; trilinear for images and probabilistic masks, nearest neighbour for labels and binary masks; 0 outside the field of view). Images on another grid are now resampled trilinearly, as the log already said, instead of with the cubic spline of nilearn's `'continuous'` (no overshoot at the brain edge). Tests pass with nilearn 0.10.3 and 0.14.1.

## PET group analyses of dynamic runs, October 2026

- `pet_group.collect_images` / `pet_roi_group.collect_roi_tables`: `desc='bratio'` (or `'SUV'`) also finds the `desc-bratio-mean` images and tables of dynamic runs (and the reverse); each session uses the one it has and the choice is printed. Before, a dynamic study failed with `no image with desc-SUV`.
- The session is read from the `ses-<label>` folder when the file names have no `ses-` entity (BIDS_Tremblay: `sub-X_trc-FDG_...` in `ses-control2/`); it was empty.
- Covariates are optional (`covariates=None` or `[]`). When no column is needed (one-sample, paired on sessions, two-sample with the new `group_assignment={group: [IDs]}`), `participants.tsv` / `sessions.tsv` are not read; in `run_group_analysis` and `run_roi_analysis`.
- The ID column of `participants.tsv` / `sessions.tsv` may be `participant_id` / `session_id` or `subject`, `sub`, `id`... (or a first column of `sub-` values); otherwise the error lists the columns found. A missing covariate lists the available columns. `n/a` values are read as missing in numeric columns.
- `Launcher_PET_group_CERMEP.py` runs on the brain ratio (`desc='bratio'`, no second normalisation) instead of SUV with the cerebellum reference; new `Launcher_PET_group_Tremblay.py` (macaque, dynamic FDG, same model, checks the columns and the number of animals first).

## Unit tests green again, October 2026

The `tests` workflow had been failing on master since 6 October (28 tests on Python 3.11).
- `extract_exterior_CSF` had been removed from `signal_regression` / `preprocess_fmri`: the AFNI emulator of the tests still passed it (21 `test_post_ttt` failures), `Launcher_func_Dog.py` still passed it (removed), and its test now checks that the option no longer exists (it used to be refused with an error).
- `preprocess_pet`: the `coreg_transform` entry of the docstring was written as code, so the parameter reference and the interface did not see it.
- Interface QC test updated to the current `qc_scan` paths (relative to the BIDS folder).
- PET tests: `ants.config` exists only from antspyx 0.6; the hand-built options of the end-to-end test lacked `coreg_transform`.

## PET group analyses, October 2026

New `Statistics/Group_PET` (documentation: [docs/group_analysis.md](docs/group_analysis.md#pet-group-analyses); example `Exemples/Study_EDNiX/analysis/Launcher_PET_group_CERMEP.py`; tests `tests/unit/test_pet_group.py`):

- `pet_group.run_group_analysis`: voxel-wise one-sample, two-sample, regression and paired designs with covariates on the PET images exported to a template space; normalisation to the brain mean, to a reference region (same syntax as `reference_signal`) or none, with the normalising value tested between groups; analysis mask with coverage and the relative threshold of SPM (excludes CSF and background); smoothing restricted to the mask; cluster FWE by Freedman-Lane permutation (default) or AFNI 3dClustSim on the residual ACF; cluster table with atlas regions.
- `pet_roi_group.run_roi_analysis`: the earlier ROI scripts (drop regions with fewer than 10 PET voxels in any subject, division by a reference region, tables as Excel) on the regional tables of the PET space, with GLM and FDR per region.
- `pet_surface.render_pet_surfaces`: maps projected on the surfaces of the species with the SBA surface function, ribbon-constrained projection by default.
## Cross-species regional profiles, October 2026

- `Plotting/Plot_interspecies_regional_profiles.py`: gathers the ROI tables of the PET pipeline (`ROI_analysis/*_seg-<atlas>-lvl<k>_desc-<desc>_ROIs.tsv`) for several species and compares them on the regions of the EDNiX atlas (shared label table, so regions are matched by name). One subject = one sample (runs averaged), hemispheres merged by valid-voxel weighting or kept separate, optional ratio to reference regions or within-subject z-score. Regions kept when present in every species with >= 10 voxels per label in every subject (rule of the former `3_correct_atlas_for_small_V.py`); optional size threshold in FWHM units against partial volume. Per region, each species vs the reference species: permutation test (or Welch / Mann-Whitney), Hedges g with 95% CI, Benjamini-Hochberg FDR. Profile similarity: Pearson / Spearman r with subject-bootstrap CI, split-half reliabilities and noise ceiling. Figures: polar fingerprint + polar effect sizes, grouped bars with every subject, region-mean scatter; each with a .txt legend, plus an Excel workbook and a methods text.
- Example `Exemples/Study_EDNiX/analysis/PET_interspecies_profiles.py` (CERMEP human vs BIDS_Tremblay macaque, FDG). Tests `tests/unit/test_interspecies_profiles.py`.

## PET and CT pipelines, October 2026

Import of the PET engineer's version (`modalities/pet`, `modalities/ct`), reviewed and corrected: the detail of every change is in [docs/PET_CT_review_journal.md](docs/PET_CT_review_journal.md), the methods in [docs/pet_pipeline.md](docs/pet_pipeline.md).

- `modalities.pet._0_Pipeline_launcher.preprocess_pet` and `modalities.ct._0_Pipeline_launcher.preprocess_ct`: processing in the PET space, registration scenarios 1v1, 1v2a, 1v2b, 2v1, 2v2, 3v1, 3v2 (`Illustration/pet4.svg`), output folders of `Illustration/pet2b.svg`, bridge with the anatomy through `backtonative.get` as the functional pipeline, registration records.
- Motion correction within (two passes) and between runs; SUV (units, decay reference), SUVglu, ratio to the brain mean, time blocks; regional values and TACs; SRTM / Logan with the Turku tools (decay correction checked, reference TAC over the union of the voxels); partial-volume correction (PETPVC, scanner PSF); PET during fMRI runs; export to the AC-PC and template spaces.
- `Tools/getpath.py`: `pet()` and new `ct()` return the folders of `pet2b.svg` as dictionaries (only the PET / CT code used `pet()`).
- `Tools/roiStats.py` (numpy), `atlases/getlabels.py`, `FS_freeview.check_coreg` (from the engineer's suggestions; his `get_orientation.py` not taken: it reintroduced the left-right mirrors corrected in September; his `extract_filename.py` helpers not taken: unused).
- Interface: CT tab, PET / CT steps and options, PET / CT logs and QC. Example launchers `Launcher_pet` (BIDS_Tremblay, CERMEP) and `Launcher_ct` (CERMEP). Tests `tests/unit/test_pet.py`.
- Deep verification (22/10/2026, journal section 6) **[results]**: PET / CT of the same scanner space follow the world transform of the reorientation of the anatomy / CT (`3drefit -orient` re-signs the origins) and its head position (`same_space_window`); motion correction with a head mask for the metric (relative motion within 0.2-0.4 mm instead of 1.5-2 mm on a phantom); `SyNRA` by default for the template registrations; frame times counted from the injection; partial-volume correction with complete tissue classes and fractions; TACs of the kinetic models on the non-skull-stripped image; `DV_k2ref`; anatomy of another session and longitudinal reference session; `preprocess_data` refused.

## Code review, September 2026

48 corrections from a full code review. The PET module is unchanged (under development).
Entries marked **[results]** change pipeline outputs: re-run the affected steps before reusing numbers.

### Execution and robustness
- `Tools/run_cmd.py`: every command's return code is checked and failures are logged; `EDNIX_STRICT=1` makes the first failure stop the pipeline. Arguments are split with `shlex` (quotes, repeated spaces). `do()` reports the return code; `msg()` has a default colour.
- `nilearn.input_data` replaced by `nilearn.maskers` (`_10`, `_11`, `_12`): the functional pipeline imports with current nilearn.
- Broken imports fixed in `Load_BIDS_data_for_analysis`, `WB_matrices`, `FS_modif`, `anat/diary.py`.
- `Tools/Clean_BIDS.py` no longer deletes files when imported (code under `if __name__ == '__main__'`).
- `preprocess_fmri` warns about unknown keyword arguments (they were silently ignored); the confounds-length warning no longer crashes.
- Atlas label helpers moved to `Tools/atlas_labels.py`: the core no longer imports study scripts from `Exemples/`. `atlas4func` raises a clear error for `'all'` with a non-EDNiX reference.
- `Skullstrip_func`: commands go through `run_cmd` (failures visible); a bare `-dilate_input` that made `3dmask_tool` fail is removed.
- `Load_subject_with_BIDS`: excluded sessions (`list_to_remove`) no longer enter the study template or the longitudinal reference; unmatched filter entries are reported. `_3_make_template` reads the session from the path. **[results]**
- `_12_fMRI_QC`: invalid escape sequence fixed.

### Geometry and registration
- `Tools/check_nii.py`: grids are compared on dimensions, spacing, origin and direction (images with the same size but a shifted origin were combined voxel-wise); `comphd` requires origins within one voxel; `keep_header` refuses mismatched grids. **[results]**
- `Tools/get_orientation.py`: orientation mapping computed geometrically; 5 animal/scanner position combinations encoded a left-right mirror. **[results]**
- `transfoparams` / `load_transfo_parameters`: one independent block per step with the names the pipeline looks up (`SS1`, `SS2`, `SS3`, `between` were never found and fell back to a rigid registration). **[results]**
- Motion correction: stale transform files are removed before a run; motion matrices are re-estimated in the frame of the reoriented data when the orientation fix changed it (they were applied about the wrong axes). **[results]**
- `transfo_for_func`: one-shot resampling splits the series in memory (volume order no longer depends on file-name sorting).
- `do_anat_to_func=True` runs the non-linear functional-to-anatomical registration again (the block was commented out); `_8` finds the warp file. **[results]**
- Anatomical images resampled to the functional grid and study-template inputs use cubic interpolation (was nearest neighbour). **[results]**
- Jenkinson FD uses the brain radius of each subject (was 80 mm for every species); the affine matrix file stores `[R | t]`. **[results]**
- `backtonative`: correct transform name in the longitudinal linear branch.
- Field maps are read from their real location (`list_map`). **[results]**
- `templatefeat`: deterministic choice of the species atlas folder.
- `acpcalign` (3dAllineate option): linear interpolation during the optimisation. **[results]**

### Denoising and connectivity
- FD censoring threshold scaled with brain size (0.5 mm for a 1200 cm³ brain) instead of twice the voxel size. **[results]**
- `_7_post_TTT`: percent signal change uses the pre-regression mean; z-scoring uses uncensored volumes only. **[results]**
- `_10_Correl_matrix`: label-wise erosion really erodes up to 2 voxels; the resampling fallback works and checks labels. **[results]**
- `_14_fMRI_QC_matrix`: FC-specificity categories follow Grandjean et al. (2020). **[results]**
- `_6_Melodic`: selected components passed to `fsl_regfilt` 1-based (the previous component was removed); an empty selection copies the data. **[results]**
- `_adaptive_n4_correction`: B-spline spacing scaled with brain size (small brains were barely corrected). **[results]**

### Group statistics
- `_Group_anal_3dLMEr_SBA`, `_Group_anal_3dLMEr_Mirror`, `_Group_anal_3dTtest`: the cluster-size threshold is applied (it was only printed); `3dClustSim` uses the ACF of the model residuals; voxel threshold 0.001 by default; 3dLMEr sub-bricks found by label. **[results]**
- `_mask_utils`: the group mask keeps only voxels covered by every subject. **[results]**
- `EDNiX_longitudinal`: exact ML random-intercept model, likelihood-ratio test of the age effect (the minimum coefficient p-value was used), prediction basis with the fitted knots, full covariance for the band, correct marginal R². **[results]**
- `PGLS`: GLS confidence band and prediction interval, likelihood-ratio tests of lambda against 0 and 1, robust Benjamini-Hochberg. **[results]**
- `Select_cpmnt_number`, `Select_parameters_DicL`: component matching insensitive to sign. **[results]**
- `_Group_anal__func_DicLearn`: first image used as reference grid.

### Anatomy
- `FS_2_WB`, `WB_sphere_reg`: thickness, sulcal depth and curvature rescaled for brains enlarged before FreeSurfer. **[results]**
- `_16_anat_QC_SNR`: tissue SNR, CNR and CJV (the previous noise estimate was not noise). **[results]**
- `WB_vol_atlas`: hemisphere label maps combined without adding label values. **[results]**
- `myelin`: T2w resampled with continuous interpolation for the T1w/T2w ratio. **[results]**
- `_1_correct_orient`: N4/N3 bias correction restricted to a head mask. **[results]**
- `Skullstrip_method`: subject-specific branches removed (they never ran); `correctaseg` dilation radius in voxels.

### Study figures (`Exemples/Study_EDNiX/analysis`)
- Figure 2: cross-modality correlations on log values with FDR. **[results]**
- Figure 3: paired test for association vs primary cortex; summary text computed from the results (was hard-coded). **[results]**
- Supplementary figures 4–6: partial-correlation degrees of freedom; fixed-effect meta-analysis across datasets. **[results]**

### Distortion correction of the time series
- The FUGUE correction was applied to the run mean only. FUGUE now also saves its voxel shift map; `modalities/fMRI/sdc_field.py` turns it into an ANTs displacement field, whose sign is checked by reproducing FUGUE's own unwarped image (the field is not used if it does not match, or if the distortion is below 0.1 voxel). The field is applied to every volume in the one-shot resampling (`run_inRef`, then SDC, then motion) and to the run-to-reference registration. With one field map per run (`new`), each run uses only its own field (a run whose field was rejected is not corrected with another one); with a shared field map (`old`, `2_mapdir`), the reference run's field is used for every run. Fields of a previous execution are deleted before they are rebuilt. `EDNIX_SDC=0` disables it. **[results]**
- With exactly `[affine.mat, field]`, ANTsPy inverts the affine when `whichtoinvert` is not given: every transform list that can contain a field now passes `whichtoinvert` explicitly.
- Without field maps, `do_anat_to_func=True` (non-linear registration restricted to the phase-encoding axis) remains the available correction.

### Timing parameters of the functional pipeline
- The TR is resolved once, as a float in seconds (`resolve_TR`). When it was given in the launcher (as text, as the documentation asked), it stayed text: the fMRIPrep-style DCT regressors computed `2 * n * TR / period`, Python repeated the text and the division raised a `TypeError`, caught by the denoising step, which then produced no residual. When `RepetitionTime` is missing, the estimate from `SliceTiming` was multiplied by 1000 (a value in milliseconds reported as seconds) and counted simultaneous multiband slices as separate steps. **[results]**
- MELODIC received the launcher value of `TR` (`'Auto'` by default) instead of the resolved TR. **[results]**
- The dwell time given to FUGUE (`--dwell`, the effective echo spacing) is read from `EffectiveEchoSpacing`, or computed as `TotalReadoutTime / (ReconMatrixPE - 1)` (`resolve_dwell`). It was read from `DwellTime`, which in BIDS is the receiver dwell time per readout sample (microseconds), making the correction about a hundred times too small; the second fallback divided a non-BIDS `TotalReadOutTimeEPI` by the number of slices. `DwellTime` is still used when its value is a plausible echo spacing (non-standard sidecars), with a warning. **[results]**
- The non-linear functional-to-anatomical registration (`do_anat_to_func`) received the launcher value of `SED` (`'Auto'` by default), so its deformation was never restricted; and `SED` is the slice-encoding direction, while EPI distortions happen along the phase-encoding direction. The deformation is now restricted to the physical axis of the phase-encoding direction (from `PhaseEncodingDirection` or `correction_direction`). **[results]** (only with a non-linear `type_of_transform`)
- Docstrings of `preprocess_fmri` corrected for `correction_direction`, `DwellT`, `SED`, `TR`, `TRT`, `doWARPonfunc`, `registration_type`, `intra_thresh` and `delta_thresh` (the parameter reference is generated from them).

### Denoising (step 7, `_7_post_TTT`)
- New version: high-pass-only or band-pass filtering (`band` = `'hp'` or `'hp lp'`), fMRIPrep-style 24-parameter motion model with fixed or adaptive aCompCor, regressor table saved for each run.
- The band is validated (one or two frequencies, low-pass above high-pass; a low-pass at or above Nyquist is ignored).
- A degrees-of-freedom budget is computed for every run (uncensored volumes minus regressors minus filter regressors): the run stops if none are left, with a warning below 20 %. With a 0.01–0.1 Hz band-pass, the filter alone removes 60–80 % of the degrees of freedom; the fMRIPrep-style design exceeded the number of volumes for 300 volumes at TR = 1 s. **[results]**
- fMRIPrep style: no cosine drift regressors (the temporal filter already removes those frequencies); aCompCor on voxel time series high-passed with the cosine basis, as in fMRIPrep; global signal = mean in the brain mask (it was never added: its mask did not exist). **[results]**
- Global-signal regressor: `maskDilat.nii.gz` does not exist; the brain mask of step 5 (`mask_ref.nii.gz`) is used. With the AFNI method, requesting the global signal made every run fail. **[results]**
- Exterior CSF: its mask (`exterior_ligne.nii.gz`) is not produced by the pipeline; a missing mask is reported instead of being replaced by the ventricle mask (which duplicated the ventricle regressor).
- Grandjean: `normalize` was ignored; z-score / PSC are applied to the residual (without the mean restoration, which would make PSC wrong).
- Tissue masks with fewer than 10 voxels are skipped with a warning in the three methods (`'Grandjean'` and aCompCor had no guard; `'AFNI'` had one for the ventricles only): small brains and eroded masks can leave a handful of voxels, and the mean of a handful of voxels is not a tissue signal. The voxel counts and the decision are written to `*_tissue_regressors.json` for each run, since the model then differs between subjects and species. **[results]** for small brains.
- Low-pass: the three methods apply the whole `band` (high and low edge); the tests now check it on the spectrum of the residual (the emulated `3dTproject` and `1dBport` apply the band, and the tests fail when the low-pass is removed), whereas they only compared the command line before. `3dTproject` takes the TR from the header of its input for `-passband` / `-stopband` while `1dBport` receives it on the command line: a header TR different from the TR of the analysis is now an error for `'Grandjean'` and `'fMRIPrep_style'` (the filter would remove the wrong frequencies). **[results]** if your headers had a wrong TR.
- aCompCor: `acompcor_mode`, `acompcor_n_fixed`, `acompcor_variance`, `acompcor_max` are now parameters of `preprocess_fmri` (they could not be set). The default mode is `'fixed'` (5 components per tissue, Behzadi et al. 2007) instead of `'adaptive'`, whose 50 % variance target is out of reach with spatially independent noise (30 to 94 components in simulations): the cap of 15 always decided, so it was a fixed 15 (the log now says so). New mode `'parallel'` (components above chance, phase-randomised null) and, in every mode, a log line with the number found by parallel analysis. Only `post_treatment_method='fMRIPrep_style'` is concerned (no example launcher uses it). **[results]**
- `extract_exterior_CSF=True` stops the step with an error: no step produces `exterior_ligne.nii.gz` and the signals are extracted from skull-stripped data (zero outside the brain); it used to skip the regressor with a warning. The behaviour of `extract_WM` / `extract_Vc` per method is documented (`'Grandjean'` and `'fMRIPrep_style'` ignore them).
- Custom confounds table (`*_confounds_correct.tsv`): fMRIPrep tables have NaN in the first row of the derivative columns, which `3dTproject` and `3dDeconvolve` refuse; NaN are replaced by 0 with a warning, text columns are ignored, and the number of rows is checked for the AFNI method as well. **[results]**
- Errors: every command goes through `run_cmd` (3dDeconvolve and 1dcat bypassed the log); a failing run is logged with its traceback and listed at the end of the step, and stops the pipeline with `EDNIX_STRICT=1` (the previous fallback wrote an unused `*_3dDeconvolve_failed` copy, so failures only appeared later as a missing residual). Regressor files of a previous execution are not reused.

### Tests
- `tests/unit` (pytest): every module compiles and imports; orientation, grids, registration parameters, normalisation, erosion, one-shot resampling, SDC, longitudinal model (type-I error), cluster extent, component matching, PGLS, example launchers (no unknown parameter), interface. Run with `pytest -n auto`.
- `.github/workflows/tests.yml` runs them on every push.
- `tests/e2e/run_smoke.py`: every example launcher whose data is on the machine, on one subject with shortened functional runs, with `EDNIX_STRICT=1`; report in `smoke_report.md`. `.github/workflows/smoke.yml` runs it on a self-hosted runner of the lab server, on demand.
- The marmoset functional launchers passed `registration_fast`, which `preprocess_fmri` does not know (it was ignored): removed.

### New
- `GUI/`: desktop interface: 3D atlases (volume and surface layers, side by side, selections linked across layers by region name or label ID), launcher editor for the anatomical, functional and PET pipelines with parameter descriptions, background runs with the current step, quality-control viewer (`<BIDS>/QC` images and tables with outliers highlighted), remote use through an SSH tunnel (`GUI/open_remote.sh`). See `GUI/README.md`.
- `requirements.txt`: Python dependencies.
- Documentation: new `README.md` (overview, installation, quick start, interface) and `docs/` (installation, launchers, BIDS, anatomical and functional pipelines, skull-stripping, atlases, group statistics, quality control, tests); parameter reference generated from the code by `docs/generate_parameter_reference.py`. Corrected on the way: the second manual anatomical mask is `<ID>_final_mask_2.nii.gz`, and `MAIN_PATH` must end with `/`.
