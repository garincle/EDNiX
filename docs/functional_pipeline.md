# Functional pipeline

Entry point: `modalities/fMRI/_0_Pipeline_launcher.preprocess_fmri`. Every parameter is listed in the [functional parameter reference](reference/fmri_parameters.md). Run the anatomical pipeline of the dataset first.

## Steps

| step | module | what it does |
|---|---|---|
| `1` | `_1_fMRI_preTTT_in_fMRIspace` | removal of the first volumes (`T1_eq`), despiking, slice timing, motion correction (ANTs), framewise displacement and censoring, mean image, bias correction |
| `2` | `_2_coregistration_to_norm` | field maps (TOPUP / FUGUE) and distortion field, orientation fix, registration of each run to the reference run |
| `3` | `_3_mask_fMRI` | functional brain mask (see [skullstripping.md](skullstripping.md)) |
| `itk_1` | | manual check of the masks in ITK-SNAP |
| `5` | `_5_anat_to_fMRI` | anatomy-to-function registration; one-shot resampling of every volume |
| `itk_2` | | manual check in ITK-SNAP |
| `6` | `_6_Melodic` | optional ICA cleaning (MELODIC, interactive component selection) |
| `7` | `_7_post_TTT` | nuisance regression, band-pass filtering, smoothing, normalisation |
| `8` | `_8_fMRI_to_anat` | functional data to anatomical space |
| `9` | `_9_coregistration_to_template_space` | functional data, masks and atlases in template space |
| `10` | `_10_Correl_matrix` | correlation matrices between atlas regions |
| `11` | `_11_Seed_base_many_regionsatlas` | seed-based correlation maps |
| `12` | `_12_fMRI_QC` | quality-control metrics (FD, DVARS, tSNR, GCOR...) |
| `13` | `_14_fMRI_QC_matrix` | connectivity specificity |
| `itk_3` | | manual check of the final data |
| `Clean` | | deletion of intermediate files |

## Timing

`TR`, `DwellT`, `SED` and `TRT` default to `'Auto'`: they are read from the JSON sidecar of the first run. `TR` is then always used as a number in seconds; when `RepetitionTime` is missing, it is estimated from `SliceTiming` (with a warning to check). A value given in the launcher (number or text) overrides the sidecar.

## Motion and censoring

Motion is estimated with ANTs (`BOLDRigid`) on each run. When the orientation fix changes the image frame, the motion matrices are re-estimated in the reoriented frame, so that rotations are applied about the right axes.

Framewise displacement (FD) is the FD of Power et al. (2012): the sum of the absolute changes of the 6 motion parameters (L1 norm), the 3 rotations converted to millimetres as arc lengths on a sphere of radius r (`modalities/fMRI/fd_censor.py`). For a human, r = 50 mm and the default threshold is 0.5 mm, exactly the FD and the threshold of fMRIPrep (Esteban et al., 2019). In other species, r is scaled by the linear size of the brain, r = 50 mm × (M / M_human)^(1/3), M being the adult brain mass of the species (`fd_censor.SPECIES_BRAIN_MASS`, mostly isotropic fractionator data of the Herculano-Houzel lab), and so is the threshold: the criterion is the same displacement relative to the brain in every species.

| `fd_level` | human threshold | % of r | macaque (r = 19.3 mm) | mouse (r = 3.3 mm) |
|---|---|---|---|---|
| `'strict'` | 0.2 mm (Power et al., 2014) | 0.4 % | 0.077 mm | 0.013 mm |
| `'medium'` | 0.3 mm | 0.6 % | 0.116 mm | 0.020 mm |
| `'loose'` (default) | 0.5 mm (Power et al., 2012; fMRIPrep) | 1 % | 0.193 mm | 0.033 mm |

The volume that ends a displacement above the threshold is censored: it is excluded from the regression and from the normalisation. `fd_censor_prev=True` also censors the volume before it (Power et al., 2012); it is not the default since December 2026: it nearly doubles the censoring of the runs that move, and the between-run QC-FC (fraction of edges whose correlation with the run mean FD has P < 0.05; Parkes et al., 2018) was higher with it in the awake macaques (13.3 % vs 8.0 % of the edges, 10 runs) and similar in the dogs (3.2 % vs 3.6 %). Keep it as a sensitivity analysis. The only floor is 0.1 voxel (precision of the rigid motion estimate). `fd_threshold` (mm) overrides the rule for every subject of the launcher; `fd_brain_volume_cm3` overrides the species table (for example a breed of dog much larger or smaller than the table value). Without a table entry, the volume of the motion mask is used, then, as a last resort, the voxels of the mean EPI above 15 % of its mean (which include skull and muscles and overestimate the brain). Step 1 writes, per run, `<run>_space-func_desc-fd.1D` (FD of each volume) and `<run>_space-func_desc-fd.json` (definition, r, threshold, level, volumes censored, exclusion decision) in the preprocessing folder of the run (`raw/preprocessing/`, next to `raw/matrices/`), and warns when the head in the EPI is more than 4 times larger than the brain of the species in linear size (voxel size of the header not in mm, for example ×10 in small animals).

**Run exclusion.** After censoring, a run with more than half of its volumes censored (`run_max_censored=0.5`), or a run of at least 5 min with less than 5 min left (`run_min_minutes=5.0`, Power et al., 2014), is left out of steps 7 to 11 and 13 (denoising, maps, matrices, specificity); its QC (step 12) is still written with the reason. A session whose runs are all left out skips those steps. `None` disables either rule. At step 7, a run left with fewer than 30 degrees of freedom (`run_min_dof=30`: uncensored volumes - regressors - regressors of the temporal filter) for one denoising method is left out of steps 8 to 11 and 13 for all of them, with the reason in the same place.

Before December 2026, FD was the Euclidean norm of the 6 changes, r the radius of the sphere of the brain volume (65.9 mm for a human), and the threshold 0.5 mm × (r / 65.9)^0.5 clipped to [0.1, 0.5] mm: more lenient than fMRIPrep in every species and 1.5 times more lenient in a macaque than in a human. Outputs of older runs keep that censoring until step 1 is run again. No cross-species threshold is established in the literature: report the proportion of censored volumes and of excluded runs per species.

## Distortion correction

When field maps exist (`recordings` is `'new'`, `'old'` or `'2_mapdir'`):

1. TOPUP estimates the field and FUGUE corrects the run mean, saving its voxel shift map; FUGUE needs the effective echo spacing (`DwellT`), read from `EffectiveEchoSpacing` in the JSON sidecar, or computed as `TotalReadoutTime / (ReconMatrixPE - 1)`; give it in the launcher (seconds) if neither exists;
2. `modalities/fMRI/sdc_field.py` turns the shift map into a displacement field; its sign is checked by reproducing FUGUE's corrected image, and the field is not used if it does not match or if the distortion stays below 0.1 voxel;
3. the field is applied to **every volume** in the one-shot resampling of step 5 (reference registration, distortion correction and motion of that volume, in a single interpolation).

With one field map per run (`'new'`), each run uses its own field; with a shared field map (`'old'`, `'2_mapdir'`), the reference run's field is used for all runs. The log states for each run whether the field was applied (`SDC ... status ok`). `EDNIX_SDC=0` disables the correction. Without field maps (`'very_old'`), `do_anat_to_func=True` with a non-linear `type_of_transform` (for example `'SyN'`) registers the functional mean to the anatomy with the deformation restricted to the phase-encoding axis (weights 1 along it, 0.1 on the other axes); with the default `'BOLDAffine'` the registration is affine only.

## Denoising (`post_treatment_method`)

`band` is either a high-pass cutoff (`'0.01'`) or a band (`'0.01 0.1'`), in Hz.

| method | what it does |
|---|---|
| `'AFNI'` | design matrix built with `3dDeconvolve` (motion and derivatives, tissue signals, band-pass as sine / cosine regressors, polynomials), projected with `3dTproject` together with censoring and smoothing |
| `'fMRIPrep_style'` | 24-parameter motion model, aCompCor on white matter and CSF (see below), optional global signal, projected with `3dTproject` with the temporal filter; the regressors are saved in `*_confounds_fMRIPrep_style.tsv` |
| `'fMRIPrep_style_GS'` | `'fMRIPrep_style'` plus the global signal (mean of the brain mask), whatever `extract_GS` says: the global signal regression (GSR) sensitivity analysis. Listed after the main method, `['fMRIPrep_style', 'fMRIPrep_style_GS']`, it writes its outputs in the `*_fMRIPrep_style_GS` folders and leaves the main ones unchanged |
| `'Grandjean'` | motion and mean white-matter and CSF signals, with the temporal filter; the mean signal is added back unless `normalize` is set |
| `'None'` | no denoising: the input of step 7 is copied as the residual (no filter, regression, smoothing or normalisation); replaces `do_not_correct_signal=True`, which still works but is deprecated |

The default is `'fMRIPrep_style'`; the case of the name is ignored.

**Several methods in one run.** `post_treatment_method` also takes a list, for example `['fMRIPrep_style', 'Grandjean']`: steps 7 to 11 and 13 are run once per method, on the same preprocessed data. The **first** method writes the usual outputs (`postprocessed_rs`, `Stats`, `QC`), so every analysis that reads them is unchanged; each other method writes the same files in folders suffixed with its name:

| output | first method | other method `<m>` |
|---|---|---|
| residuals, acpc-func / acpc-anat / template | `postprocessed_rs/` | `postprocessed_rs_<m>/` |
| matrices (step 10), seed maps (step 11) | `<space>/Stats/` | `<space>/Stats_<m>/` |
| specificity (step 13) | `func/QC/*_full_results.json`, `all_runs_classification.csv` | `func/QC_<m>/` |

Step 12 (motion, tSNR, DVARS, FWHM...) is run for the first method only. Put first the method whose outputs your analyses already read: `['Grandjean', 'fMRIPrep_style']` makes Grandjean the unsuffixed one.

**Which regressors each method uses.** `extract_WM`, `extract_Vc` and `extract_GS` select the regressors of the `'AFNI'` method. `'Grandjean'` always uses the mean white-matter and ventricle signals (when the masks exist), whatever `extract_WM` and `extract_Vc` say, and `'fMRIPrep_style'` always uses aCompCor of both tissues; `extract_GS` adds the global signal to `'AFNI'` and `'fMRIPrep_style'`. `extract_exterior_CSF` is not available (it must be `False`): no step produces its mask, and the signals are extracted from skull-stripped data, which are zero outside the brain.

**Low-pass.** The `band` is applied in full by the three methods: `'0.01 0.1'` removes the frequencies below 0.01 Hz and above 0.1 Hz (`3dTproject -passband`, or the equivalent regressors for `'AFNI'`); a single value `'0.01'` is a high-pass only. fMRIPrep itself does not low-pass, so a band-pass is a choice of the lab, not of fMRIPrep: for `'fMRIPrep_style'`, give a single value to follow it. **EDNiX paper launchers use `'0.01'` (high-pass only) for every species.** A low-pass at 0.25 Hz (the lowest Nyquist frequency of the paper datasets) was tried: at TR = 1 s its regressors took more degrees of freedom than some censored runs had. With the high-pass alone each dataset keeps its frequencies up to its own Nyquist (0.25 Hz at TR = 2 s, 0.71 Hz at TR = 0.7 s, where respiration at ~0.4 Hz is inside the band): keep it in mind when comparing datasets. `3dTproject` reads the TR in the header of its input while `1dBport` receives it on the command line, so the header TR is checked against the TR of the analysis (`'Grandjean'` and `'fMRIPrep_style'`): a difference stops the run, because the filter would remove the wrong frequencies (`3drefit -TR <seconds> <file>`).

**aCompCor (`acompcor_mode`).** `'fixed'` (default) takes `acompcor_n_fixed` components (5) per tissue (Behzadi et al. 2007). `'adaptive'` takes as many as needed for `acompcor_variance` (50 %) of the variance, at most `acompcor_max` (15): with spatially independent noise the variance is spread over tens of components, so the cap is almost always reached and the mode amounts to a fixed 15 (the log says so). `'parallel'` keeps the components that stand above chance (parallel analysis against phase-randomised surrogates of the tissue time series, 99th percentile), at most `acompcor_max`. In simulations (300 volumes, three shared sources, independent AR(1) noise), the variance criterion needed 30 to 94 components, parallel analysis found exactly the three sources in 68 % of the masks with white noise and 20 % with AR(1) = 0.5 noise (overestimating otherwise, by up to 8), and kept components by mistake in 1 % (white) to 18 % (AR(1) = 0.5) of pure-noise masks: the null is not well calibrated for autocorrelated noise, so it is a diagnostic to read, not a reference. Whatever the mode, the log reports, for each tissue, the number of components found by parallel analysis; compare it with the number used on one subject per species.

**aCompCor masks and volumes (`acompcor_gm_distance`, `acompcor_exclude_censored`).** The white-matter and ventricle masks come from the anatomical segmentation eroded by one *anatomical* voxel, then resampled to the functional grid: at the functional resolution most of their voxels touch the cortex (60 % in an awake macaque run at 1.25 mm, 89 % in a dog run), and the components then remove neuronal signal (V1 homotopic correlation 0.74 with motion regressors only, 0.12 after aCompCor, 0.62 with a mask kept one more functional voxel away from grey matter). The masks used for aCompCor keep only the voxels at least `acompcor_gm_distance` functional voxels (in-plane size, Euclidean distance; default 2) from the grey matter (`WBGmask` ∪ `Gmask` of the functional space), as fMRIPrep removes a dilated grey-matter mask from its CompCor masks; with fewer than 10 voxels left the distance is relaxed by 0.5 voxel down to 1.5, then the mask is used as given (logged, and written in `*_tissue_regressors.json` with the voxel counts). The PCA is computed on the uncensored volumes only (`acompcor_exclude_censored=True`): the censored volumes, which the regression ignores, otherwise dominate the leading components. The masks actually used are written as `<root>_desc-acompcor{WM,CSF}_mask.nii.gz` next to the residual.

Tissue masks for the regressors are eroded by default (`use_erode_WM_func_masks`, `use_erode_V_func_masks`). `normalize` scales the residuals: `'zscore'` over the uncensored volumes, `'psc'` relative to the mean of the data before regression, or `'Skip'`.

**Small tissue masks.** A white-matter or ventricle mask with fewer than 10 voxels at the functional resolution (small brains, eroded masks) is not used: its mean signal would be noise. The log gives the voxel count of each mask, and `*_tissue_regressors.json` (next to the residual) records which tissue regressors each run has. Subjects and species can therefore have different models: report it.

**Several species with one band.** The degrees of freedom left by a band-pass depend on the duration of the acquisition, not on the number of volumes: the 0.01–0.1 Hz band holds about 2 x 0.09 x duration independent samples (54 for 5 min, 108 for 10 min), so a correlation from 5 min of data has a standard error (Fisher z) of about 0.14 against 0.10 for 10 min. With a Grandjean model (6 motion parameters, 2 tissue signals, polynomial), a run of 300 volumes at TR = 1 s keeps 46 degrees of freedom (15 % of the volumes), 300 volumes at TR = 2 s keep 100. Match the duration of the runs across species, or analyse them with the same number of volumes, before comparing connectivity values.

**Degrees of freedom.** For each run, the log gives the uncensored volumes minus the regressors minus the regressors of the temporal filter. A band-pass removes a large part of the spectrum (with 0.01–0.1 Hz, about 80 % of it at TR = 1 s and 65 % at TR = 2 s): with short runs and many regressors, nothing is left. The run then stops with an error; below 20 % of the volumes, a warning is given. Use fewer aCompCor components, a high-pass only, or longer runs.

## Connectivity

- **Matrices** (step 10): regional time series of the selected atlases and levels (`selected_atlases_matrix`, `wanted_level_matrix`), with regions eroded by up to 2 voxels; estimators given by `matrix_fit` (covariance, correlation, partial correlation by default).
- **Seed-based maps** (step 11): seeds given by atlas / level (`selected_atlases_SBA`) and label IDs (`panda_files_SBA`), maps in functional, anatomical and template spaces (`SBAspace`), Fisher z-transformed.
- **Specificity** (step 13): each run is classified as `Specific`, `Unspecific`, `Spurious` or `No` connectivity following Grandjean et al. (2020), from homotopic (specific) and cross-network (non-specific) connectivity.

The atlas tab of the interface picks seeds by clicking regions in 3D and writes them into the launcher.

**Spatial smoothing (`blur`, `smoothSBA`).** `blur` smooths in step 7 (3dTproject, native functional space), so it also smooths the regional time series of the matrices; `smoothSBA` smooths only the time series of the seed maps (step 11, nilearn `smoothing_fwhm`). Use one stage: `blur=0` and `smoothSBA` for the maps (example launchers). Both accept a FWHM in mm or `'auto'`: FWHM = max(1.5 × v, 0.08 × r), rounded to 0.05 mm, where v is the in-plane voxel size (geometric mean of the two smallest dimensions of `BASE_SS_fMRI.nii.gz`, the grid of the template-space residual, which keeps the functional voxel size) and r the radius of the sphere of the brain volume of the species (as for the FD censoring: 50 mm in a human; `fd_brain_volume_cm3` or the species table). The first term keeps the kernel above the sampling; the second gives every species at least the anatomical fraction of a 4 mm kernel in a human. With thick slices, the through-plane resolution cannot be recovered by smoothing, hence the in-plane voxel. Examples: human 2.3 mm voxels 4 mm, 3 mm voxels 4.5 mm; macaque 1.25 mm 1.9 mm; dog 1.5 × 1.5 × 2.4 mm 2.25 mm; marmoset 0.5 mm 0.75 mm; rat 0.4 × 0.4 × 1.1 mm 0.6 mm; mouse 0.19 × 0.15 × 0.4 mm 0.25 mm. The diary gives v, r, both terms and the FWHM of each session. Set `fd_brain_volume_cm3` (or a number) for a species missing from the table and for a header with a wrong voxel size (×10 in small animals).

## Main outputs

- `func/acpc-func/postprocessed_rs/`: denoised time series in AC-PC space at functional resolution.
- `func/templates/<reference>/postprocessed_rs/`: the same in template space, with correlation matrices and seed-based maps.
- `..._<method>/` (`postprocessed_rs_<method>`, `Stats_<method>`, `QC_<method>`): the outputs of the second and next methods when `post_treatment_method` is a list.
- `func/raw/matrices/`: motion matrices, FD and censoring files, distortion fields (`*_desc-sdc_1Warp.nii.gz` with a JSON report).
