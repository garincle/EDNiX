# Functional pipeline: parameters of `preprocess_fmri`

Generated from `modalities/fMRI/_0_Pipeline_launcher.py` by `docs/generate_parameter_reference.py`; do not edit by hand.

## Steps (`Skip_step`)

Identifiers accepted by `Skip_step`: the listed steps are skipped.

| step | what it does |
|---|---|
| `1` | Native-space preprocessing: slice timing, despiking, motion correction, FD censoring |
| `2` | Run-to-reference coregistration; distortion field from the field maps (applied at step 5) |
| `3` | Functional brain mask |
| `itk_1` | Manual check of the functional masks in ITK-SNAP |
| `5` | Anatomy to functional registration; one-shot resampling of every volume (motion, distortion, registration) |
| `itk_2` | Manual check of the functional data in ITK-SNAP |
| `6` | ICA (MELODIC) cleaning, interactive component selection |
| `7` | Nuisance regression, temporal filtering, smoothing |
| `8` | Functional data to anatomical space |
| `9` | Functional data to template space |
| `10` | Correlation matrices between atlas regions |
| `11` | Seed-based analysis |
| `12` | Functional quality control |
| `13` | Connectivity quality control (FC specificity) |
| `itk_3` | Manual check of the final data in ITK-SNAP |
| `Clean` | Delete intermediate files |

## Parameters

| parameter | default | description |
|---|---|---|
| `Skip_step` | required | Steps to skip in the pipeline (integers or descriptive labels). |
| `MAIN_PATH` | required | Base path for output and intermediate results. |
| `bids_dir` | required | Path to BIDS-formatted dataset. |
| `species` | required | Species label ('Human', 'Rat', 'Mouse', etc.). |
| `allinfo_study_c` | required | DataFrame containing BIDS subject/session information. |
| `endfmri` | required | File suffixes for fMRI, JSON, and derived maps. |
| `endjson` | required | File suffixes for fMRI, JSON, and derived maps. |
| `endmap` | required | File suffixes for fMRI, JSON, and derived maps. |
| `resting_or_task` | required | Type of fMRI acquisition ('resting' or 'task'). |
| `animalPosition` | required | Orientation information for animals or humans during acquisition. |
| `humanPosition` | required | Orientation information for animals or humans during acquisition. |
| `orientation` | required | Target orientation for preprocessing (e.g., 'LPI'). |
| `Slice_timing_info` | required | Slice acquisition timing information. |
| `TfMRI` | required | Suffix of the anat use to register functional MRI data ('T2w', etc.). |
| `type_norm` | required | Anatomical type_norm contrast used originally for normalization ('T1w' or 'T2w', should be the same as in type_norm anat). |
| `creat_study_template` | required | Whether study-specific anat template has been generated in the anat regitration (should be the same as in creat_study_template anat) |
| `anat_func_same_space` | required | Flag to indicate if anat and functional images share EXACTLY the same space. |
| `coregistration_longitudinal` | required | Whether to apply longitudinal coregistration across sessions. (should be the same as in coregistration_longitudinal anat) |
| `Method_mask_func` | required | Method for generating functional masks. |
| `extra_erode` | `0` | Number of voxels by which the edge of the functional brain mask is eroded, removing dark edge voxels of the mean image; 0 disables it. |
| `do_anat_to_func` | `True` | Perform anat-to-functional registration (default: True). |
| `folderforTemplate_Anat` | `''` | Path to anat templates. |
| `IhaveanANAT` | `True` | Whether anat images are available (default: True). |
| `ntimepoint_treshold` | `100` | Minimum number of timepoints required to include a run. |
| `REF_int` | `0` | Reference volume index for registration. |
| `T1_eq` | `5` | Number of T1-equilibration volumes to remove. |
| `correction_direction` | `'Auto'` | Phase-encoding (unwarping) direction for FSL FUGUE: 'x', 'x-', 'y', 'y-', 'z' or 'z-'; 'Auto' reads PhaseEncodingDirection from the JSON sidecar. Also restricts the non-linear func-to-anat registration (do_anat_to_func) to that axis. |
| `overwrite_option` | `True` | Overwrite existing files (default: True). |
| `DwellT` | `'Auto'` | Effective echo spacing in seconds, used by FUGUE; 'Auto' reads EffectiveEchoSpacing, or TotalReadoutTime / (ReconMatrixPE - 1), from the JSON sidecar. |
| `SED` | `'Auto'` | Slice-encoding direction; 'Auto' reads SliceEncodingDirection from the JSON sidecar (logged; the registration restriction uses the phase-encoding direction). |
| `TR` | `'Auto'` | Repetition time in seconds; 'Auto' reads RepetitionTime from the JSON sidecar (or estimates it from SliceTiming, with a warning). |
| `TRT` | `'Auto'` | Total readout time in seconds, used by TOPUP; 'Auto' reads TotalReadoutTime from the JSON sidecar. |
| `nb_ICA_run` | `20` | Number of ICA components for denoising. |
| `ICA_cleaning` | `'Skip'` | ICA cleaning method ('Skip', 'MELODIC', etc.). |
| `costAllin` | `'lpa'` | Registration cost function for 3dAllineate alignment ('lpa', etc.). ## will be removed |
| `doWARPonfunc` | `False` | How oblique functional images are de-obliqued: 'WARP' resamples them (AFNI 3dWarp -deoblique), 'header' keeps the data and only rewrites the header; other values (default False) leave oblique images as they are. |
| `registration_type` | `'origin'` | Parameter set of the func-to-anat registration when do_anat_to_func is True: 'origin' (default), 'fast' (fewer iterations) or 'V2'. The transform itself is type_of_transform (a non-linear one, e.g. 'SyN', is needed for a distortion-like correction). |
| `type_of_transform` | `'BOLDAffine'` | Type of transformation for alignment ('BOLDAffine', 'Rigid', 'SyN', etc.). |
| `n_for_ANTS` | `'Lanczos'` | Interpolation method for ANTs registration ('Lanczos', 'Linear', etc.). |
| `aff_metric_ants` | `'meansquares'` | Affine registration metrics for ANTs. |
| `aff_metric_ants_Transl` | `'mattes'` | Affine registration metrics for ANTs. |
| `dilate_mask` | `0` | Number of voxels to dilate functional masks. |
| `list_to_keep` | `[]` | Subject/session tuples to include or exclude. |
| `list_to_remove` | `[]` | Subject/session tuples to include or exclude. |
| `atlas_followers` | `[[], [], [], []]` | Multi-level atlas selection for processing. |
| `reference` | `'EDNiX'` | Reference dataset/session ('EDNiX' by default). |
| `post_treatment_method` | `'fMRIPrep_style'` | Denoising of step 7 (default: 'fMRIPrep_style'). Possible methods (case ignored): 'fMRIPrep_style' : 24-parameter motion model (Friston et al. 1996), aCompCor of the white matter and of the ventricles (Behzadi et al. 2007; see acompcor_mode), optional global signal (extract_GS), projected together with the temporal filter (band), the censoring and the smoothing (blur) by 3dTproject; regressors saved in *_confounds_fMRIPrep_style.tsv. 'fMRIPrep_style_GS' : 'fMRIPrep_style' + global signal regression (GSR), whatever extract_GS says. Meant as a sensitivity analysis listed after the main method: ['fMRIPrep_style', 'fMRIPrep_style_GS'] writes the GSR outputs in the *_fMRIPrep_style_GS folders (Ciric et al. 2017; Murphy & Fox 2017). 'Grandjean' : 6 motion parameters + mean white-matter and ventricle signals, regressed with the temporal filter by 3dTproject; the temporal mean is added back unless normalize is set (Grandjean et al. 2020 rodent protocol). 'AFNI' : design matrix of 3dDeconvolve (motion and derivatives, the tissue signals chosen by extract_WM / extract_Vc / extract_GS, band-pass as sine / cosine regressors, polynomials), projected by 3dTproject. 'None' : no denoising: the input of step 7 is copied as the residual (no filter, no regression, no smoothing, no normalisation). Replaces do_not_correct_signal=True. A list runs several methods, e.g. ['fMRIPrep_style', 'Grandjean']: steps 7 to 11 and 13 are run once per method. The FIRST method writes the usual outputs (postprocessed_rs, Stats, QC), so the analyses that read them are unchanged; every other method writes the same files in folders suffixed with its name: acpc-func/postprocessed_rs_<method>, acpc-anat/postprocessed_rs_<method>, templates/<reference>/postprocessed_rs_<method>, <space>/Stats_<method> (matrices of step 10, seed maps of step 11) and func/QC_<method> (specificity of step 13). Step 12 (QC) is run for the first method only. Put first the method whose outputs your analyses already read: ['Grandjean', 'fMRIPrep_style'] makes Grandjean the unsuffixed one (postprocessed_rs) and fMRIPrep_style the suffixed one. |
| `band` | `'0.01 0.1'` | Temporal filter band (default: '0.01 0.1'). The EDNiX paper launchers use '0.01' (high-pass only) for every species. |
| `blur` | `0` | Gaussian smoothing (FWHM, mm) applied by 3dTproject during the denoising of step 7, in the native functional space; it also smooths the time series of the matrices of step 10. 0 (default): none. 'auto': same rule as smoothSBA. Prefer 0 here and smoothSBA for the seed maps (one smoothing stage, matrices not smoothed). |
| `do_not_correct_signal` | `False` | Deprecated: use post_treatment_method='None'. True still skips the denoising (whatever post_treatment_method says, with a warning); default False. |
| `extract_WM` | `True` | Nuisance signals of the white matter (Wmask), the ventricles (Vmask) and the brain (global signal). They select the regressors of the 'AFNI' method only. 'Grandjean' always uses the mean signal of the white-matter and ventricle masks (when the masks exist) and 'fMRIPrep_style' always uses aCompCor of both; extract_GS adds the global signal to 'AFNI' and 'fMRIPrep_style'. |
| `extract_Vc` | `False` | Nuisance signals of the white matter (Wmask), the ventricles (Vmask) and the brain (global signal). They select the regressors of the 'AFNI' method only. 'Grandjean' always uses the mean signal of the white-matter and ventricle masks (when the masks exist) and 'fMRIPrep_style' always uses aCompCor of both; extract_GS adds the global signal to 'AFNI' and 'fMRIPrep_style'. |
| `extract_GS` | `False` | Nuisance signals of the white matter (Wmask), the ventricles (Vmask) and the brain (global signal). They select the regressors of the 'AFNI' method only. 'Grandjean' always uses the mean signal of the white-matter and ventricle masks (when the masks exist) and 'fMRIPrep_style' always uses aCompCor of both; extract_GS adds the global signal to 'AFNI' and 'fMRIPrep_style'. |
| `use_erode_WM_func_masks` | `True` | Apply erosion to WM and ventricle masks. |
| `use_erode_V_func_masks` | `True` | Apply erosion to WM and ventricle masks. |
| `normalize` | `'Skip'` | Normalization method or 'Skip'. |
| `acompcor_mode` | `'fixed'` | 'fixed' (default): acompcor_n_fixed components per tissue (Behzadi et al. 2007); 'parallel': the components that stand above chance (parallel analysis against a phase-randomised null), at most acompcor_max; 'adaptive': as many components as needed to explain acompcor_variance of the variance, at most acompcor_max (the cap is usually reached: it then acts as a fixed number). Only for post_treatment_method='fMRIPrep_style'. The log reports, for every tissue, the number found by parallel analysis. |
| `acompcor_n_fixed` | `5` | Number of aCompCor components per tissue in 'fixed' mode (default 5). |
| `acompcor_variance` | `0.50` | Fraction of the variance to explain in 'adaptive' mode (default 0.50). |
| `acompcor_max` | `15` | Cap on the number of aCompCor components per tissue in 'adaptive' and 'parallel' modes (default 15). |
| `acompcor_gm_distance` | `2.0` | fMRIPrep_style only. The aCompCor white-matter and ventricle masks keep only the voxels at least this many functional voxels (in-plane size) from the grey matter (WBGmask / Gmask of the functional space), relaxed by 0.5 voxel down to 1.5, then the mask as given, when fewer than 10 voxels are left (default 2.0). The anatomical masks are eroded by one ANATOMICAL voxel only: at the functional resolution most of their voxels touch the cortex and the components remove neuronal signal. None: masks as given (behaviour before this option). |
| `acompcor_exclude_censored` | `True` | fMRIPrep_style only. Compute the aCompCor PCA on the uncensored volumes only (components set to 0 at censored volumes, which the regression ignores anyway). Default True; False: all volumes (behaviour before this option), so the high-motion volumes shape the components. |
| `motion_mask` | `'None'` | Brain mask for the motion estimation of step 1. 'None' (default): the whole image is used (ANTs rigid, 'BOLDRigid'). 'previous': the functional mask written by step 3 of an earlier execution (run the pipeline once, then again from step 1). Or the path of a mask in the frame of the reoriented functional series. Needed when tissue that does not move with the brain (skull, muscle, skin) dominates the image: the log of step 1 compares the two estimations. |
| `motion_mask_erode` | `3` | Voxels removed from the border of the motion mask (default 3): it must stay inside the brain whatever the head does, so use at least the largest head displacement in voxels. |
| `motion_method` | `'ants'` | Program that estimates the head motion in step 1: 'ants' (default, ANTs rigid), '3dvolreg' (AFNI) or 'mcflirt' (FSL). The transforms of 3dvolreg and MCFLIRT are converted into the ANTs matrices used by step 5 (one interpolation per volume with the registration and distortion correction), after a check that the converted matrices reproduce the registered volumes written by the program (the run stops otherwise). Needs the python package nitransforms. The brain mask (motion_mask) is used with 'ants' only. |
| `fd_threshold` | `'auto'` | Framewise displacement (FD) above which a volume is censored (see fd_censor_prev), in mm. 'auto' (default): human threshold of fd_level, scaled by the linear size of the brain of the species, threshold = human threshold * (V / V_human) ** (1/3). A number: this threshold in mm, for every subject of the launcher (fd_level is then ignored). See modalities/fMRI/fd_censor.py. |
| `fd_brain_volume_cm3` | `'auto'` | Brain volume used for FD (rotations converted to mm) and for the 'auto' threshold. 'auto' (default): table of the species in fd_censor.SPECIES_BRAIN_MASS (Human, Chimpanzee, Baboon, Bat, Macaque, Marmoset, Mouselemur, Dog, Cat, Pig, Rat, Mouse); for another species, or a dog breed / a macaque species far from the table, give the volume in cm3. |
| `fd_level` | `'loose'` | Level of the 'auto' threshold: 'strict' (human 0.2 mm, Power 2014), 'medium' (0.3 mm) or 'loose' (default, 0.5 mm, Power 2012 / fMRIPrep). Macaque: 0.077 / 0.116 / 0.193 mm. |
| `fd_censor_prev` | `False` | False (default): only the volume that ends a displacement above the threshold is censored. True: the volume before it too (Power et al. 2012), which nearly doubles the censoring of the runs that move and increased the motion-FC correlation across runs (QC-FC) in the awake macaques: kept as a sensitivity analysis. Applied at step 1 (censor files), used from step 7 on. |
| `run_max_censored` | `0.5` | A run with more than this fraction of censored volumes (default 0.5) is left out of steps 7-11 and 13 (denoising, maps, matrices, specificity); its QC (step 12) is still written. None: no limit. |
| `run_min_minutes` | `5.0` | A run of at least this duration (default 5 min, Power et al. 2014) with less than this duration left after censoring is left out in the same way. Runs shorter than this by design are judged on run_max_censored only. None: no limit. Both use the FD file of step 1 (no file: the run is kept). |
| `run_min_dof` | `30` | Degrees of freedom a run must keep at step 7 (default 30): uncensored volumes - regressors - regressors of the temporal filter. A run below it for one denoising method is left out of steps 8-11 and 13 for all of them; its QC (step 12) is still written. None: only the runs with none left. |
| `selected_atlases_matrix` | `'all'` | Atlas selection for matrix-based analyses ('all', 'default', etc.). |
| `wanted_level_matrix` | `'all'` | Atlas selection for matrix-based analyses ('all', 'default', etc.). |
| `matrix_fit` | `['covariance', 'correlation', 'partial correlation']` | Connectivity estimators (nilearn ConnectivityMeasure), e.g. 'correlation', 'partial correlation'. |
| `selected_atlases_SBA` | `'default'` | Atlas and file settings for seed-based analyses. |
| `panda_files_SBA` | `'default'` | Atlas and file settings for seed-based analyses. |
| `SBAspace` | `['func', 'anat', 'atlas']` | Space(s) for SBA outputs ('func', 'anat', 'atlas'). |
| `erod_seed` | `True` | Erode seed masks for SBA (with the roi_erosion rule). False: seeds kept whole. |
| `smoothSBA` | `False` | Gaussian smoothing (FWHM, mm) of the time series before the seed-based correlation of step 11 (nilearn smoothing_fwhm, on the residual of each space: in template space its grid is the functional voxel). False / 0 (default): none. 'auto': FWHM = max(1.5 x v, 0.08 x r) rounded to 0.05 mm, v = in-plane voxel (geometric mean of the two smallest voxel dimensions of BASE_SS_fMRI.nii.gz), r = radius of the sphere of the brain volume of the species (as for the FD censoring: 50 mm in a human, fd_brain_volume_cm3 or the species table), i.e. 4 mm in a human at 2.3 mm voxels, 1.9 mm in a macaque at 1.25 mm, 0.75 mm in a marmoset at 0.5 mm, 0.6 mm in a rat at 0.4 x 0.4 x 1.1 mm; written in the diary (modalities/fMRI/smoothing.py). A number: this FWHM. |
| `roi_erosion` | `0.5` | Erosion of the atlas regions before their time series are extracted (step 10 matrices, step 11 seeds; modalities/fMRI/roi_erosion.py). A fraction f (default 0.5): each region is eroded by the largest number of voxels (<= 2) that keeps at least f of its voxels and at least 10 voxels, else it is kept whole (thin cortical regions stay whole, large subcortical ones lose their border). None: no erosion. The voxels kept per region are written in the diary and in *_filtered_eroded.json. |
| `intra_thresh` | `0.240` | Connectivity-specificity thresholds of step 13 (Grandjean et al. 2020): a run is 'Specific' when homotopic connectivity exceeds intra_thresh and exceeds the cross-network connectivity by more than delta_thresh; 'Unspecific' when it exceeds intra_thresh but not by delta_thresh; 'Spurious' when only the cross-network connectivity exceeds intra_thresh; 'No' otherwise. |
| `delta_thresh` | `0.05` | Connectivity-specificity thresholds of step 13 (Grandjean et al. 2020): a run is 'Specific' when homotopic connectivity exceeds intra_thresh and exceeds the cross-network connectivity by more than delta_thresh; 'Unspecific' when it exceeds intra_thresh but not by delta_thresh; 'Spurious' when only the cross-network connectivity exceeds intra_thresh; 'No' otherwise. |
| `oversample_map` | `False` | Oversample maps to higher resolution. |
| `use_cortical_mask_func` | `False` | Restrict analyses to cortical regions. |
| `n_cut` | `10` | Number of voxels to exclude at edges. |
| `threshold_val` | `10` | Intensity threshold for masking. |
| `doBALSAspace` | `False` | Human, chimpanzee and macaque: also bring the subject to the BALSA template space (S1200, CY29, MY19), resample its surfaces to fs_LR, and for the macaque build the BALSA atlas in native space. |
| `process_nopostpro` | `False` | If True, steps 8 and 9 also warp the non-post-processed 4D series (``*_desc-fMRI_run_inRef``) to anat and template space, in addition to the residuals. Default False (residuals only; saves time and disk). |

`preprocess_fmri` also accepts other keyword arguments, which it ignores: a misspelled parameter name is therefore reported as a warning, not an error. The interface and the unit tests check the example launchers for this.
