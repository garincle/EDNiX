import os
import sys
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..')))  # the EDNiX folder
from modalities.fMRI import _0_Pipeline_launcher
opn = os.path.normpath
opj = os.path.join
# MAIN_PATH: this EDNiX folder; DATA_ROOT: folder of the BIDS datasets (environment variable EDNIX_DATA)
from Tools.ednix_paths import MAIN_PATH, DATA_ROOT
from Tools import Load_subject_with_BIDS, load_bids
from Tools.ednix_checkpoint import fmri_resume_groups
species = 'Mouse'
## linux ##FS_dir
# Override os.path.join to always return Linux-style paths
bids_dir = Load_subject_with_BIDS.linux_path(opj(DATA_ROOT, 'Mouse/BIDS_Grandjean2/'))

#### Create a pandas sheet for the dataset (I like it, it helps to know what you are about to process)
allinfo_study_c = load_bids.Load_BIDS_to_pandas(bids_dir, modalities=['anat'], suffixes= ['T2w'], extensions=['.nii.gz'])
### select the subject, session to process
Load_subject_with_BIDS.print_included_tuples(allinfo_study_c)

# choose if you want to select or remove ID from you analysis
list_to_keep = []
list_to_remove = []
#problem sub-jgrAesAWc11R ses-2, sub-jgrAesAWc12R ses-2
# L_ses-2 loading image -jgrAesMEDISOc21R1L
#### fMRI pre-treatment
T1_eq = 5 # int
REF_int = 0 # int
ntimepoint_treshold = 100
endfmri = '*_task-rest_*.nii.gz' # string
endjson = '*_task-rest_*.json' # string
endmap = '*_map.nii.gz' # string
humanPosition     = ['']
orientation       = 'LSP' # "LPI" or ''
animalPosition    = [''] # valid only for species smaller than humans
## prior anat processing
coregistration_longitudinal = False #True or False
type_norm = 'acq-RARE_T2w' # T1 or T2
### co-registration func to anat to template to with T1 ? T2? use the correct  suffix as in the BIDS
TfMRI = 'acq-RARE_T2w' # string
### if you don't have any anat image you will need to put several image in the folderforTemplate_Anat (refer to the doc)
Method_mask_func = 'Vol_sammba_400' # string 3dAllineate or nilearn or creat a manual mask in the funcsapce folder name "manual_mask.nii.gz"
#### ANTs function of the co-registration HammingWindowedSinc is advised
anat_func_same_space = False # True or False
type_of_transform = 'BOLDRigid'
aff_metric_ants_Transl = 'mattes' # string
aff_metric_ants = 'mattes'
do_anat_to_func = True # True or False
Slice_timing_info = '-tpattern alt+z'
##### if you don't have an anat then template will be the same as anat...
#creat_study_template was created with the anat type_norm img, and you want to use it as standart space
creat_study_template = False # True or Fals
blur = 0  # step 7 smoothing (FWHM mm or 'auto'); 0: smooth only the seed maps (smoothSBA)
#Dilate the functional brain mask by n layers
dilate_mask = 2 # int
SBAspace = ['func'] #list containing at least on of the string 'func', 'anat', 'atlas'
smoothSBA = 'auto'  # FWHM mm, or 'auto' = max(1.5 x in-plane voxel, 0.08 x brain radius), see smoothing.py
# for the seed base analysis, you need to provide the names and the labels of the regions you want to use as "seeds"
selected_atlases = [['EDNIxCSC', 3]]  # Using NEW VERSION format (single atlas)
############ Right in a list format the steps that you want to skip
doWARPonfunc = 'header'
resting_or_task = 'resting'  # 'resting' or 'task'

### Reset before relaunch (modalities/fMRI/_000_Data_Reset.py): deletes the EDNiX outputs of the selected subjects and
### keeps the raw BIDS files and the manual masks (func/raw/masks).
### RESET_BEFORE_RUN = True with RESET_DRY_RUN = True previews; RESET_DRY_RUN = False deletes after ONE 'YES'.
RESET_BEFORE_RUN = False
RESET_DRY_RUN = True
if RESET_BEFORE_RUN:
    from modalities.fMRI import _000_Data_Reset
    _000_Data_Reset.reset_all(allinfo_study_c, bids_dir, list_to_keep=list_to_keep, list_to_remove=list_to_remove,
                              dry_run=RESET_DRY_RUN)

Skip_step = ['itk_1','itk_2','itk_3','Clean']

_0_Pipeline_launcher.preprocess_fmri(
                    Skip_step, MAIN_PATH, bids_dir,
                    species, allinfo_study_c, endfmri, endjson, endmap, resting_or_task,
                    animalPosition, humanPosition, orientation,
                    Slice_timing_info,
                    TfMRI, type_norm, creat_study_template,
                    anat_func_same_space, coregistration_longitudinal,
                    Method_mask_func, extra_erode=0, do_anat_to_func=do_anat_to_func, folderforTemplate_Anat='', IhaveanANAT=True,
                    ntimepoint_treshold=100, REF_int=0, T1_eq=5, correction_direction='Auto', overwrite_option=True,
                    DwellT='Auto', SED='Auto', TR='Auto', TRT='Auto',
                    nb_ICA_run=20, ICA_cleaning='Skip',
                    costAllin='lpa',
                    doWARPonfunc=doWARPonfunc, registration_type='origin', type_of_transform=type_of_transform, n_for_ANTS='lanczosWindowedSinc', aff_metric_ants=aff_metric_ants, aff_metric_ants_Transl=aff_metric_ants_Transl, dilate_mask=dilate_mask,
                    list_to_keep=list_to_keep, list_to_remove=list_to_remove, atlas_followers=[['EDNIxCSCLR', 'EDNIxCSC'], ['ctab', 'txt'], [4, 4], [1, 1]],
                    reference='EDNiX', post_treatment_method=['fMRIPrep_style', 'fMRIPrep_style_GS'],  # 2nd = GSR sensitivity (suffixed folders)
                    band='0.01', blur=blur, do_not_correct_signal = False, extract_WM=True, extract_Vc = True, extract_GS = False,
                    use_erode_WM_func_masks = True, use_erode_V_func_masks=True, normalize='Skip',
                    selected_atlases_matrix='all', wanted_level_matrix='all', matrix_fit=['correlation', 'partial correlation'],
                    selected_atlases_SBA=[['EDNIxCSCLR', 3], ['EDNIxCSC', 3], ['EDNIxCSC', 2]], panda_files_SBA=[[162, 1162], [162], ['Thalamus']],  # Thalamus (level 3): extra seed, not used by Paper/
                    SBAspace=['atlas'], erod_seed=True, smoothSBA=smoothSBA,
                    intra_thresh=0.240, delta_thresh=0.1,
                    oversample_map=False, use_cortical_mask_func=False, n_cut=10, threshold_val=10)