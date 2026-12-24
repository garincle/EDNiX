import os
import nilearn
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Set the non-interactive backend
import matplotlib.pyplot as plt
from nilearn import image,plotting
from nilearn.image import resample_to_img
from nilearn.maskers import NiftiMasker,NiftiLabelsMasker
import nibabel as nib
import scipy.ndimage as ndimage
import ants
import json

opj = os.path.join
opb = os.path.basename
opd = os.path.dirname
ope = os.path.exists
opi = os.path.isfile

from Tools import run_cmd
from modalities.fMRI.extract_filename import extract_filename
from modalities.fMRI import roi_erosion as roi_erosion_mod
from modalities.fMRI._10_Correl_matrix import load_in_memory
from nilearn._utils.niimg_conversions import check_same_fov


#################################################################################################
####Seed base analysis
################################################################################################# 
def SBA(SBAspace, BASE_SS_coregistr, erod_seed, dir_prepro_orig_labels, dir_prepro_orig, dir_prepro_orig_process,
    dir_prepro_acpc_labels,dir_prepro_acpc, dir_prepro_acpc_postprocessed, anat_subject, dir_prepro_acpc_process,
    RS, nb_run, selected_atlases, panda_files, oversample_map, use_cortical_mask_func, dir_prepro_acpc_masks, TfMRI, ID,
    dir_prepro_template_postprocessed, dir_prepro_template_labels, dir_prepro_template_masks, dir_prepro_orig_postprocessed,
    n_cut, threshold_val, sing_afni, diary_file, smoothSBA, TR_val, dir_prepro_template, dir_prepro_template_process,
    stats_name='Stats', roi_erosion=roi_erosion_mod.DEFAULT_FRACTION):


    nl = '##  Working on step ' + str(11) + '(function: _11_Seed_base_many_regionsatlas).  ##'
    run_cmd.msg(nl,diary_file,'HEADER')

    for space in SBAspace:
        for i in range(int(nb_run)):
            root_RS = extract_filename(RS[i])
            if space=='func':
                atlas_dir = dir_prepro_orig_labels
                direction_results = opj(dir_prepro_orig, stats_name)
                if not ope(direction_results):
                    os.mkdir(direction_results)
                direction_results = opj(dir_prepro_orig, stats_name, 'SBA')
                if not ope(direction_results):
                    os.mkdir(direction_results)

                func_filename     = opj(dir_prepro_orig_postprocessed, root_RS + '_space-acpc-func_desc-fMRI_residual.nii.gz')

                if oversample_map == True:
                    ### not possible yet
                    studytemplatebrain = opj(dir_prepro_orig_process, ('_').join(['anat_space-acpc-func', TfMRI + '.nii.gz']))
                else:
                    studytemplatebrain = opj(dir_prepro_orig_process, ('_').join(['anat_space-acpc-func', TfMRI + '.nii.gz']))

                if use_cortical_mask_func == True:
                    cortical_mask_func = opj(dir_prepro_acpc_masks,'Gmask.nii.gz')
                else:
                    cortical_mask_func = opj(dir_prepro_acpc_masks,'mask_ref.nii.gz')

            elif space=='anat':
                atlas_dir = dir_prepro_acpc_labels
                direction_results = opj(dir_prepro_acpc, stats_name)
                if not ope(direction_results):
                    os.mkdir(direction_results)
                direction_results = opj(dir_prepro_acpc, stats_name, 'SBA')
                if not ope(direction_results):
                    os.mkdir(direction_results)

                func_filename     = opj(dir_prepro_acpc_postprocessed, root_RS + '_space-acpc-anat_desc-fMRI_residual.nii.gz')

                if oversample_map == True:
                    ## to test
                    studytemplatebrain = anat_subject
                else:
                    studytemplatebrain = opj(dir_prepro_acpc_process, ('_').join(['anat_space-acpc_res-func', TfMRI + '.nii.gz']))

                if use_cortical_mask_func == True:
                    cortical_mask_func = opj(dir_prepro_acpc_masks,'Gmask.nii.gz')
                else:
                    cortical_mask_func = opj(dir_prepro_acpc_masks,'mask_ref.nii.gz')

            elif space == 'atlas':
                direction_results = opj(dir_prepro_template, stats_name)
                if not ope(direction_results):
                    os.mkdir(direction_results)
                direction_results = opj(dir_prepro_template, stats_name, 'SBA')
                if not ope(direction_results):
                    os.mkdir(direction_results)
                atlas_dir = dir_prepro_template_labels
                func_filename     = opj(dir_prepro_template_postprocessed, root_RS + '_space-template_desc-fMRI_residual.nii.gz')

                if oversample_map == True:
                    studytemplatebrain = BASE_SS_coregistr
                else:
                    studytemplatebrain = opj(dir_prepro_template_process,'BASE_SS_fMRI.nii.gz')

                if use_cortical_mask_func == True:
                    cortical_mask_func = opj(dir_prepro_template_masks,'Gmask.nii.gz')
                else:
                    cortical_mask_func = opj(dir_prepro_template_masks, 'mask_ref.nii.gz')
            else:
                nl = 'WARNING: will not perform ' + str(direction_results) + ' space because SBAspace is ' + str(SBAspace)
                run_cmd.msg(nl,diary_file,'WARNING')


            if ope(func_filename):
                # Get the global signal within the brain (or gray matter) mask
                resampled_cortical_mask_func = resample_to_img(cortical_mask_func, func_filename,
                                                               interpolation='nearest')
                resampled_cortical_mask_func.to_filename(opj(direction_results, 'cortical_mask_funcrsp.nii.gz'))

                extracted_data2 = nib.load(opj(direction_results, 'cortical_mask_funcrsp.nii.gz')).get_fdata()
                labeled_img2 = image.new_img_like(func_filename, extracted_data2, copy_header=True)
                labeled_img2.to_filename(opj(direction_results, 'cortical_mask_funcrsp.nii.gz'))
                dictionary = {"Sources": [cortical_mask_func,
                                          func_filename],
                              "Description": ' resampling (nilearn)', },
                json_object = json.dumps(dictionary, indent=2)
                with open(opj(direction_results, 'cortical_mask_funcrsp.json'), "w") as outfile:
                    outfile.write(json_object)

                # The residual is read and smoothed ONCE per run and space, then shared by the brain masker and
                # every seed (2026-12-24; before, each seed masker re-read the .nii.gz and re-smoothed the whole
                # 4D). nilearn's maskers smooth with image.smooth_img on the full image, so the values are the
                # same; the brain masker keeps its own smoothing if it would first resample to its mask grid.
                func_img = load_in_memory(func_filename)
                fwhm = (smoothSBA or None)
                func_smoothed = image.smooth_img(func_img, fwhm) if fwhm is not None else func_img
                mask_funcrsp = opj(direction_results, 'cortical_mask_funcrsp.nii.gz')
                if check_same_fov(func_img, nib.load(mask_funcrsp)):
                    brain_masker = NiftiMasker(standardize="zscore_sample", smoothing_fwhm=None,
                                               memory_level=0, verbose=1, t_r=TR_val, mask_img=mask_funcrsp)
                    brain_time_series = brain_masker.fit_transform(func_smoothed)
                else:
                    brain_masker = NiftiMasker(standardize="zscore_sample", smoothing_fwhm=fwhm,
                                               memory_level=0, verbose=1, t_r=TR_val, mask_img=mask_funcrsp)
                    brain_time_series = brain_masker.fit_transform(func_img)
                print(selected_atlases)
                print(panda_files)
                for panda_file, atlas in zip(panda_files, selected_atlases):
                    atlas_filename = opj(atlas_dir, ID + '_seg-' + atlas[0] + '_dseg.nii.gz')

                    ##########################################################################
                    def format_seed_name(seed_name):
                        # Define characters to be replaced with underscores
                        replace_chars = [' ', '(', ')', ',', '/', ':', ';', '.', '-']

                        # Replace each character in replace_chars with underscores
                        for char in replace_chars:
                            seed_name = seed_name.replace(char, '_')

                        # Remove any other non-alphanumeric characters except for underscores
                        formatted_name = ''.join(char for char in seed_name if char.isalnum() or char == '_')

                        # Remove any leading or trailing underscores (optional)
                        formatted_name = formatted_name.strip('_')
                        return formatted_name

                    for column, row in panda_file.T.items():
                        Seed_name = row['region']
                        Seed_name = format_seed_name(Seed_name)
                        Seed_label = row['label']

                        direction_result_seed = opj(direction_results, Seed_name)
                        if not ope(direction_result_seed):
                            os.mkdir(direction_result_seed)

                        atlas_path = opj(direction_result_seed, Seed_name + '.nii.gz')

                        command = (sing_afni + '3dcalc -overwrite -a ' + atlas_filename + '[' + str(atlas[1]) +']' +
                                   ' -expr "ispositive(a)*(iszero(ispositive((a-' + str(Seed_label) + ')^2)))" -prefix '
                                   + atlas_path)
                        run_cmd.do(command,diary_file)
                        dictionary = {"Sources": atlas_filename,
                                      "Description": 'ispositive(a)*(iszero(ispositive((a-' + str(Seed_label) + ')^2))) (3dcalc, AFNI).'},
                        json_object = json.dumps(dictionary, indent=2)
                        with open(atlas_path[:-7] +  '.json',"w") as outfile:
                            outfile.write(json_object)

                        # Load the atlas
                        atlas_img = ants.image_read(atlas_path)

                        # Get the unique region labels in the atlas
                        labels = np.unique(atlas_img.numpy())  # Assumes label 0 is background

                        # Check if all the values in the image are zero
                        if np.all(labels == 0):
                            nl = "WARNING: The NIfTI image is empty (all voxel values are zero)."
                            run_cmd.msg(nl, diary_file, 'WARNING')

                            diary_file_WARNING = opj(opd(opd(direction_results)), 'SEED_' + str(Seed_name) + '_EMPTY_WARNING.txt')
                            if not opi(diary_file_WARNING):
                                diary_file_WARNING_file = open(diary_file_WARNING, "w")
                                diary_file_WARNING_file.write(f'\n{nl}')
                            else:
                                diary_file_WARNING_file = open(diary_file_WARNING, "a")
                                diary_file_WARNING_file.write(f'\n{nl}')
                            diary_file_WARNING_file.close()

                        else:
                            ## to prevent as much as possible the occurrence of spatial overlaps between the seeds
                            # that would create statistical dependencies between the voxels
                            # (because of interpolations during every normalization steps and the spatial smoothing)
                            # we added this additional "security" :

                            #####        Erosion of the seed, if possible        #####
                            # Same relative rule as the regions of step 10 (roi_erosion.py): largest erosion
                            # (<= 2 voxels) that keeps >= roi_erosion of the seed and >= 10 voxels, else none.
                            final_result, seed_report = roi_erosion_mod.erode_labels(
                                atlas_img.numpy(), roi_erosion=(roi_erosion if erod_seed else None))
                            for _lab, _r in seed_report.items():
                                run_cmd.msg(f"INFO: seed {Seed_name} (label {Seed_label}): {_r['voxels_before']} -> "
                                            f"{_r['voxels_after']} voxels, eroded by {_r['iterations']} voxel(s) "
                                            f"(erod_seed={erod_seed}, roi_erosion={roi_erosion})", diary_file, 'OKGREEN')

                            # Save the final eroded atlas
                            output_path = opj(direction_result_seed, Seed_name + 'eroded.nii.gz')

                            final_atlas = ants.from_numpy(final_result, spacing=atlas_img.spacing,
                                                          origin=atlas_img.origin, direction=atlas_img.direction)
                            ants.image_write(final_atlas, output_path)

                            dictionary = {"Sources": atlas_filename,
                                          "Description": 'ispositive(a)*(iszero(ispositive((a-' + str(Seed_label) + ')^2))) (3dcalc, AFNI).'},
                            json_object = json.dumps(dictionary, indent=2)
                            with open(output_path[:-7] + '.json', "w") as outfile:
                                outfile.write(json_object)

                            nl = f"Eroded atlas saved to: {output_path}"
                            run_cmd.msg(nl, diary_file, 'OKGREEN')

                            # Get the global signal within each seed
                            labels_img = resample_to_img(output_path, func_filename, interpolation='nearest')
                            labels_img.to_filename(opj(direction_result_seed, Seed_name + 'rsp.nii.gz'))

                            extracted_data2 = nib.load(opj(direction_result_seed, Seed_name + 'rsp.nii.gz')).get_fdata()
                            labeled_img2    = image.new_img_like(func_filename,
                                extracted_data2, copy_header=True)
                            labeled_img2.to_filename(opj(direction_result_seed, Seed_name + 'rsp.nii.gz'))
                            dictionary = {"Sources": [output_path,
                                                      func_filename],
                                          "Description": ' resampling (nilearn)',},
                            json_object = json.dumps(dictionary, indent=2)
                            with open(opj(direction_result_seed, Seed_name + 'rsp.json'), "w") as outfile:
                                outfile.write(json_object)

                            # labels are resampled to the data, the data are not changed: smoothing them
                            # beforehand (func_smoothed) gives the same seed time series
                            seed_masker = NiftiLabelsMasker(labels_img=opj(direction_result_seed, Seed_name + 'rsp.nii.gz'),
                                                            standardize='zscore_sample', resampling_target= 'data', smoothing_fwhm=None,
                                                            memory_level=0, verbose=1, t_r=TR_val)
                            seed_time_serie = seed_masker.fit_transform(func_smoothed)

                            ###########################################################################################
                            ##               Perform the seed-to-voxel correlation analysis                         ##
                            ###########################################################################################
                            # calculate the correlations
                            seed_to_voxel_correlations = (np.dot(brain_time_series.T, seed_time_serie) /
                                                          seed_time_serie.shape[0])
                            seed_to_voxel_correlations_img = brain_masker.inverse_transform(
                                seed_to_voxel_correlations.T)
                            seed_to_voxel_correlations_img.to_filename(opj(direction_result_seed, root_RS + '_correlations.nii.gz'))
                            seed_to_voxel_correlations_img = nib.load(opj(direction_result_seed, root_RS + '_correlations.nii.gz')).get_fdata()
                            seed_to_voxel_correlations_img = image.new_img_like(func_filename,seed_to_voxel_correlations_img, copy_header=True)
                            seed_to_voxel_correlations_img.to_filename(opj(direction_result_seed, root_RS + '_correlations.nii.gz'))

                            dictionary = {"Sources": [opj(direction_result_seed,Seed_name + 'rsp.nii.gz'),
                                                      opj(direction_result_seed, Seed_name + 'cortical_mask_funcrsp.nii.gz')],
                                          "Description": ' Signal Correlation (nilearn)', },
                            json_object = json.dumps(dictionary, indent=2)
                            with open(opj(direction_result_seed, root_RS + '_correlations.json'), "w") as outfile:
                                outfile.write(json_object)


                            # Fisher-z transformation

                            seed_to_voxel_correlations_fisher_z = np.arctanh(seed_to_voxel_correlations)
                            nl = "Seed-to-voxel correlation Fisher-z transformed: min = %.3f; max = %.3f" % (seed_to_voxel_correlations_fisher_z.min(),
                                                                                                             seed_to_voxel_correlations_fisher_z.max())
                            run_cmd.msg(nl, diary_file, 'OKGREEN')

                            seed_to_voxel_correlations_img_fish = brain_masker.inverse_transform(
                                seed_to_voxel_correlations_fisher_z.T)
                            seed_to_voxel_correlations_img_fish.to_filename(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz'))
                            seed_to_voxel_correlations_img_fish = nib.load(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz')).get_fdata()
                            seed_to_voxel_correlations_img_fish = image.new_img_like(opj(direction_result_seed, root_RS + '_correlations.nii.gz'),seed_to_voxel_correlations_img_fish, copy_header=True)
                            seed_to_voxel_correlations_img_fish.to_filename(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz'))

                            dictionary = {"Sources": opj(direction_result_seed, root_RS + '_correlations.nii.gz'),
                                          "Description": ' Fisher transformation (numpy)', },
                            json_object = json.dumps(dictionary, indent=2)
                            with open(opj(direction_result_seed, root_RS + '_correlations_fish.json'), "w") as outfile:
                                outfile.write(json_object)

                            correlation_img = ants.image_read(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz'))
                            correlation_val = np.unique(correlation_img.numpy())  # Assumes label 0 is background

                            # Check if all the values in the image are zero
                            if np.all(correlation_val == 0):
                                nl = "WARNING: The NIfTI image is empty (all voxel values are zero)."
                                run_cmd.msg(nl, diary_file, 'WARNING')

                            else:
                                #### Remove an arbitrary percentage of the Zscore map
                                thresholded_map = opj(direction_result_seed, 'higher_threshold.nii.gz')
                                threshold_val99 = 99
                                loadimg         = nib.load(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz')).get_fdata()

                                loadimgsort99 =  np.percentile(np.abs(loadimg)[np.abs(loadimg)>0], threshold_val99)
                                custom_thresh =  np.percentile(np.abs(loadimg)[np.abs(loadimg)>0], threshold_val)

                                mask_imag = nilearn.image.threshold_img(opj(direction_result_seed, root_RS + '_correlations_fish.nii.gz'), custom_thresh)
                                mask_imag.to_filename(thresholded_map)


                                labels_img = resample_to_img(thresholded_map,studytemplatebrain, interpolation='nearest')
                                labels_img.to_filename(thresholded_map)
                                extracted_data2 = nib.load(thresholded_map).get_fdata()
                                labeled_img2    = image.new_img_like(studytemplatebrain,extracted_data2, copy_header=True)
                                labeled_img2.to_filename(thresholded_map)

                                dictionary = {"Sources": opj(direction_result_seed, root_RS + '_correlations_fish_custom_thresh.nii.gz'),
                                              "Description": ' remove the ' + str(custom_thresh) + ' percent', },
                                json_object = json.dumps(dictionary, indent=2)
                                with open(thresholded_map[:-7] + '.json', "w") as outfile:
                                    outfile.write(json_object)

                                # PLot the results
                                display = plotting.plot_stat_map(thresholded_map, threshold=custom_thresh, vmax=loadimgsort99,
                                    colorbar=True, bg_img=studytemplatebrain, display_mode='mosaic', cut_coords=(n_cut, n_cut, n_cut))
                                display.savefig(opj(direction_result_seed, root_RS + '_.jpg'))
                                display.close()
                                plt.close('all')

            else:
                nl = 'WARNING: ' + str(func_filename) + ' not found!!'
                run_cmd.msg(nl, diary_file, 'WARNING')