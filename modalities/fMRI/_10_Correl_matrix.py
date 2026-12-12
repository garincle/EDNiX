import os
import pandas as pd
import nilearn
from nilearn import plotting
from nilearn.maskers import NiftiLabelsMasker
from nilearn.connectome import ConnectivityMeasure
import matplotlib.pyplot as plt
import numpy as np
import nibabel as nib
import scipy.ndimage as ndimage
import ants
import json

opj = os.path.join
opb = os.path.basename
opd = os.path.dirname
ope = os.path.exists

from Tools import run_cmd
from modalities.fMRI.extract_filename import extract_filename
from modalities.fMRI import roi_erosion as roi_erosion_mod



def kept_volumes(func_filename):
    """
    Uncensored volumes of a step-7 residual: step 7 projects with 3dTproject -cenmode ZERO, so a censored
    volume is exactly 0 everywhere (also after the warps, which are linear in the data). Returns a boolean
    (T,) vector; all True for a residual without censoring.
    """
    img = nib.load(func_filename)
    keep = np.zeros(img.shape[3], dtype=bool)
    for t in range(img.shape[3]):
        keep[t] = np.any(np.asarray(img.dataobj[..., t]) != 0)
    return keep


def connectivity_measure(kind):
    """
    'correlation' and 'covariance': sample (Pearson) estimate. nilearn's default estimator is Ledoit-Wolf,
    whose shrinkage depends on the number of volumes and of regions, so it differed between runs and species
    and the values were not Pearson correlations. 'partial correlation' keeps Ledoit-Wolf, which it needs
    (inverse of a covariance matrix estimated from few volumes).
    """
    from sklearn.covariance import EmpiricalCovariance
    if kind in ('correlation', 'covariance'):
        return ConnectivityMeasure(kind=kind, cov_estimator=EmpiricalCovariance(), standardize='zscore_sample')
    return ConnectivityMeasure(kind=kind, standardize='zscore_sample')


#################################################################################################
####Seed base analysis
#################################################################################################
def correl_matrix(dir_prepro_orig_postprocessed, RS, nb_run, selected_atlases_matrix, segmentation_name_list,
                  ID, Session, TR_val, dir_prepro_orig_labels, dir_prepro_orig, matrix_fit,
                  sing_afni,diary_file, stats_name='Stats', roi_erosion=roi_erosion_mod.DEFAULT_FRACTION):

    nl = '##  Working on step ' + str(10) + '(function: _10_Correl_matrix).  ##'
    run_cmd.msg(nl, diary_file, 'HEADER')

    for ndim, panda_file in enumerate(segmentation_name_list):

        atlas = [selected_atlases_matrix[0][ndim],selected_atlases_matrix[1][ndim]]

        for i in range(int(nb_run)):

            runname = '_'.join([atlas[0],str(atlas[1]), 'run', str(i)])

            root_RS = extract_filename(RS[i])
            func_filename = opj(dir_prepro_orig_postprocessed, root_RS + '_space-acpc-func_desc-fMRI_residual.nii.gz')

            if ope(func_filename):
                atlas_filename = opj(dir_prepro_orig_labels, ID + '_seg-' + atlas[0] + '_dseg.nii.gz')

                output_results = opj(dir_prepro_orig, stats_name)
                if not ope(output_results):
                    os.mkdir(output_results)
                output_results = opj(dir_prepro_orig, stats_name, 'Correl_matrix')
                if not ope(output_results):
                    os.mkdir(output_results)
                output_results = opj(dir_prepro_orig, stats_name, 'Correl_matrix', atlas[0])
                if not ope(output_results):
                    os.mkdir(output_results)

                nl = 'working on matrix for ' + str(panda_file['region'])
                run_cmd.msg(nl, diary_file, 'OKGREEN')

                # Load the NIfTI images
                img1 = nib.load(atlas_filename)
                img2 = nib.load(func_filename)

                # Extract headers
                header1 = img1.header
                header2 = img2.header

                # Compare specific fields
                fields_to_compare = ['dim', 'pixdim']
                tolerance = 0.00006
                differences = {}
                for field in fields_to_compare:
                    value1 = header1[field][:4]
                    value2 = header2[field][:4]
                    if not np.allclose(value1, value2, atol=tolerance):
                        differences[field] = (value1, value2)

                # Print differences
                if differences:
                    nl = "INFO: Differences between images:"
                    run_cmd.msg(nl, diary_file, 'OKGREEN')

                    for field, values in differences.items():

                        nl = f"{field}:"
                        run_cmd.msg(nl, diary_file, 'OKGREEN')
                        nl = f"  Image 1: {values[0]}"
                        run_cmd.msg(nl, diary_file, 'OKGREEN')
                        nl = f"  Image 2: {values[1]}"
                        run_cmd.msg(nl, diary_file, 'OKGREEN')

                        dummy = nilearn.image.resample_to_img(atlas_filename, func_filename, interpolation='nearest')
                        dummy.to_filename(atlas_filename)

                        extracted_data = nib.load(atlas_filename).get_fdata()
                        labeled_img2 = nilearn.image.new_img_like(func_filename, extracted_data, copy_header=True)
                        labeled_img2.to_filename(atlas_filename)

                        dictionary = {"Sources": [atlas_filename,
                                                  func_filename],
                                      "Description": ' Resampling (resample_to_img, nilearn).'},
                        json_object = json.dumps(dictionary, indent=2)
                        with open(atlas_filename[:-7] + '.json', "w") as outfile:
                            outfile.write(json_object)

                else:
                    nl = "INFO: No differences found in the specified fields."
                    run_cmd.msg(nl, diary_file, 'OKGREEN')

                # Load your brain atlas data
                atlas_img = nib.load(atlas_filename)

                atlas_data = atlas_img.get_fdata()[:,:,:,atlas[1]]

                # Flatten the atlas data for easy comparison
                atlas_flat = np.unique(atlas_data.flatten().astype(int))
                atlas_flat[atlas_flat != 0]

                missing_labels = set(panda_file['label']) - set(atlas_flat)
                if missing_labels:
                    run_cmd.msg(nl, diary_file, 'WARNING')

                # Step 1: Filter the labels
                filtered_labels = panda_file[panda_file['label'].isin(atlas_flat)]
                # Sort panda_file to match atlas_flat order
                filtered_labels = filtered_labels.sort_values('label')
                # Step 2: Create a dictionary for quick lookup of regions by label
                label_to_region = filtered_labels.set_index('label')['region'].to_dict()
                # Step 3: Order the regions according to atlas_flat
                atlas_filtered_list = [label_to_region[label] for label in atlas_flat if label in label_to_region]
                '''
                nl =  "INFO: label that you provided"
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =  str(panda_file)
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =  "INFO: label found in the atlas after extraction of the signal :" + str(atlas)
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   str(atlas_flat)
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   "INFO: if we combine them (analyse similarity we ware able to keep:"
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   str(filtered_labels)
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   "INFO: corresponding to the labels"
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   str(atlas_filtered_list)
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                nl =   "INFO: if they are different from the one you provided, you should investigate why!: region too small " + \
                       "for fMRI? error in the labeling? error in the coregistration?, this is not always " + \
                       "a big dill but you should know what happend!!"
                run_cmd.msg(nl, diary_file, 'OKGREEN')
                '''
                ### create a new list of label with zero if not in the new label list (for 3dcalc)
                filtered_labels_list = list(filtered_labels['label'])
                list_old_label = []
                for lab in atlas_flat:
                    if lab in np.array(filtered_labels_list):
                        list_old_label.append(lab)
                    else:
                        list_old_label.append(0)

                string_build_atlas = str('')

                for new_label, old_label in zip(list_old_label, list(atlas_flat)):
                    string_build_atlas = string_build_atlas + '(' + str(int(new_label)) + \
                                         '*(equals(a,' + str(int(old_label)) + ')))+'
                string_build_atlas2 = "'" + string_build_atlas[:-1] + "'"

                command = (sing_afni + '3dcalc' + ' -a ' + atlas_filename + '[' + str(atlas[1]) + '] -expr ' + string_build_atlas2 +
                           ' -prefix ' + opj(output_results, '_'.join([runname,'filtered.nii.gz'])) +
                           ' -overwrite')
                run_cmd.do(command, diary_file)

                dictionary = {"Sources": [atlas_filename,
                                          func_filename],
                              "Description": string_build_atlas2 + ' (3dcalc, AFNI).'},
                json_object = json.dumps(dictionary, indent=2)
                with open(opj(output_results, '_'.join([runname,'filtered.json'])), "w") as outfile:
                    outfile.write(json_object)

                ################## EROD the atlas labels (relative rule, see roi_erosion.py) ##################
                atlas_path = opj(output_results, '_'.join([runname, 'filtered.nii.gz']))
                atlas_img = ants.image_read(atlas_path)
                final_result, erosion_report = roi_erosion_mod.erode_labels(atlas_img.numpy(), roi_erosion=roi_erosion)
                labels_final = sorted(erosion_report.keys())
                run_cmd.msg(f'INFO: ROI erosion (roi_erosion={roi_erosion}): {roi_erosion_mod.summary(erosion_report)}',
                            diary_file, 'OKGREEN')
                run_cmd.msg('INFO: voxels per label before -> after (iterations): ' +
                            ', '.join(f"{k}: {v['voxels_before']}->{v['voxels_after']} ({v['iterations']})"
                                      for k, v in erosion_report.items()), diary_file, 'ENDC')

                final_atlas = ants.from_numpy(final_result, spacing=atlas_img.spacing, origin=atlas_img.origin,
                                              direction=atlas_img.direction)
                output_path = opj(output_results, '_'.join([runname, 'filtered', 'eroded.nii.gz']))
                ants.image_write(final_atlas, output_path)
                dictionary = {"Sources": atlas_filename,
                              "Description": ('No erosion (roi_erosion=None).' if roi_erosion_mod.resolve(roi_erosion) is None
                                             else f'Label-wise erosion: largest k <= {roi_erosion_mod.MAX_ITER} iterations '
                                                  f'keeping >= {roi_erosion} of the label and >= {roi_erosion_mod.MIN_VOXELS} '
                                                  f'voxels, else none (scipy.ndimage, modalities/fMRI/roi_erosion.py).'),
                              "Erosion": {str(k): v for k, v in erosion_report.items()}}
                with open(opj(output_results, '_'.join([runname, 'filtered', 'eroded.json'])), "w") as outfile:
                    outfile.write(json.dumps(dictionary, indent=2))
                run_cmd.msg(f"Eroded atlas saved to: {output_path}", diary_file, 'ENDC')

                ##########################################################################
                NAD_masker = NiftiLabelsMasker(labels_img=opj(output_results, '_'.join([runname,'filtered','eroded.nii.gz'])),
                                                detrend=False,
                                                smoothing_fwhm=None,
                                                low_pass=None,
                                                high_pass=None,
                                                t_r=TR_val,
                                                standardize='zscore_sample',
                                                memory=None, verbose=5)
                try:
                    time_series = NAD_masker.fit_transform(func_filename)
                except Exception as exc:
                    run_cmd.msg(f'WARNING: label extraction failed ({exc}); resampling eroded atlas to func grid.',
                                diary_file, 'WARNING')
                    rsp_path = opj(output_results, '_'.join([runname, 'filtered', 'eroded', 'rsp.nii.gz']))
                    rsp = nilearn.image.resample_to_img(output_path, func_filename, interpolation='nearest')
                    rsp = nilearn.image.new_img_like(func_filename, np.asarray(rsp.dataobj), copy_header=True)
                    rsp.to_filename(rsp_path)
                    NAD_masker = NiftiLabelsMasker(labels_img=rsp_path,
                                                   detrend=False,
                                                   smoothing_fwhm=None,
                                                   low_pass=None,
                                                   high_pass=None,
                                                   t_r=TR_val,
                                                   standardize='zscore_sample',
                                                   memory=None, verbose=5)
                    time_series = NAD_masker.fit_transform(func_filename)
                    kept = set(np.unique(np.asarray(rsp.dataobj)).astype(int)) - {0}
                    lost = [l for l in labels_final if int(l) not in kept]
                    if lost:
                        raise ValueError(f'Labels lost after resampling to func grid: {lost} — '
                                         f'matrix rows would be mislabelled.')
                # censored volumes (zeros of -cenmode ZERO) are not samples: drop them before the correlation
                keep = kept_volumes(func_filename)
                if keep.size != time_series.shape[0]:
                    raise ValueError(f'{func_filename}: {keep.size} volumes vs {time_series.shape[0]} extracted time points')
                if keep.sum() < 3:
                    raise ValueError(f'{func_filename}: only {int(keep.sum())} uncensored volumes')
                time_series = time_series[keep]
                run_cmd.msg(f'INFO: connectivity on {int(keep.sum())}/{keep.size} uncensored volumes '
                            f'(Pearson for correlation, Ledoit-Wolf only for partial correlation).', diary_file, 'OKGREEN')
                if time_series.shape[1] != len(atlas_filtered_list):
                    raise ValueError(f'{time_series.shape[1]} extracted time series vs '
                                     f'{len(atlas_filtered_list)} region names for {atlas[0]}.')
                for correl_type in matrix_fit:

                    output_results = opj(dir_prepro_orig, stats_name, 'Correl_matrix', atlas[0], correl_type)
                    if not ope(output_results):
                        os.mkdir(output_results)


                    correlation_measure = connectivity_measure(correl_type)
                    correlation_matrix = correlation_measure.fit_transform([time_series])[0]

                    # Plot the correlation matrix
                    # Mask the main diagonal for visualization:
                    np.fill_diagonal(correlation_matrix, 0)
                    # The labels we have start with the background (0), hence we skip the
                    # first label
                    # matrices are ordered for block-like representation
                    '''
                    nl = str(correlation_matrix.shape)
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    nl = str(len(panda_file['region']))
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    nl = str(correlation_matrix)
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    '''
                    plotting.plot_matrix(
                        correlation_matrix,
                        labels=atlas_filtered_list,
                        vmax=0.5,
                        vmin=-0.5)
                    plt.savefig(opj(output_results,'_'.join([runname, correl_type + '_matrix.png'])))
                    plt.close('all')
                    # Convert correlation matrix to a DataFrame
                    corr_df = pd.DataFrame(correlation_matrix, index=atlas_filtered_list, columns=atlas_filtered_list)
                    corr_df.to_csv(opj(output_results,'_'.join([runname, correl_type + '_matrix.csv'])))

                    # Correctly construct new_df from lists
                    new_df = pd.DataFrame({
                        'labels_final': labels_final,  # List of labels (e.g., [1, 2, 3])
                        'atlas_filtered_list': atlas_filtered_list  # List of regions (e.g., ['A', 'B', 'C'])
                    })

                    # Merge with panda_file to verify regions
                    merged_df = pd.merge(
                        new_df,
                        panda_file[['label', 'region']],
                        left_on='labels_final',
                        right_on='label',
                        how='left'  # Keep all rows from new_df, add matches from panda_file
                    )

                    # Check for mismatches (optional)
                    merged_df['is_consistent'] = (
                            merged_df['atlas_filtered_list'] == merged_df['region']
                    )
                    print("Mismatches:\n", merged_df[~merged_df['is_consistent']])

                    # Save the merged DataFrame
                    merged_df.to_csv(opj(output_results,'_'.join([runname,'check','fit', correl_type + '_matrix.csv'])),index=False)

                    connection = []
                    value  = []
                    # Iterate through the matrix to populate the list
                    for num in range(len(atlas_filtered_list)):
                        for num2 in range(num + 1, len(atlas_filtered_list)):
                            connection.append(f"{atlas_filtered_list[num]} to {atlas_filtered_list[num2]}")
                            value.append(correlation_matrix[num, num2])
                    '''
                    nl = str(connection)
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    nl = str(value)
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    nl = str(len(connection))
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    nl = str(len(value))
                    run_cmd.msg(nl, diary_file, 'OKGREEN')
                    '''
                    # Create DataFrame from the list
                    flattened_df = pd.DataFrame([value], columns=connection)
                    flattened_df['ID'] = ID
                    flattened_df['Session'] = Session

                    # Display the flattened DataFrame
                    nl = str(flattened_df)
                    run_cmd.msg(nl, diary_file, 'OKGREEN')

                    # Optionally, save the flattened DataFrame to a CSV file
                    flattened_df.to_csv(opj(output_results,'_'.join([runname,'flattened',correl_type,'matrix.csv'])), index=False)

            else:
                nl = 'WARNING: ' + str(func_filename) + ' not found!!'
                run_cmd.msg(nl, diary_file, 'WARNING')