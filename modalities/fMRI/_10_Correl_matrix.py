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



def load_in_memory(func_filename):
    """
    Read a 4D NIfTI once and keep its data in memory. nilearn reads a file path as np.asanyarray(img.dataobj),
    so passing this image to a masker gives exactly the same arrays as passing the path, without decompressing
    the .nii.gz again for every atlas.
    """
    img = nib.load(func_filename)
    return nib.Nifti1Image(np.asanyarray(img.dataobj), img.affine, img.header)


def kept_volumes(func):
    """
    Uncensored volumes of a step-7 residual: step 7 projects with 3dTproject -cenmode ZERO, so a censored
    volume is exactly 0 everywhere (also after the warps, which are linear in the data). Returns a boolean
    (T,) vector; all True for a residual without censoring.

    `func`: path or nibabel image. The data are read in one pass: reading a .nii.gz volume by volume
    (img.dataobj[..., t]) decompresses the file from its start at every volume when indexed_gzip is not
    installed, a cost quadratic in the number of volumes (2026-12-24: 76 s for 200 volumes of 64x64x40,
    1.8 s in one pass).
    """
    img = func if isinstance(func, nib.spatialimages.SpatialImage) else nib.load(func)
    data = np.asanyarray(img.dataobj)
    return np.any(data != 0, axis=(0, 1, 2))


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
####Correlation matrices
#################################################################################################
def _labels_masker(labels_img, TR_val):
    return NiftiLabelsMasker(labels_img=labels_img, detrend=False, smoothing_fwhm=None, low_pass=None,
                             high_pass=None, t_r=TR_val, standardize='zscore_sample', memory=None, verbose=5)


def _match_atlas_grid(atlas_filename, func_filename, diary_file):
    """Resample the subject atlas (in place) to the residual grid when dim/pixdim differ (unchanged rule)."""
    header1 = nib.load(atlas_filename).header
    header2 = nib.load(func_filename).header
    tolerance = 0.00006
    differences = {}
    for field in ['dim', 'pixdim']:
        value1 = header1[field][:4]
        value2 = header2[field][:4]
        if not np.allclose(value1, value2, atol=tolerance):
            differences[field] = (value1, value2)

    if differences:
        run_cmd.msg("INFO: Differences between images:", diary_file, 'OKGREEN')
        for field, values in differences.items():
            run_cmd.msg(f"{field}:", diary_file, 'OKGREEN')
            run_cmd.msg(f"  Image 1: {values[0]}", diary_file, 'OKGREEN')
            run_cmd.msg(f"  Image 2: {values[1]}", diary_file, 'OKGREEN')

            dummy = nilearn.image.resample_to_img(atlas_filename, func_filename, interpolation='nearest')
            dummy.to_filename(atlas_filename)

            extracted_data = nib.load(atlas_filename).get_fdata()
            labeled_img2 = nilearn.image.new_img_like(func_filename, extracted_data, copy_header=True)
            labeled_img2.to_filename(atlas_filename)

            dictionary = {"Sources": [atlas_filename, func_filename],
                          "Description": ' Resampling (resample_to_img, nilearn).'},
            with open(atlas_filename[:-7] + '.json', "w") as outfile:
                outfile.write(json.dumps(dictionary, indent=2))
    else:
        run_cmd.msg("INFO: No differences found in the specified fields.", diary_file, 'OKGREEN')


def _filtered_eroded_atlas(atlas_filename, atlas, panda_file, runname, func_filename, output_results,
                           sing_afni, diary_file, roi_erosion):
    """
    Keep the labels of `panda_file` found in sub-brick atlas[1] (3dcalc), erode them (roi_erosion.py) and
    write <runname>_filtered[_eroded].nii.gz. Returns (eroded atlas path, sorted labels, region names).
    """
    atlas_data = nib.load(atlas_filename).get_fdata()[:, :, :, atlas[1]]
    atlas_flat = np.unique(atlas_data.flatten().astype(int))

    missing_labels = set(panda_file['label']) - set(atlas_flat)
    if missing_labels:
        run_cmd.msg(f'WARNING: labels of {atlas[0]} level {atlas[1]} not found in {atlas_filename}: '
                    f'{sorted(int(m) for m in missing_labels)}', diary_file, 'WARNING')

    filtered_labels = panda_file[panda_file['label'].isin(atlas_flat)]
    filtered_labels = filtered_labels.sort_values('label')
    label_to_region = filtered_labels.set_index('label')['region'].to_dict()
    atlas_filtered_list = [label_to_region[label] for label in atlas_flat if label in label_to_region]

    # new label list with zero for the labels that are not kept (for 3dcalc)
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
               ' -prefix ' + opj(output_results, '_'.join([runname, 'filtered.nii.gz'])) +
               ' -overwrite')
    run_cmd.do(command, diary_file)

    dictionary = {"Sources": [atlas_filename, func_filename],
                  "Description": string_build_atlas2 + ' (3dcalc, AFNI).'},
    with open(opj(output_results, '_'.join([runname, 'filtered.json'])), "w") as outfile:
        outfile.write(json.dumps(dictionary, indent=2))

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
    return output_path, labels_final, atlas_filtered_list


def _extract_time_series(output_path, func_img, func_filename, output_results, runname, labels_final,
                         TR_val, diary_file):
    """Mean time series of the eroded labels; on failure, resample the labels to the residual grid."""
    try:
        return _labels_masker(output_path, TR_val).fit_transform(func_img)
    except Exception as exc:
        run_cmd.msg(f'WARNING: label extraction failed ({exc}); resampling eroded atlas to func grid.',
                    diary_file, 'WARNING')
        rsp_path = opj(output_results, '_'.join([runname, 'filtered', 'eroded', 'rsp.nii.gz']))
        rsp = nilearn.image.resample_to_img(output_path, func_filename, interpolation='nearest')
        rsp = nilearn.image.new_img_like(func_filename, np.asarray(rsp.dataobj), copy_header=True)
        rsp.to_filename(rsp_path)
        time_series = _labels_masker(rsp_path, TR_val).fit_transform(func_img)
        kept = set(np.unique(np.asarray(rsp.dataobj)).astype(int)) - {0}
        lost = [l for l in labels_final if int(l) not in kept]
        if lost:
            raise ValueError(f'Labels lost after resampling to func grid: {lost} — '
                             f'matrix rows would be mislabelled.')
        return time_series


def _write_matrices(time_series, matrix_fit, atlas_filtered_list, labels_final, panda_file, runname,
                    dir_prepro_orig, stats_name, atlas, ID, Session, diary_file):
    for correl_type in matrix_fit:
        output_results = opj(dir_prepro_orig, stats_name, 'Correl_matrix', atlas[0], correl_type)
        if not ope(output_results):
            os.mkdir(output_results)

        correlation_matrix = connectivity_measure(correl_type).fit_transform([time_series])[0]
        # Mask the main diagonal for visualization
        np.fill_diagonal(correlation_matrix, 0)
        plotting.plot_matrix(correlation_matrix, labels=atlas_filtered_list, vmax=0.5, vmin=-0.5)
        plt.savefig(opj(output_results, '_'.join([runname, correl_type + '_matrix.png'])))
        plt.close('all')

        corr_df = pd.DataFrame(correlation_matrix, index=atlas_filtered_list, columns=atlas_filtered_list)
        corr_df.to_csv(opj(output_results, '_'.join([runname, correl_type + '_matrix.csv'])))

        # label -> region check against the label file
        new_df = pd.DataFrame({'labels_final': labels_final, 'atlas_filtered_list': atlas_filtered_list})
        merged_df = pd.merge(new_df, panda_file[['label', 'region']], left_on='labels_final', right_on='label',
                             how='left')
        merged_df['is_consistent'] = (merged_df['atlas_filtered_list'] == merged_df['region'])
        print("Mismatches:\n", merged_df[~merged_df['is_consistent']])
        merged_df.to_csv(opj(output_results, '_'.join([runname, 'check', 'fit', correl_type + '_matrix.csv'])),
                         index=False)

        connection = []
        value = []
        for num in range(len(atlas_filtered_list)):
            for num2 in range(num + 1, len(atlas_filtered_list)):
                connection.append(f"{atlas_filtered_list[num]} to {atlas_filtered_list[num2]}")
                value.append(correlation_matrix[num, num2])
        flattened_df = pd.DataFrame([value], columns=connection)
        flattened_df['ID'] = ID
        flattened_df['Session'] = Session
        run_cmd.msg(str(flattened_df), diary_file, 'OKGREEN')
        flattened_df.to_csv(opj(output_results, '_'.join([runname, 'flattened', correl_type, 'matrix.csv'])),
                            index=False)


def correl_matrix(dir_prepro_orig_postprocessed, RS, nb_run, selected_atlases_matrix, segmentation_name_list,
                  ID, Session, TR_val, dir_prepro_orig_labels, dir_prepro_orig, matrix_fit,
                  sing_afni,diary_file, stats_name='Stats', roi_erosion=roi_erosion_mod.DEFAULT_FRACTION):
    """
    Region-to-region matrices of every run for every [atlas, level] of selected_atlases_matrix.

    2026-12-24: runs are the outer loop so that each residual is read once (in memory) and its censored
    volumes found once, instead of once per atlas/level (8 times with selected_atlases_matrix='all');
    outputs, file names and values are unchanged (tests/unit/test_step10_11_speed.py).
    """
    nl = '##  Working on step ' + str(10) + '(function: _10_Correl_matrix).  ##'
    run_cmd.msg(nl, diary_file, 'HEADER')

    for i in range(int(nb_run)):
        root_RS = extract_filename(RS[i])
        func_filename = opj(dir_prepro_orig_postprocessed, root_RS + '_space-acpc-func_desc-fMRI_residual.nii.gz')

        if not ope(func_filename):
            run_cmd.msg('WARNING: ' + str(func_filename) + ' not found!!', diary_file, 'WARNING')
            continue

        func_img = load_in_memory(func_filename)
        # censored volumes (zeros of -cenmode ZERO) are not samples: dropped before the correlation
        keep = kept_volumes(func_img)
        if keep.sum() < 3:
            raise ValueError(f'{func_filename}: only {int(keep.sum())} uncensored volumes')

        for ndim, panda_file in enumerate(segmentation_name_list):
            atlas = [selected_atlases_matrix[0][ndim], selected_atlases_matrix[1][ndim]]
            runname = '_'.join([atlas[0], str(atlas[1]), 'run', str(i)])
            atlas_filename = opj(dir_prepro_orig_labels, ID + '_seg-' + atlas[0] + '_dseg.nii.gz')

            output_results = opj(dir_prepro_orig, stats_name, 'Correl_matrix', atlas[0])
            os.makedirs(output_results, exist_ok=True)

            run_cmd.msg('working on matrix for ' + str(panda_file['region']), diary_file, 'OKGREEN')

            _match_atlas_grid(atlas_filename, func_filename, diary_file)
            output_path, labels_final, atlas_filtered_list = _filtered_eroded_atlas(
                atlas_filename, atlas, panda_file, runname, func_filename, output_results, sing_afni, diary_file,
                roi_erosion)

            time_series = _extract_time_series(output_path, func_img, func_filename, output_results, runname,
                                               labels_final, TR_val, diary_file)
            if keep.size != time_series.shape[0]:
                raise ValueError(f'{func_filename}: {keep.size} volumes vs {time_series.shape[0]} extracted time points')
            time_series = time_series[keep]
            run_cmd.msg(f'INFO: connectivity on {int(keep.sum())}/{keep.size} uncensored volumes '
                        f'(Pearson for correlation, Ledoit-Wolf only for partial correlation).', diary_file, 'OKGREEN')
            if time_series.shape[1] != len(atlas_filtered_list):
                raise ValueError(f'{time_series.shape[1]} extracted time series vs '
                                 f'{len(atlas_filtered_list)} region names for {atlas[0]}.')

            _write_matrices(time_series, matrix_fit, atlas_filtered_list, labels_final, panda_file, runname,
                            dir_prepro_orig, stats_name, atlas, ID, Session, diary_file)
        del func_img
