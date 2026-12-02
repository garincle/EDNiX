import os
import sys
from Tools import getpath
import subprocess
import datetime
from Tools import run_cmd
import shutil
from Tools import check_nii
import ants


class bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    OKCYAN = '\033[96m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'

#Path to the excels files and data structure
opj = os.path.join
opb = os.path.basename
opn = os.path.normpath
opd = os.path.dirname
ope = os.path.exists


def _native_paths(data_path, ID, type_norm):
    _, dir_transfo, _, dir_prepro, _, volumes_dir, _, masks_dir = getpath.anat(
        data_path, '', '', False, False, 'native')
    return dict(
        input4msk   = opj(dir_prepro, ID + '_space-raw_desc-Bias_' + type_norm + '.nii.gz'),
        output4mask = opj(masks_dir, ID + '_desc-step1_mask.nii.gz'),
        final_mask  = opj(masks_dir, '_'.join([ID, 'final', 'mask.nii.gz'])),
        qc_mask     = opj(masks_dir, ID + '_space-raw_desc-backtonative_mask.nii.gz'),
        acpc_mat    = opj(dir_transfo, 'acpc_0GenericAffine.mat'),
        acpc_masks  = [opj(masks_dir, ID + '_backtonative_mask.nii.gz'),
                       opj(masks_dir, ID + '_space-acpc_mask.nii.gz')])


def _open_itk_and_detect(input4msk, seg, final_mask, itk_sif, diary_file):
    """Open ITK-SNAP (blocking) on input4msk [+ seg]; True if final_mask was created/modified meanwhile."""
    run_cmd.msg('INFO: to use a hand-corrected mask, save it (Segmentation > Save As) as: ' + final_mask,
                diary_file, 'OKGREEN')

    mtime_before = os.path.getmtime(final_mask) if ope(final_mask) else None
    seg_mtime_before = os.path.getmtime(seg) if seg else None

    command = 'itksnap -g ' + input4msk + (' -s ' + seg if seg else '')
    print(bcolors.OKGREEN + 'INFO: Running command:' + bcolors.ENDC, command)
    result = subprocess.run(itk_sif + command, shell=True)
    if result.returncode == 0:
        print(bcolors.OKGREEN + 'INFO: Command completed successfully.' + bcolors.ENDC)
    else:
        print(bcolors.WARNING + 'WARNING: Command failed with return code:' + bcolors.ENDC, result.returncode)

    mask_was_updated = False
    if ope(final_mask):
        mtime_after = os.path.getmtime(final_mask)
        if mtime_before is None:
            mask_was_updated = True
            run_cmd.msg('INFO: new final mask saved by user — _2_clean_anat will be re-run.',
                        diary_file, 'OKGREEN')
        elif mtime_after != mtime_before:
            mask_was_updated = True
            before_str = datetime.datetime.fromtimestamp(mtime_before).strftime('%Y-%m-%d %H:%M:%S')
            after_str  = datetime.datetime.fromtimestamp(mtime_after).strftime('%Y-%m-%d %H:%M:%S')
            run_cmd.msg(f'INFO: final mask was updated ({before_str} → {after_str}) — '
                        f'_2_clean_anat will be re-run.', diary_file, 'OKGREEN')
        else:
            run_cmd.msg('INFO: final mask unchanged — _2_clean_anat will not be re-run.',
                        diary_file, 'OKGREEN')
    else:
        run_cmd.msg('INFO: no final mask saved — _2_clean_anat will not be re-run.',
                    diary_file, 'OKGREEN')

    if (not mask_was_updated and seg and seg != final_mask and ope(seg)
            and os.path.getmtime(seg) != seg_mtime_before):
        run_cmd.msg('WARNING: edits were saved in ' + seg + ', which EDNiX does not read back. '
                    'Copy it to ' + final_mask + ' and re-run step 2 to use it.', diary_file, 'WARNING')
    return mask_was_updated


def _itk_check_masks(data_path, ID, type_norm, itk_sif, diary_file):
    """
    itk_1: ITK-SNAP on the native (space-raw, non-acpc) Bias image with the step-1 mask:
    {ID}_final_mask (manual) if it exists, else {ID}_desc-step1_mask (step 2 output).
    The mask is resampled onto the Bias grid first (check_nii.resamp, nearest, in place).
    If neither exists (e.g. desc-step1_mask removed by _100_Data_Clean) the image opens alone.
    Returns True if {ID}_final_mask was created or modified while ITK-SNAP was open.
    """
    with open(diary_file, 'a') as diary:
        diary.write(f'\n{datetime.datetime.now()}\nRun anat._itk1_QC._itk_check_masks\n')

    p = _native_paths(data_path, ID, type_norm)
    if not ope(p['input4msk']):
        run_cmd.msg('WARNING: ' + p['input4msk'] + ' not found (step 1 not run?) — itk_1 skipped.',
                    diary_file, 'WARNING')
        return False

    seg = ''
    if ope(p['final_mask']):
        run_cmd.msg('WARNING: We found an already existing final mask !!! No Skullstrip will be performed!',
                    diary_file, 'WARNING')
        shutil.copyfile(p['final_mask'], p['output4mask'])
        seg = p['output4mask']
    elif ope(p['output4mask']):
        seg = p['output4mask']
    else:
        run_cmd.msg('WARNING: neither ' + opb(p['final_mask']) + ' nor ' + opb(p['output4mask']) +
                    ' found — ITK-SNAP opens the image only (use itk_backtonative to check the final mask).',
                    diary_file, 'WARNING')
    if seg:
        check_nii.resamp(seg, p['input4msk'], 'msk', '', '', diary_file, '')

    return _open_itk_and_detect(p['input4msk'], seg, p['final_mask'], itk_sif, diary_file)


def _itk_backtonative(data_path, ID, type_norm, itk_sif, diary_file):
    """
    On-demand QC: map the final whole-brain acpc mask ({ID}_backtonative_mask if it exists,
    else {ID}_space-acpc_mask) back onto the native Bias grid with the inverse of
    matrices/acpc_0GenericAffine.mat (genericLabel), write it to
    {ID}_space-raw_desc-backtonative_mask.nii.gz and open ITK-SNAP on it.
    Never writes {ID}_final_mask: saving it there is the user's decision.
    Returns True if {ID}_final_mask was created or modified while ITK-SNAP was open
    (then steps 2 -> 8 must be re-run to propagate it).
    """
    with open(diary_file, 'a') as diary:
        diary.write(f'\n{datetime.datetime.now()}\nRun anat._itk1_QC._itk_backtonative\n')

    p = _native_paths(data_path, ID, type_norm)
    acpc_mask = next((m for m in p['acpc_masks'] if ope(m)), None)
    missing = [f for f in [p['input4msk'], p['acpc_mat']] if not ope(f)]
    if acpc_mask is None:
        missing.append(' or '.join(opb(m) for m in p['acpc_masks']))
    if missing:
        run_cmd.msg('WARNING: itk_backtonative skipped, missing: ' + ', '.join(missing), diary_file, 'WARNING')
        return False

    run_cmd.msg('INFO: ' + opb(acpc_mask) + ' -> native space (inverse of ' + opb(p['acpc_mat']) +
                ') -> ' + opb(p['qc_mask']), diary_file, 'OKGREEN')
    REF = ants.image_read(p['input4msk'])
    msk = ants.apply_transforms(fixed=REF, moving=ants.image_read(acpc_mask),
                                transformlist=[p['acpc_mat']], whichtoinvert=[True],
                                interpolator='genericLabel')
    msk = ants.from_numpy((msk.numpy() > 0.5).astype('uint8'),
                          origin=REF.origin, spacing=REF.spacing, direction=REF.direction)
    ants.image_write(msk, p['qc_mask'])

    return _open_itk_and_detect(p['input4msk'], p['qc_mask'], p['final_mask'], itk_sif, diary_file)


if __name__ == '__main__':
    # python -m modalities.anat.loop1._itk1_QC <data_path (sub-X/ses-Y)> <ID> <type_norm> [itk_sif prefix]
    _data_path, _ID, _type_norm = sys.argv[1:4]
    _itk_sif = sys.argv[4] if len(sys.argv) > 4 else ''
    _diary = opj(_data_path, 'anat', 'itk_backtonative_diary.txt')
    _itk_backtonative(_data_path, _ID, _type_norm, _itk_sif, _diary)
