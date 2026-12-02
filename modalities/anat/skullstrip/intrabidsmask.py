#########################################################################
###   Skull stripping by registration to a reference session of the   ###
###   same BIDS (no template): 'IntraBIDS' / 'IntraBIDS_<n>'          ###
#########################################################################
# step 1 (raw grid, whole head)  : rigid ref -> subject, ref brain mask carried to the subject, large dilation
# step 2 (acpc grid, SS-step1)   : affine + SyN ref -> subject, ref brain mask carried to the subject, closing
# The registration goes ref (moving) -> subject (fixed): the warped ref mask is already on the subject's native grid,
# so the "back to native" is the single genericLabel resampling of apply_transforms (no second interpolation).
# Reference mask : <ref>_final_mask(.nii.gz / _2) if it exists, else muSkullStrip_cross_speciesV2 (model-legacy-ep9)
# on the reference image, cached in the reference preprocessing folder.

import os
import glob
import json
import shutil
import numpy as np
import ants

opj = os.path.join
opb = os.path.basename
opd = os.path.dirname
ope = os.path.exists
opn = os.path.normpath

from Tools import run_cmd
from Tools import getpath
from modalities.anat.skullstrip import Unetmask

REF_UNET_MODEL   = 'model-legacy-ep9'   # = muSkullStrip_cross_speciesV2
STEP1_DILATE     = 8                    # voxels, default dilation of the carried mask in step 1
STEP2_CLOSE      = 0                    # voxels, default closing (dilate n, erode n) in step 2
VOLUME_RATIO_OK  = (0.6, 1.6)           # subject / reference brain volume (mm3) outside -> warning
SEED             = 1


def _step_from_maskname(end_maskname):
    """1 for <ID>_final_mask.nii.gz (loop1), 2 for <ID>_final_mask_2.nii.gz (loop2)"""
    if end_maskname.endswith('final_mask_2.nii.gz'):
        return 2
    if end_maskname.endswith('final_mask.nii.gz'):
        return 1
    raise ValueError('IntraBIDS: cannot tell the skull-strip step from ' + end_maskname)


def _suffix_value(brain_skullstrip, step):
    """'IntraBIDS' -> step default ; 'IntraBIDS_<n>' -> n voxels (dilation in step 1, closing in step 2)"""
    if brain_skullstrip == 'IntraBIDS':
        return STEP1_DILATE if step == 1 else STEP2_CLOSE
    return int(brain_skullstrip.split('_')[1])


def _ref_files(anat_ref_path, step, masking_img):
    """reference image and its final mask (may not exist) for the step, + the cache name of its U-Net mask"""
    ref_ID, _, ref_data_path = anat_ref_path
    _, _, _, dir_prepro_ref, _, volumes_dir_ref, _, masks_dir_ref = getpath.anat(ref_data_path, '', '', False, False,
                                                                                 'native')
    if step == 1:
        ref_img   = opj(dir_prepro_ref, ref_ID + '_space-raw_desc-Bias_' + masking_img + '.nii.gz')
        ref_final = opj(masks_dir_ref, ref_ID + '_final_mask.nii.gz')
        ref_cache = opj(dir_prepro_ref, ref_ID + '_space-raw_desc-intraBIDSref_mask.nii.gz')
    else:
        ref_img   = opj(volumes_dir_ref, ref_ID + '_space-acpc_desc-SS-step1_' + masking_img + '.nii.gz')
        ref_final = opj(masks_dir_ref, ref_ID + '_final_mask_2.nii.gz')
        ref_cache = opj(dir_prepro_ref, ref_ID + '_space-acpc_desc-intraBIDSref_mask.nii.gz')
    return ref_img, ref_final, ref_cache, masks_dir_ref


def _ref_mask(ref_img, ref_final, ref_cache, dir_prepro, Unetpath, sing_afni, diary_file):
    """binary reference mask on the reference image grid: final mask (manual) first, else cached U-Net V2 mask.
    The U-Net runs in a private folder of the calling session and the result is moved in place with os.replace,
    so parallel workers (run_all split) never read a half-written cache."""
    REF = ants.image_read(ref_img)
    if ope(ref_final):
        run_cmd.msg('INFO: IntraBIDS reference mask = ' + ref_final, diary_file, 'OKGREEN')
        M = ants.image_read(ref_final)
        source = ref_final
    else:
        stale = (not ope(ref_cache)) or os.path.getmtime(ref_cache) < os.path.getmtime(ref_img)
        if stale:
            run_cmd.msg('INFO: IntraBIDS: no reference final mask, muSkullStrip_cross_speciesV2 on ' + ref_img,
                        diary_file, 'OKGREEN')
            tmp_dir = opj(dir_prepro, 'intraBIDS_ref_' + str(os.getpid()))
            os.makedirs(tmp_dir, exist_ok=True)
            try:
                tmp_img = opj(tmp_dir, opb(ref_img))
                shutil.copyfile(ref_img, tmp_img)       # muSkullStrip writes next to its input name in -out
                tmp_out = opj(tmp_dir, 'ref_mask.nii.gz')
                Unetmask.do(tmp_img, tmp_out, REF_UNET_MODEL, Unetpath, ' -fill_holes', sing_afni, diary_file)
                os.replace(tmp_out, ref_cache)
                os.replace(opj(tmp_dir, 'ref_mask.json'), ref_cache[:-7] + '.json')
            finally:
                shutil.rmtree(tmp_dir, ignore_errors=True)
        else:
            run_cmd.msg('INFO: IntraBIDS reference mask (cached U-Net V2) = ' + ref_cache, diary_file, 'OKGREEN')
        M = ants.image_read(ref_cache)
        source = ref_cache
    # the final masks are written by ITK-SNAP on the image grid, but nothing enforces it: put it on the image grid
    M = ants.resample_image_to_target(ants.threshold_image(M, 0.5, 1e30, 1, 0), REF, interp_type='genericLabel')
    M = ants.iMath(ants.threshold_image(M, 0.5, 1e30, 1, 0), 'GetLargestComponent')
    if M.sum() == 0:
        raise Exception(run_cmd.error('IntraBIDS: empty reference mask ' + source, diary_file))
    return REF, M, source


def _volume_mm3(msk):
    return float((msk.numpy() > 0.5).sum() * np.prod(msk.spacing))


def _rigid_candidate(kind, fixed, moving, moving_mask, prefix):
    """'default' = translation then rigid; 'rotsearch' = ants.affine_initializer then rigid.
    ants.affine_initializer returns an AFFINE (its local search optimises scales/shears too), and antsRegistration
    keeps the initial transform in the collapsed output: the rotation search start is therefore projected onto the
    closest rotation (SVD, R = U V^T) so that the result stays a true rigid body transform."""
    if kind == 'default':
        t1 = ants.registration(fixed=fixed, moving=moving, type_of_transform='Translation', aff_metric='mattes',
                               moving_mask=moving_mask, outprefix=prefix + 'T_')
        init = t1['fwdtransforms']
    else:
        aff = ants.read_transform(ants.affine_initializer(fixed, moving, search_factor=20, radian_fraction=0.15,
                                                          use_principal_axis=False, local_search_iterations=10,
                                                          txfn=prefix + 'init.mat'))
        A = np.asarray(aff.parameters[:9], dtype=float).reshape(3, 3)
        U, _, Vt = np.linalg.svd(A)
        R = U @ Vt
        if np.linalg.det(R) < 0:
            U[:, -1] *= -1
            R = U @ Vt
        rig = ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=R,
                                         translation=np.asarray(aff.parameters[9:12], dtype=float),
                                         center=np.asarray(aff.fixed_parameters, dtype=float))
        ants.write_transform(rig, prefix + 'init_rigid.mat')
        init = [prefix + 'init_rigid.mat']
    r = ants.registration(fixed=fixed, moving=moving, initial_transform=init, moving_mask=moving_mask,
                          type_of_transform='Rigid', aff_metric='mattes', outprefix=prefix + 'R_')
    return r['fwdtransforms']


def _rigid(fixed, moving, moving_mask, prefix, diary_file):
    """two rigid candidates (translation+rigid, rotation search+rigid; seed 1, as norm2template.acpc) and keeps
    the one with the lowest Mattes MI inside the carried (dilated) reference mask. Returns the forward transforms."""
    seed0 = os.environ.get('ANTS_RANDOM_SEED')
    os.environ['ANTS_RANDOM_SEED'] = str(SEED)
    best = None
    try:
        for kind in ('default', 'rotsearch'):
            tx = _rigid_candidate(kind, fixed, moving, moving_mask, prefix + kind + '_')
            A  = np.asarray(ants.read_transform(tx[0]).parameters[:9], dtype=float).reshape(3, 3)
            sv = np.linalg.svd(A)[1]
            if np.max(np.abs(sv - 1)) > 1e-3:
                raise Exception(run_cmd.error('IntraBIDS: ' + kind + ' transform is not rigid (singular values ' +
                                              str(np.round(sv, 4)) + ')', diary_file))
            W  = ants.apply_transforms(fixed=fixed, moving=moving, transformlist=tx, interpolator='linear')
            WM = ants.apply_transforms(fixed=fixed, moving=moving_mask, transformlist=tx,
                                       interpolator='genericLabel')
            if WM.sum() == 0:
                score = np.inf
            else:
                score = ants.image_similarity(fixed, W, metric_type='MattesMutualInformation', fixed_mask=WM)
            run_cmd.msg('INFO: IntraBIDS rigid ' + kind + ': Mattes MI in carried mask = ' + str(round(score, 4)),
                        diary_file, 'OKGREEN')
            if best is None or score < best[0]:
                best = (score, kind, tx)
    finally:
        if seed0 is None:
            os.environ.pop('ANTS_RANDOM_SEED', None)
        else:
            os.environ['ANTS_RANDOM_SEED'] = seed0
    run_cmd.msg('INFO: IntraBIDS rigid kept: ' + best[1], diary_file, 'OKGREEN')
    return best[2], best[1]


def _nonlinear(fixed, moving, fixed_mask, moving_mask, prefix, type_of_transform, aff_metric_ants, diary_file):
    """affine + SyN ref -> subject, metric restricted to the subject support and the (slightly dilated) ref brain,
    same SyN settings as antsmask.create"""
    if type_of_transform == 'SyNadaptive':
        type_of_transform = 'SyNCC'
    if 'SyN' not in str(type_of_transform):
        run_cmd.msg('WARNING: IntraBIDS step 2 needs a non-linear transform, SS2 type_of_transform = ' +
                    str(type_of_transform) + ' -> SyN used', diary_file, 'WARNING')
        type_of_transform = 'SyN'
    seed0 = os.environ.get('ANTS_RANDOM_SEED')
    os.environ['ANTS_RANDOM_SEED'] = str(SEED)
    try:
        mTx = ants.registration(fixed=fixed, moving=moving, outprefix=prefix,
                                type_of_transform=type_of_transform,
                                mask=fixed_mask, moving_mask=moving_mask, mask_all_stages=True,
                                aff_metric=aff_metric_ants if aff_metric_ants else 'mattes',
                                grad_step=0.1,
                                flow_sigma=3,
                                total_sigma=0,
                                aff_sampling=32,
                                aff_random_sampling_rate=0.2,
                                syn_sampling=32,
                                aff_iterations=(1000, 500, 250, 100),
                                aff_shrink_factors=(8, 4, 2, 1),
                                aff_smoothing_sigmas=(3, 2, 1, 0),
                                reg_iterations=(1000, 500, 250, 100),
                                reg_smoothing_sigmas=(3, 2, 1, 0),
                                reg_shrink_factors=(8, 4, 2, 1),
                                verbose=False)
    finally:
        if seed0 is None:
            os.environ.pop('ANTS_RANDOM_SEED', None)
        else:
            os.environ['ANTS_RANDOM_SEED'] = seed0
    return mTx['fwdtransforms'], type_of_transform


def _clean(msk):
    """smooth (sigma = voxel size) + threshold 0.5 + largest component: removes the staircase of the label warp"""
    msk = ants.threshold_image(msk, 0.5, 1e30, 1, 0)
    sm  = ants.smooth_image(msk, sigma=list(msk.spacing))
    msk = ants.threshold_image(sm, 0.5, 1e30, 1, 0)
    return ants.iMath(msk, 'GetLargestComponent')


def run(brain_skullstrip, input_for_msk, output_for_mask, end_maskname, dir_prepro, masks_dir, ID, anat_ref_path,
        masking_img, type_of_transform, aff_metric_ants, Unetpath, sing_afni, diary_file):

    nl = 'Run anat.skullstrip.intrabidsmask.run'
    run_cmd.msg(nl, diary_file, 'HEADER')

    if anat_ref_path is None:
        raise Exception(run_cmd.error('IntraBIDS needs the reference session (anat_ref_path): this method can only '
                                      'be used for brain_skullstrip_1 / brain_skullstrip_2, not for the study template',
                                      diary_file))

    step = _step_from_maskname(end_maskname)
    nvox = _suffix_value(brain_skullstrip, step)
    ref_img, ref_final, ref_cache, masks_dir_ref = _ref_files(anat_ref_path, step, masking_img)

    if not ope(ref_img):
        raise Exception(run_cmd.error('IntraBIDS: reference image not found ' + ref_img +
                                      ' (the reference session ' + str(anat_ref_path[0]) + ' ses-' +
                                      str(anat_ref_path[1]) + ' must have run step ' +
                                      ('1' if step == 1 else '2 of loop1') + ' first)', diary_file))

    is_ref = (str(ID) == str(anat_ref_path[0])) and opn(masks_dir) == opn(masks_dir_ref)
    run_cmd.msg('INFO: IntraBIDS step ' + str(step) + ', reference ' + str(anat_ref_path[0]) + ' ses-' +
                str(anat_ref_path[1]) + (' (this session IS the reference)' if is_ref else ''), diary_file, 'OKGREEN')

    REF, REF_MSK, ref_source = _ref_mask(ref_img, ref_final, ref_cache, dir_prepro, Unetpath, sing_afni, diary_file)
    IMG = ants.image_read(input_for_msk)

    tmp_prefix = opj(dir_prepro, ID + '_intraBIDS_step' + str(step) + '_')
    transfo = 'identity (reference session)'
    try:
        if is_ref:
            msk = ants.resample_image_to_target(REF_MSK, IMG, interp_type='genericLabel')

        elif step == 1:
            # moving mask = ref brain dilated by ~15 % of its equivalent radius: brain + skull rim drive the rigid,
            # not the neck / FOV, which differ most between animals
            r_eq   = (3 * _volume_mm3(REF_MSK) / (4 * np.pi)) ** (1 / 3)
            radius = max(2, int(round(0.15 * r_eq / min(REF.spacing))))
            MOV_MSK = ants.iMath(REF_MSK, 'MD', radius)
            tx, kind = _rigid(IMG, REF, MOV_MSK, tmp_prefix, diary_file)
            msk = ants.apply_transforms(fixed=IMG, moving=REF_MSK, transformlist=tx, interpolator='genericLabel')
            transfo = 'rigid (' + kind + ')'

        else:
            FIX_MSK = ants.threshold_image(IMG, 1e-6, 1e30, 1, 0)              # SS-step1 support
            MOV_MSK = ants.iMath(REF_MSK, 'MD', 2)
            tx, tname = _nonlinear(IMG, REF, FIX_MSK, MOV_MSK, tmp_prefix, type_of_transform, aff_metric_ants,
                                   diary_file)
            msk = ants.apply_transforms(fixed=IMG, moving=REF_MSK, transformlist=tx, interpolator='genericLabel')
            transfo = tname
    finally:
        for f in glob.glob(tmp_prefix + '*'):
            os.remove(f)

    msk = _clean(msk)
    if msk.sum() == 0:
        raise Exception(run_cmd.error('IntraBIDS: empty mask after registration of ' + ref_img + ' to ' +
                                      input_for_msk, diary_file))
    ants.image_write(msk, output_for_mask, ri=False)
    # carried mask vs reference mask, before the dilation / closing (same operation on both -> comparable)
    ratio = _volume_mm3(msk) / _volume_mm3(REF_MSK)

    if step == 1:
        option = ' -fill_holes' + (' -dilate_input ' + str(nvox) if nvox > 0 else '')
    else:
        option = ' -fill_holes' + (' -dilate_input ' + str(nvox) + ' -' + str(nvox) if nvox > 0 else '')
    command = (sing_afni + '3dmask_tool -overwrite -prefix ' + output_for_mask +
               ' -input ' + output_for_mask + option)
    run_cmd.run(command, diary_file)

    msk = ants.image_read(output_for_mask)
    if step == 2:
        # the step-2 mask is applied to the N4 image (with skull): keep it inside the step-1 support
        msk = msk * ants.threshold_image(IMG, 1e-6, 1e30, 1, 0)
    msk = ants.resample_image_to_target(msk, IMG, interp_type='genericLabel')   # header identical to the input
    ants.image_write(msk, output_for_mask, ri=False)

    level = 'OKGREEN' if VOLUME_RATIO_OK[0] <= ratio <= VOLUME_RATIO_OK[1] else 'WARNING'
    run_cmd.msg(('INFO' if level == 'OKGREEN' else 'WARNING') + ': IntraBIDS mask volume / reference mask volume = ' +
                str(round(ratio, 3)) +
                ('' if level == 'OKGREEN' else ' -> check this mask (failed registration or very different brain size)'),
                diary_file, level)

    dictionary = {"Sources": [input_for_msk, ref_img, ref_source],
                  "Description": 'Brain mask (IntraBIDS: reference session ' + str(anat_ref_path[0]) + ' ses-' +
                                 str(anat_ref_path[1]) + ', ' + transfo + ', option' + option + ').', }
    with open(output_for_mask[:-7] + '.json', "w") as outfile:
        outfile.write(json.dumps(dictionary, indent=2))

    return output_for_mask
