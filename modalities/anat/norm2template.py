#import
import os
import json
import numpy as np
import ants

opj = os.path.join
ope = os.path.exists
opb = os.path.basename
opd = os.path.dirname
opi = os.path.isfile

from Tools import run_cmd

def norm(targetname,target_anatfile,masktarget,target_vol,
         sourcename,source_anatfile,masksource,
         target_transfo,type_of_transform,transfonameT,transfonameS,
         affmetricTrans,affmetric,interpol,
         diary_name,sing_wb,suffix,for_surf):

    nl = 'Normalization to ' + sourcename
    run_cmd.msg(nl, diary_name,'OKGREEN')

    if ope(target_transfo) == False:
        os.makedirs(target_transfo)

    TARGET = ants.image_read(target_anatfile)
    SOURCE = ants.image_read(source_anatfile)
    if masktarget== '':
        MASKTARGET = None
    else:
        MASKTARGET = ants.image_read(masktarget)
    if masksource == '':
        MASKSOURCE = None
    else:
        MASKSOURCE = ants.image_read(masksource)

    # always start with translation (very helpful if the two images are far from each other)
    mtx1 = ants.registration(fixed=SOURCE, moving=TARGET, type_of_transform='Translation',
                             aff_metric=affmetricTrans,
                             mask=MASKSOURCE,moving_mask=MASKTARGET,
                             outprefix=opj(target_transfo, transfonameT + '_'))

    translat_img = ants.apply_transforms(fixed=SOURCE, moving=TARGET,transformlist=mtx1['fwdtransforms'],
                                         interpolator=interpol)
    ants.image_write(translat_img, opj(target_transfo, transfonameT + '.nii.gz'), ri=False)

    dictionary = {"Sources": [target_anatfile,
                              source_anatfile],
                  "Description": 'Co-registration (translation,ANTspy).', }
    json_object = json.dumps(dictionary, indent=2)
    with open(opj(target_transfo, transfonameT + '.json'), "w") as outfile:
        outfile.write(json_object)


    if type_of_transform == 'SyNadaptive':
        # SyNCC, refined with a compliant masked SyN only when the overlap checks fail (see registration_adaptive.py)
        from modalities.anat import registration_adaptive
        mTx2 = registration_adaptive.register(SOURCE, TARGET, mtx1['fwdtransforms'],
                                              opj(target_transfo, transfonameS + '_'),
                                              fixed_mask=MASKSOURCE, moving_mask=MASKTARGET,
                                              log=lambda m: run_cmd.msg(m, diary_name, 'OKGREEN'))

    elif type_of_transform == 'SyNCC':
        mTx2 = ants.registration(fixed=SOURCE, moving=TARGET,
                                 type_of_transform=type_of_transform,
                                 initial_transform=mtx1['fwdtransforms'],
                                 mask=MASKSOURCE,moving_mask=MASKTARGET,
                                 outprefix=opj(target_transfo, transfonameS +'_'))

    elif type_of_transform == 'Rigid' or type_of_transform == 'Affine':
        mTx2 = ants.registration(fixed=SOURCE, moving=TARGET,initial_transform=mtx1['fwdtransforms'],
                                 mask=MASKSOURCE,moving_mask=MASKTARGET,
                                 type_of_transform=type_of_transform, aff_metric=affmetric,
                                 outprefix=opj(target_transfo, transfonameS +'_'))


    else:
        mTx2 = ants.registration(fixed=SOURCE, moving=TARGET,
                                 type_of_transform=type_of_transform,
                                 aff_metric=affmetric,
                                 initial_transform=mtx1['fwdtransforms'],
                                 mask=MASKSOURCE,moving_mask=MASKTARGET,
                                 outprefix=opj(target_transfo, transfonameS +'_'),
                                 grad_step=0.1,flow_sigma=3,total_sigma=0,aff_sampling=32,aff_random_sampling_rate=0.2,
                                 syn_sampling=32,
                                 aff_iterations=(1000, 500, 250, 100),aff_shrink_factors=(8, 4, 2, 1),
                                 aff_smoothing_sigmas=(3, 2, 1, 0),
                                 reg_iterations=(1000, 500, 250, 100),reg_smoothing_sigmas=(3, 2, 1, 0),
                                 reg_shrink_factors=(8, 4, 2, 1),
                                 verbose=False)

    Norm = ants.apply_transforms(fixed=SOURCE, moving=TARGET, transformlist=mTx2['fwdtransforms'],
                                 interpolator=interpol)
    ants.image_write(Norm, opj(target_vol, targetname + '_space-' + sourcename + suffix + '.nii.gz'), ri=False)

    dictionary = {"Sources": [target_anatfile,
                              source_anatfile],
                  "Description": 'Coregistration to the ' + sourcename + ' template.', }
    json_object = json.dumps(dictionary, indent=2)
    with open(opj(target_vol, targetname + '_space-' + sourcename + suffix + '.json'), "w") as outfile:
        outfile.write(json_object)
    
    # for surface transformation
    if for_surf == 1:
        Affine = ants.read_transform(mTx2['fwdtransforms'][1])
        PTX = Affine.apply_to_point((0, 0, 0))
        test = [None] * 4, [None] * 4, [None] * 4, [None] * 4
    
        test[0][:-1] = Affine.parameters[0:3]
        test[0][2] = test[0][2] * -1
        test[0][3] = PTX[0] * -1
    
        test[1][:-1] = Affine.parameters[3:6]
        test[1][2] = test[1][2] * -1
        test[1][3] = PTX[1] * -1
    
        test[2][:-1] = Affine.parameters[6:9]
        test[2][0] = test[2][0] * -1
        test[2][1] = test[2][1] * -1
        test[2][3] = PTX[2]
    
        test[3][:] = 0, 0, 0, 1
    
        np.savetxt(opj(target_transfo, targetname + '_to_' + sourcename + '_for_surface.mat'), test, fmt='%10.8f', delimiter=' ')
    
        cmd = (sing_wb + 'wb_command -convert-affine -from-world ' + opj(target_transfo, targetname + '_to_' + sourcename + '_for_surface.mat') +
               ' -inverse -to-world ' + opj(target_transfo, 'affine_' + sourcename + '.nii.gz'))
        run_cmd.run(cmd,diary_name)
    
        cmd = (sing_wb + 'wb_command -convert-warpfield -from-itk ' + opj(target_transfo, transfonameS + '_1InverseWarp.nii.gz') +
               ' -to-world ' + opj(target_transfo, 'standard_' + sourcename + '.nii.gz'))
        run_cmd.run(cmd,diary_name)

    return mTx2


# acpc rigid alignment (loop1). antsRegistration with MI samples 20 % of the voxels at random (no fixed seed in
# ANTsPy): on some sessions a run lands in a wrong local minimum that pushes the brain out of the template grid
# (Rat sub-301909: one third of the brain kept), while a re-run works. The default run is kept when it passes the
# check below; otherwise other starting points / seeds are tried and the best one is kept.
ACPC_MIN_KEPT = 0.90          # fraction of the brain (in mm3) that must stay inside the template grid
ACPC_SEEDS = (1, 2, 3)


def _brain_kept_and_dice(fixed, moving, tx):
    """fraction of the moving brain (voxels > 0, in mm3) kept inside the fixed grid after tx, and its Dice with the
    fixed brain (voxels > 0)"""
    mb = ants.threshold_image(moving, 1e-6, 1e30)
    w = ants.apply_transforms(fixed=fixed, moving=mb, transformlist=tx, interpolator='nearestNeighbor').numpy() > 0.5
    fb = fixed.numpy() > 0
    kept = w.sum() * np.prod(fixed.spacing) / max(float((mb.numpy() > 0.5).sum() * np.prod(moving.spacing)), 1e-9)
    dice = 2 * (w & fb).sum() / max(float(w.sum() + fb.sum()), 1e-9)
    return float(kept), float(dice)


def _acpc_candidate(kind, seed, fixed, moving, moving_mask, tmp_prefix, type_of_transform, affmetricT, affmetric):
    """kind 'default' = translation then rigid (the historical EDNiX alignment);
    'rotsearch' = ants.affine_initializer (search over rotations from the image centres) then rigid"""
    os.environ['ANTS_RANDOM_SEED'] = str(seed)
    if kind == 'default':
        t1 = ants.registration(fixed=fixed, moving=moving, type_of_transform='Translation', aff_metric=affmetricT,
                               moving_mask=moving_mask, outprefix=tmp_prefix + 'T_')
        init = t1['fwdtransforms']
    else:
        # ants.affine_initializer returns an AFFINE (its local search also changes scales / shears) and
        # antsRegistration keeps the initial transform in its collapsed output: projected on the closest rotation
        ants.affine_initializer(fixed, moving, search_factor=20, radian_fraction=0.15,
                                use_principal_axis=False, local_search_iterations=10,
                                txfn=tmp_prefix + 'init.mat')
        init = [_rigid_from_affine(tmp_prefix + 'init.mat', tmp_prefix + 'init_rigid.mat')]
    r = ants.registration(fixed=fixed, moving=moving, initial_transform=init, moving_mask=moving_mask,
                          type_of_transform=type_of_transform, aff_metric=affmetric, outprefix=tmp_prefix + 'R_')
    return r['fwdtransforms']


def _is_rigid(txfile, tol=1e-3):
    """True for a rigid body transform (Euler / rigid types, or an affine matrix with singular values 1 +- tol and
    a positive determinant)"""
    t = ants.read_transform(txfile)
    if any(k in t.transform_type for k in ('Euler', 'Rigid', 'Versor', 'Translation')):
        return True
    A = np.asarray(t.parameters[:9], dtype=float).reshape(3, 3)
    return bool(np.max(np.abs(np.linalg.svd(A)[1] - 1)) <= tol and np.linalg.det(A) > 0)


def acpc(targetname, target_anatfile, masktarget, target_vol, source_anatfile, target_transfo,
         type_of_transform, affmetricTrans, affmetric, interpol, diary_name, suffix):
    """rigid alignment of the skull-stripped anat to the template (step acpc of loop1), with a check that the brain
    stays in the template grid. Writes, as norm(): <target_transfo>/acpc_0GenericAffine.mat and
    <target_vol>/<targetname>_space-acpc<suffix>.nii.gz"""
    import glob, shutil
    os.makedirs(target_transfo, exist_ok=True)
    fixed = ants.image_read(source_anatfile)
    moving = ants.image_read(target_anatfile)
    mmask = ants.image_read(masktarget) if masktarget else None
    seed0 = os.environ.get('ANTS_RANDOM_SEED')
    tried = []
    try:
        plan = [('default', ACPC_SEEDS[0])] + \
               [('rotsearch', ACPC_SEEDS[0])] + [(k, s) for s in ACPC_SEEDS[1:] for k in ('default', 'rotsearch')]
        for n, (kind, seed) in enumerate(plan):
            prefix = opj(target_transfo, 'acpc_try' + str(n) + '_')
            tx = _acpc_candidate(kind, seed, fixed, moving, mmask, prefix, type_of_transform, affmetricTrans, affmetric)
            if kind == 'rotsearch' and not _is_rigid(tx[0]):
                # the default candidate is never checked here, so that a session where it passes gives exactly
                # the same result as before this check
                run_cmd.msg('WARNING: acpc ' + kind + ' seed ' + str(seed) + ': transform not rigid, rejected',
                            diary_name, 'WARNING')
                continue
            kept, dice = _brain_kept_and_dice(fixed, moving, tx)
            tried.append(dict(kind=kind, seed=seed, kept=kept, dice=dice, tx=tx[0]))
            run_cmd.msg('INFO: acpc ' + kind + ' seed ' + str(seed) + ': brain kept in the template grid ' +
                        str(round(100 * kept, 1)) + ' %, Dice with the template ' + str(round(dice, 3)),
                        diary_name, 'OKGREEN')
            if n == 0 and kept >= ACPC_MIN_KEPT:
                break
            if n == 1:
                best = max(tried, key=lambda t: t['dice'])
                if best['kept'] >= ACPC_MIN_KEPT:
                    break
        best = tried[0] if len(tried) == 1 else max(tried, key=lambda t: t['dice'])
        if len(tried) > 1:
            run_cmd.msg('WARNING: acpc of ' + targetname + ': the default alignment kept only ' +
                        str(round(100 * tried[0]['kept'], 1)) + ' % of the brain in the template grid; kept ' +
                        best['kind'] + ' seed ' + str(best['seed']) + ' (' + str(round(100 * best['kept'], 1)) +
                        ' %, Dice ' + str(round(best['dice'], 3)) + ')', diary_name, 'WARNING')
        if best['kept'] < ACPC_MIN_KEPT:
            run_cmd.msg('WARNING: acpc of ' + targetname + ': no alignment keeps ' + str(int(100 * ACPC_MIN_KEPT)) +
                        ' % of the brain in the template grid: check the skull stripping or put a manual ' +
                        targetname + '_acpc_tmp.nii.gz in preprocessing', diary_name, 'WARNING')
        out_mat = opj(target_transfo, 'acpc_0GenericAffine.mat')
        shutil.copyfile(best['tx'], out_mat)
    finally:
        if seed0 is None:
            os.environ.pop('ANTS_RANDOM_SEED', None)
        else:
            os.environ['ANTS_RANDOM_SEED'] = seed0
        for f in glob.glob(opj(target_transfo, 'acpc_try*')):
            os.remove(f)

    Norm = ants.apply_transforms(fixed=fixed, moving=moving, transformlist=[out_mat], interpolator=interpol)
    out_img = opj(target_vol, targetname + '_space-acpc' + suffix + '.nii.gz')
    ants.image_write(Norm, out_img, ri=False)
    with open(out_img.replace('.nii.gz', '.json'), 'w') as f:
        json.dump({"Sources": [target_anatfile, source_anatfile],
                   "Description": 'Rigid alignment to the template (acpc), ' + best['kind'] + ' seed ' + str(best['seed']) +
                                  ', brain kept in grid ' + str(round(100 * best['kept'], 1)) + ' %.'}, f, indent=2)
    return [out_mat]


# Align_img_to_template='IntraBIDS'. Two parts:
# - the ROOT (BIDS reference session) is aligned on the template with a SIMILARITY (rigid + isotropic scale), of which
#   only the rotation is kept (centre of the brain unchanged), and written on a copy of the template grid enlarged to
#   the brain (BASE_SS_anat_res_IntraBIDS.nii.gz). With a rigid transform only, a brain larger than the template
#   (baboon on the macaque template: 73 % of the brain kept in the grid, Dice 0.67 for every seed) is tilted to
#   maximise the overlap: the acpc of the whole BIDS inherited that tilt.
# - every other session is registered on the BIDS reference session EXACTLY as the IntraBIDS skull strip (step 1)
#   does (same reference, images, mask, candidates and criterion: intrabidsmask._ref_files/_ref_mask/_rigid), then
#   composed with the acpc matrix of the reference: acpc -> reference raw -> session raw. acpc_0GenericAffine.mat keeps its meaning
#   (one rigid raw -> acpc, template frame) for every later step. acpc() (option 'Ants') is left untouched.
ACPC_GRID_MARGIN = 0.10       # enlarged grid: margin around the brain, fraction of its extent


def _rigid_from_affine(txfile, out):
    """closest rotation (SVD, R = U V^T) of an affine transform file, same translation / centre. ants.affine_initializer
    returns an affine (its local search also changes scales / shears) that antsRegistration would keep in its output."""
    aff = ants.read_transform(txfile)
    A = np.asarray(aff.parameters[:9], dtype=float).reshape(3, 3)
    U, _, Vt = np.linalg.svd(A)
    if np.linalg.det(U @ Vt) < 0:
        U[:, -1] *= -1
    rig = ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=U @ Vt,
                                     translation=np.asarray(aff.parameters[9:12], dtype=float),
                                     center=np.asarray(aff.fixed_parameters, dtype=float))
    ants.write_transform(rig, out)
    return out


def _affine_4x4(txfile):
    """4x4 matrix of an ANTs affine-like transform file (point mapping fixed -> moving: y = A (x - c) + c + t)"""
    t = ants.read_transform(txfile)
    p = np.asarray(t.parameters, dtype=float)
    c = np.asarray(t.fixed_parameters, dtype=float)[:3]
    if 'Euler' in t.transform_type:                       # angles x, y, z + translation
        ax, ay, az = p[:3]
        Rx = np.array([[1, 0, 0], [0, np.cos(ax), -np.sin(ax)], [0, np.sin(ax), np.cos(ax)]])
        Ry = np.array([[np.cos(ay), 0, np.sin(ay)], [0, 1, 0], [-np.sin(ay), 0, np.cos(ay)]])
        Rz = np.array([[np.cos(az), -np.sin(az), 0], [np.sin(az), np.cos(az), 0], [0, 0, 1]])
        A, tr = Rz @ Ry @ Rx, p[3:6]
    else:
        A, tr = p[:9].reshape(3, 3), p[9:12]
    M = np.eye(4)
    M[:3, :3] = A
    M[:3, 3] = tr + c - A @ c
    return M


def _write_affine(M, out):
    ants.write_transform(ants.create_ants_transform(transform_type='AffineTransform', dimension=3, matrix=M[:3, :3],
                                                    translation=M[:3, 3], center=(0.0, 0.0, 0.0)), out)
    return out


def _phys(img, idx):
    """physical coordinates of voxel indices idx (n x 3)"""
    D = np.asarray(img.direction).reshape(3, 3)
    return np.asarray(img.origin) + (idx * np.asarray(img.spacing)) @ D.T


def _enlarged_grid(grid, brain, M_acpc2raw, out):
    """copy of grid (same spacing / direction / frame) enlarged so that the brain mapped in acpc (inverse of
    M_acpc2raw) fits with a margin; the template values are kept, zeros elsewhere"""
    D = np.asarray(grid.direction).reshape(3, 3)
    sp = np.asarray(grid.spacing)
    idx = np.argwhere(brain.numpy() > 0)
    pts = _phys(brain, idx)
    pa = (np.linalg.inv(M_acpc2raw) @ np.c_[pts, np.ones(len(pts))].T).T[:, :3]
    gi = (np.linalg.inv(D) @ (pa - np.asarray(grid.origin)).T).T / sp      # indices in the grid
    lo, hi = gi.min(0), gi.max(0)
    m = ACPC_GRID_MARGIN * (hi - lo)
    lo = np.minimum(np.floor(lo - m), 0).astype(int)
    hi = np.maximum(np.ceil(hi + m), np.asarray(grid.shape) - 1).astype(int)
    shape = tuple(int(v) for v in hi - lo + 1)
    origin = tuple(float(v) for v in np.asarray(grid.origin) + D @ (lo * sp))
    big = ants.make_image(shape, 0.0, spacing=tuple(grid.spacing), origin=origin, direction=D)
    big = ants.resample_image_to_target(grid, big, interp_type='linear')
    ants.image_write(big, out)
    return big


def acpc_root_similarity(targetname, target_anatfile, masktarget, target_vol, grid_file, big_grid_file,
                         target_transfo, affmetricTrans, affmetric, interpol, diary_name, suffix):
    """acpc of the BIDS reference session (IntraBIDS): similarity on the template (default and rotation-search
    starts, best Dice), rotation kept about the brain centre, output on an enlarged template grid (big_grid_file,
    written here, then used by every IntraBIDS session). Writes acpc_0GenericAffine.mat and
    <targetname>_space-acpc<suffix>.nii.gz"""
    import glob
    os.makedirs(target_transfo, exist_ok=True)
    fixed = ants.image_read(grid_file)
    moving = ants.image_read(target_anatfile)
    mmask = ants.image_read(masktarget) if masktarget else None
    seed0 = os.environ.get('ANTS_RANDOM_SEED')
    tried = []
    try:
        for n, kind in enumerate(('default', 'rotsearch')):
            prefix = opj(target_transfo, 'acpc_try' + str(n) + '_')
            os.environ['ANTS_RANDOM_SEED'] = str(ACPC_SEEDS[0])
            if kind == 'default':
                init = ants.registration(fixed=fixed, moving=moving, type_of_transform='Translation',
                                         aff_metric=affmetricTrans, moving_mask=mmask,
                                         outprefix=prefix + 'T_')['fwdtransforms']
            else:
                ants.affine_initializer(fixed, moving, search_factor=20, radian_fraction=0.15,
                                        use_principal_axis=False, local_search_iterations=10, txfn=prefix + 'init.mat')
                init = [_rigid_from_affine(prefix + 'init.mat', prefix + 'init_rigid.mat')]
            tx = ants.registration(fixed=fixed, moving=moving, initial_transform=init, moving_mask=mmask,
                                   type_of_transform='Similarity', aff_metric=affmetric,
                                   outprefix=prefix + 'S_')['fwdtransforms']
            _, dice = _brain_kept_and_dice(fixed, moving, tx)
            Ms = _affine_4x4(tx[0])
            tried.append(dict(kind=kind, dice=dice, M=Ms))
            run_cmd.msg('INFO: acpc IntraBIDS root ' + kind + ': similarity Dice with the template ' +
                        str(round(dice, 3)) + ', scale ' + str(round(float(np.mean(np.linalg.svd(Ms[:3, :3])[1])), 3)),
                        diary_name, 'OKGREEN')
    finally:
        if seed0 is None:
            os.environ.pop('ANTS_RANDOM_SEED', None)
        else:
            os.environ['ANTS_RANDOM_SEED'] = seed0
        for f in glob.glob(opj(target_transfo, 'acpc_try*')):
            os.remove(f)
    best = max(tried, key=lambda t: t['dice'])
    Ms = best['M']
    U, sv, Vt = np.linalg.svd(Ms[:3, :3])
    R = U @ Vt
    # rigid with the rotation of the similarity, the template brain centre mapped to the same subject point
    fb = np.argwhere(fixed.numpy() > 0)
    g = _phys(fixed, fb).mean(0)
    Mr = np.eye(4)
    Mr[:3, :3] = R
    Mr[:3, 3] = (Ms @ np.r_[g, 1])[:3] - R @ g
    out_mat = _write_affine(Mr, opj(target_transfo, 'acpc_0GenericAffine.mat'))
    big = _enlarged_grid(fixed, ants.threshold_image(moving, 1e-6, 1e30), Mr, big_grid_file)
    kept, _ = _brain_kept_and_dice(big, moving, [out_mat])
    run_cmd.msg('INFO: acpc IntraBIDS root kept ' + best['kind'] + ' (scale ' + str(round(float(np.mean(sv)), 3)) +
                ' removed), brain kept in the enlarged grid ' + str(round(100 * kept, 1)) + ' %, grid ' +
                str(fixed.shape) + ' -> ' + str(big.shape), diary_name,
                'OKGREEN' if kept >= ACPC_MIN_KEPT else 'WARNING')
    Norm = ants.apply_transforms(fixed=big, moving=moving, transformlist=[out_mat], interpolator=interpol)
    out_img = opj(target_vol, targetname + '_space-acpc' + suffix + '.nii.gz')
    ants.image_write(Norm, out_img, ri=False)
    with open(out_img.replace('.nii.gz', '.json'), 'w') as f:
        json.dump({"Sources": [target_anatfile, grid_file],
                   "Description": 'acpc of the IntraBIDS reference session: similarity on the template (' +
                                  best['kind'] + ', Dice ' + str(round(best['dice'], 3)) + ', scale ' +
                                  str(round(float(np.mean(sv)), 3)) + ' removed: rotation kept about the brain '
                                  'centre), on the enlarged template grid ' + big_grid_file + '.'}, f, indent=2)
    return [out_mat]


def acpc_intrabids(targetname, target_brainfile, target_headfile, target_vol, anat_ref_path, masking_img,
                   ref_acpc_mat, grid_file, target_transfo, Unetpath, sing_afni, interpol, diary_name, suffix):
    """acpc of a session with EXACTLY the registration of the IntraBIDS skull strip, step 1 (intrabidsmask): same
    reference session (anat_ref_path = BIDS reference), same images (raw Bias masking_img with skull, session = fixed,
    reference = moving), same reference mask (manual final mask, else the cached U-Net mask) dilated the same way,
    same candidates, seed and criterion (_rigid). The transform session raw -> reference raw is then composed with
    the reference acpc matrix: acpc -> reference raw -> session raw. The skull-stripped type_norm (target_brainfile)
    is resampled on grid_file. Writes acpc_0GenericAffine.mat and <targetname>_space-acpc<suffix>.nii.gz"""
    import glob
    from modalities.anat.skullstrip import intrabidsmask as IB
    os.makedirs(target_transfo, exist_ok=True)
    ref_img, ref_final, ref_cache, _ = IB._ref_files(anat_ref_path, 1, masking_img)
    REF, REF_MSK, ref_source = IB._ref_mask(ref_img, ref_final, ref_cache, target_vol, Unetpath, sing_afni,
                                            diary_name)
    IMG = ants.image_read(target_headfile)
    r_eq = (3 * IB._volume_mm3(REF_MSK) / (4 * np.pi)) ** (1 / 3)
    MOV_MSK = ants.iMath(REF_MSK, 'MD', max(2, int(round(0.15 * r_eq / min(REF.spacing)))))
    prefix = opj(target_transfo, 'acpc_intra_')
    try:
        tx, kind = IB._rigid(IMG, REF, MOV_MSK, prefix, diary_name)
        M_s2r = _affine_4x4(tx[0])                               # session raw -> reference raw
    finally:
        for f in glob.glob(prefix + '*'):
            os.remove(f)
    Mt = np.linalg.inv(M_s2r) @ _affine_4x4(ref_acpc_mat)       # acpc -> reference raw -> session raw
    out_mat = _write_affine(Mt, opj(target_transfo, 'acpc_0GenericAffine.mat'))
    grid = ants.image_read(grid_file)
    brain = ants.image_read(target_brainfile)
    kept, _ = _brain_kept_and_dice(grid, brain, [out_mat])
    ok = kept >= ACPC_MIN_KEPT
    run_cmd.msg(('INFO' if ok else 'WARNING') + ': acpc IntraBIDS ' + kind + ' (same registration as the IntraBIDS '
                'skull strip, reference ' + str(anat_ref_path[0]) + ' ses-' + str(anat_ref_path[1]) + ', mask ' +
                ref_source + ') composed with the reference acpc; brain kept in the grid ' +
                str(round(100 * kept, 1)) + ' %', diary_name, 'OKGREEN' if ok else 'WARNING')
    Norm = ants.apply_transforms(fixed=grid, moving=brain, transformlist=[out_mat], interpolator=interpol)
    out_img = opj(target_vol, targetname + '_space-acpc' + suffix + '.nii.gz')
    ants.image_write(Norm, out_img, ri=False)
    with open(out_img.replace('.nii.gz', '.json'), 'w') as f:
        json.dump({"Sources": [target_brainfile, target_headfile, ref_img, ref_source, ref_acpc_mat, grid_file],
                   "Description": 'acpc: registration of the IntraBIDS skull strip (step 1, ' + kind + ') on the '
                                  'reference session ' + str(anat_ref_path[0]) + ' ses-' + str(anat_ref_path[1]) +
                                  ', composed with its acpc matrix, resampled on ' + grid_file + '.'}, f, indent=2)
    return [out_mat]


def myelin(targetname,sourcename,ref_template,labels_dir,atlas_label,transfolist,w2inv_inv,interpol,diary_name):

    nl = 'Normalization to the ' + sourcename + ' template'
    run_cmd.msg(nl, diary_name,'OKGREEN')

    myelin = ants.image_read(opj(labels_dir, targetname + '_space-acpc_desc-template_T1wDividedByT2w.nii.gz'))
    SOURCE    = ants.image_read(ref_template)

    Norm = ants.apply_transforms(fixed=SOURCE, moving=myelin,
                                 transformlist=transfolist,
                                 interpolator=interpol,whichtoinvert=w2inv_inv)
    ants.image_write(Norm, opj(atlas_label, targetname + '_space-' + sourcename + '_T1wDividedByT2w.nii.gz'), ri=False)


def apply(template_name,template_file,destination,targetname,file,transfolist,w2inv_inv,descript,path_code,labelname, Timage,
          interpol,diary_name,sing_wb):

    nl = 'Normalization to the ' + template_name + ' template'
    run_cmd.msg(nl, diary_name,'OKGREEN')
    N = opb(file).split('.')[0].split('_')
    type = N[-1]

    if type == 'dseg':
        interp = 'genericLabel'
        name = targetname + '_space-' + template_name + '_seg-' + descript + '_dseg.nii.gz'
    elif type == 'mask':
        interp = 'genericLabel'
        name = targetname + '_space-' + template_name + descript + '_mask.nii.gz'
    elif 'T1' in type:
        interp = interpol
        type = Timage
        name = targetname + '_space-' + template_name + '_desc-' + descript + '_' + type + '.nii.gz'
    elif 'T2' in type:
        type = Timage
        interp = interpol
        name = targetname + '_space-' + template_name + '_desc-' + descript + '_' + type + '.nii.gz'
    elif type == 'bold':
        interp = interpol
    elif type == 'pet':
        interp = 'linear'
        name = targetname + '_space-' + template_name + '_desc-' + descript + '_T1w.nii.gz'
    print('file = '  + file)
    print('type = ' + type)
    print('interp = ' + interp)
    print('ope = ' + str(ope(file)))
    header = ants.image_header_info(file)
    if len(header['dimensions']) > 3:
        dim4 = 3
    else:
        dim4 = 0

    IMG    = ants.image_read(file)
    SOURCE = ants.image_read(template_file)

    A = ants.apply_transforms(fixed=SOURCE, moving=IMG,
                              transformlist=transfolist,
                              interpolator=interp,imagetype=dim4,whichtoinvert=w2inv_inv)
    print(A)
    os.makedirs(destination, exist_ok=True)
    ants.image_write(A, opj(destination, name), ri=False)

    if type == 'dseg':
        cmd = (sing_wb + 'wb_command -volume-label-import' + ' ' + opj(destination, name) +
        ' ' + opj(path_code,labelname + '_label.txt') + ' ' + opj(destination, name) + ' -drop-unused-labels')
        run_cmd.run(cmd,diary_name)
    dictionary = {"Sources": [file,
                              template_file],
          "Description": 'normalization to the ' + template_name + ' template.', }
    json_object = json.dumps(dictionary, indent=2)
    with open(opj(destination, name).replace('.nii.gz','.json'), "w") as outfile:
        outfile.write(json_object)

    return opj(destination, name)

