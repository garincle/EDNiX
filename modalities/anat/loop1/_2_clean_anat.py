import os
import ants
import json
import nibabel as nib
import modalities
opj = os.path.join
opb = os.path.basename
opi = os.path.isfile
opd = os.path.dirname
ope = os.path.exists

from Tools import QC_plot
from Tools import getpath
from Tools import check_nii
from Tools import run_cmd, get_orientation

from modalities.anat.loop1 import acpcalign
from modalities.anat import norm2template


def _template_res_stale(res_file, template, zooms):
    """(rebuild?, recorded source) for the cached template resampled at the reference resolution: rebuilt when it
    is missing, when it was made from another template (source recorded in its .json; none recorded = rebuild once),
    when the template is newer, or when the resolution differs"""
    try:
        with open(res_file.replace('.nii.gz', '.json')) as f:
            src = json.load(f).get('Sources', '')
    except (OSError, ValueError):
        src = ''
    if not os.path.exists(res_file):
        return True, src
    stale = (src != template or os.path.getmtime(template) > os.path.getmtime(res_file) or
             not all(round(abs(a - b), 10) == 0 for a, b in zip(zooms, nib.load(res_file).header.get_zooms()[:3])))
    return stale, src


def clean_anat(Align_img_to_template, bids_dir, listTimage, list_transfo, ID, Session,
               type_norm, data_path,masking_img, brain_skullstrip_1, BASE_SS_coregistr,
               BASE_SS_mask, BASE_SS, IgotbothT1T2, check_visualy_each_img, check_visualy_final_mask,overwrite, anat_ref_path,
               sing_afni,sing_fsl,sing_fs, sing_itk, sing_wb,sing_synstrip,Unetpath, Skip_step, diary_file,preftool,
               acpc_subject_ref=None):

    _,  dir_transfo,_, dir_prepro, _, volumes_dir, _, masks_dir = getpath.anat(data_path,
                                                                     '', '', False, False, 'native')

    _,  dir_transfo_ref,_, dir_prepro_ref, _, volumes_dir_ref, _, masks_dir_ref = getpath.anat(anat_ref_path[2],
                                                                     '', '', False, False, 'native')

    nl = 'Run anat._2_clean_anat.clean_anat'
    run_cmd.msg(nl, diary_file,'HEADER')

    anat_input0 = opj(dir_prepro, ID + '_space-raw_desc-reorient_')
    anat_input1 = opj(dir_prepro, ID + '_space-raw_desc-Bias_')

    anat_input2 = opj(dir_prepro,  ID + '_brain4AlignCenter_')
    anat_input4 = opj(dir_prepro,  ID + '_space-acpc_desc-64_')

    anat_input6 = opj(dir_prepro,  ID + '_space-acpc_desc-cropped_')
    anat_input7 = opj(volumes_dir, ID + '_space-acpc_desc-template_')
    anat_input8 = opj(volumes_dir, ID + '_space-acpc_desc-SS-step1_')

    end_maskname = '_'.join([ID, 'final', 'mask.nii.gz'])
    output4mask  = opj(masks_dir, ID + '_desc-step1_mask.nii.gz')
    msk_img      = opj(masks_dir, ID + '_space-acpc_desc-step1_mask.nii.gz')


    BASE_SS_anat_res = opj(bids_dir, 'BASE_SS_anat_res.nii.gz')
    # Load the image directly
    img = nib.load(opj(dir_prepro_ref, anat_ref_path[0] + '_space-raw_desc-reorient_' + type_norm + '.nii.gz'))
    # Get voxel sizes
    delta_x, delta_y, delta_z = [str(round(abs(x), 10)) for x in img.header.get_zooms()[:3]]
    # Usage
    orient_meanimg = get_orientation.get_orientation_nibabel(opj(dir_prepro_ref, anat_ref_path[0] + '_space-raw_desc-reorient_' + type_norm + '.nii.gz'))

    # BASE_SS_anat_res is shared by the whole BIDS: rebuilt when the resolution changes AND when the template changes
    # (species / reference changed in the launcher). It used to be reused on the resolution alone, so a BIDS first run
    # with another species kept the old template (Babouin_Adrien: macaque template while species='Baboon').
    # The source is recorded in BASE_SS_anat_res.json; a cache without it is rebuilt once (same command, same output).
    sidecar = BASE_SS_anat_res.replace('.nii.gz', '.json')
    needs_resample, cached_source = _template_res_stale(BASE_SS_anat_res, BASE_SS, img.header.get_zooms()[:3])
    if needs_resample:
        if os.path.exists(BASE_SS_anat_res) and cached_source != BASE_SS:
            run_cmd.msg('WARNING: ' + BASE_SS_anat_res + ' was made from ' + (cached_source or 'an unrecorded template') +
                        ', the template is now ' + BASE_SS + ': rebuilt', diary_file, 'WARNING')
        command = (sing_afni + '3dresample -overwrite' +
                   ' -orient ' + orient_meanimg +
                   ' -prefix ' + BASE_SS_anat_res +
                   ' -dxyz ' + delta_x + ' ' + delta_y + ' ' + delta_z +
                   ' -rmode Cu -input ' + BASE_SS)
        run_cmd.run(command, diary_file)
        with open(sidecar, 'w') as f:
            json.dump({'Sources': BASE_SS, 'Description': 'Template resampled to the resolution / orientation of the '
                                                          'reference session (3dresample, AFNI).'}, f, indent=2)
    else:
        run_cmd.msg("OK, same template and resolution — BASE_SS_anat_res reuse.", diary_file, 'OKGREEN')

    refnb1 = 0
    for i, j in enumerate(list_transfo):
        if list_transfo[i]["name"] == 'SS1':
            refnb1 = i

    modalities.anat.skullstrip.Skullstrip_method.Skullstrip_method(brain_skullstrip_1, end_maskname,
                                                                   anat_input1 + masking_img + '.nii.gz',
                                                                   output4mask, masking_img, dir_prepro, masks_dir,
                                                                   BASE_SS_coregistr, BASE_SS_mask, list_transfo[refnb1]["type_of_transform"], ID, list_transfo[refnb1]["affmetric"],
                                                                   check_visualy_final_mask, sing_afni, sing_fsl, sing_fs, sing_itk, sing_synstrip, Unetpath, diary_file, preftool,
                                                                   anat_ref_path=anat_ref_path)

    nl = 'Run anat._2_clean_anat.clean_anat (section after skulls stripping)'
    run_cmd.msg(nl, diary_file,'HEADER')
    
    #### Apply masking to other anat imagesother

    command = (sing_afni + '3dcalc -overwrite -a ' + anat_input1 + type_norm + '.nii.gz' + ' -b ' + output4mask +
               ' -expr "a*b" -prefix ' + anat_input2 + type_norm + '.nii.gz')
    run_cmd.do(command, diary_file)

    dictionary = {"Sources": [anat_input1 + type_norm + '.nii.gz',
                              output4mask],
                  "Description": 'Skull stripping.', }
    json_object = json.dumps(dictionary, indent=2)
    with open(anat_input2 + type_norm + '.json', "w") as outfile:
        outfile.write(json_object)


    #  QC
    QC_plot.mosaic(anat_input1 + type_norm + '.nii.gz',
                   anat_input2 + type_norm + '.nii.gz',
                   opj(bids_dir, 'QC','skullstrip_step1', '_'.join([ID, str(Session), type_norm, 'skullstriped.png'])))


    ####################################################################################
    ########################## transfo rigid to atlas template (BASE_SS)   #############
    ####################################################################################
    refnb2 = 0
    for i, j in enumerate(list_transfo):
        if list_transfo[i]["name"] == 'align':
            refnb2 = i

    if Align_img_to_template == 'No':
        acpcalign.afni_empty(dir_transfo, diary_file)
        cmd = (sing_afni + '3dcalc -overwrite -a ' + anat_input2 + type_norm + '.nii.gz'
               + ' -prefix ' + anat_input4 + type_norm + '.nii.gz' + ' -expr "a"')
        run_cmd.do(cmd, diary_file)

    elif Align_img_to_template == 'Ants':
        nl = 'acpc alignement'
        run_cmd.msg(nl, diary_file,'OKGREEN')

        # rigid alignment checked against the template grid, retried from other starts / seeds when it pushes the
        # brain out of the grid (norm2template.acpc)
        norm2template.acpc(ID, anat_input2 + type_norm + '.nii.gz', output4mask, dir_prepro,
                           BASE_SS_anat_res, dir_transfo, list_transfo[refnb2]["type_of_transform"],
                           list_transfo[refnb2]["affmetricT"], list_transfo[refnb2]["affmetric"],
                           list_transfo[refnb2]["interpol"], diary_file, '_desc-64_' + type_norm)

    elif Align_img_to_template == 'IntraBIDS':
        # acpc through the BIDS reference session (anat_ref_path): the reference on the template (similarity, scale
        # removed, enlarged grid); every other session with the registration of the IntraBIDS skull strip on that
        # reference, composed with its acpc. acpc_subject_ref is no longer used (kept for the call signature).
        big_grid = opj(bids_dir, 'BASE_SS_anat_res_IntraBIDS.nii.gz')
        if (str(ID), str(Session)) == (str(anat_ref_path[0]), str(anat_ref_path[1])):
            # root: similarity on the template, rotation kept, enlarged template grid (written here)
            run_cmd.msg('INFO: acpc IntraBIDS: ' + ID + ' session ' + str(Session) + ' is the BIDS reference, '
                        'aligned on the template (similarity, scale removed)', diary_file, 'OKGREEN')
            norm2template.acpc_root_similarity(ID, anat_input2 + type_norm + '.nii.gz', output4mask, dir_prepro,
                                               BASE_SS_anat_res, big_grid, dir_transfo,
                                               list_transfo[refnb2]["affmetricT"], list_transfo[refnb2]["affmetric"],
                                               list_transfo[refnb2]["interpol"], diary_file, '_desc-64_' + type_norm)
        else:
            # every other session: the registration of the IntraBIDS skull strip (step 1) on the BIDS reference,
            # composed with the acpc of the BIDS reference
            _, ref_transfo, _, _, _, _, _, ref_masks = getpath.anat(anat_ref_path[2], '', '', False, False, 'native')
            ref_mat = opj(ref_transfo, 'acpc_0GenericAffine.mat')
            if not opi(ref_mat):
                run_cmd.msg('WARNING: acpc IntraBIDS: no acpc matrix for the BIDS reference ' + str(anat_ref_path[0]) +
                            ' session ' + str(anat_ref_path[1]) + ' (run its loop1 first): ' + ID + ' session ' +
                            str(Session) + ' aligned on the template', diary_file, 'WARNING')
                norm2template.acpc(ID, anat_input2 + type_norm + '.nii.gz', output4mask, dir_prepro,
                                   BASE_SS_anat_res, dir_transfo, list_transfo[refnb2]["type_of_transform"],
                                   list_transfo[refnb2]["affmetricT"], list_transfo[refnb2]["affmetric"],
                                   list_transfo[refnb2]["interpol"], diary_file, '_desc-64_' + type_norm)
            else:
                grid = big_grid if opi(big_grid) else BASE_SS_anat_res
                run_cmd.msg('INFO: acpc IntraBIDS of ' + ID + ' session ' + str(Session) + ' on the BIDS reference ' +
                            str(anat_ref_path[0]) + ' session ' + str(anat_ref_path[1]) + ', grid ' + grid,
                            diary_file, 'OKGREEN')
                norm2template.acpc_intrabids(ID, anat_input2 + type_norm + '.nii.gz',
                                             anat_input1 + masking_img + '.nii.gz', dir_prepro,
                                             anat_ref_path, masking_img, ref_mat, grid, dir_transfo, Unetpath,
                                             sing_afni, list_transfo[refnb2]["interpol"], diary_file,
                                             '_desc-64_' + type_norm)
                os.makedirs(opj(bids_dir, 'QC', 'align_rigid_to_ref'), exist_ok=True)
                qc_img = opj(dir_prepro, ID + '_space-acpc_desc-QCref_' + masking_img + '.nii.gz')
                ants.image_write(ants.apply_transforms(fixed=ants.image_read(grid),
                                                       moving=ants.image_read(anat_input1 + masking_img + '.nii.gz'),
                                                       transformlist=[opj(dir_transfo, 'acpc_0GenericAffine.mat')],
                                                       interpolator='linear'), qc_img)
                ref_qc = [f for f in (opj(ref_masks, anat_ref_path[0] + '_space-acpc_mask.nii.gz'),
                                      opj(ref_masks, anat_ref_path[0] + '_space-acpc_desc-step1_mask.nii.gz')) if opi(f)]
                QC_plot.mosaic(qc_img, ref_qc[0] if ref_qc else qc_img,
                               opj(bids_dir, 'QC', 'align_rigid_to_ref',
                                   ID + '_' + str(Session) + '_' + masking_img + '_align_rigid_to_ref.png'))

    else:
        nl = 'ERROR: Align_img_to_template need to be define as string ("No", "Ants" or "IntraBIDS")'
        raise Exception(run_cmd.error(nl, diary_file))


    command = (sing_afni + '3dAutobox -input ' + anat_input4 + type_norm + '.nii.gz' +
               ' -npad 2 -prefix ' + anat_input6 + type_norm + '.nii.gz' + ' -noclust -overwrite')
    run_cmd.run(command, diary_file)

    dictionary = {"Sources": anat_input4 + type_norm + '.nii.gz',
                  "Description": 'Crop.', }
    json_object = json.dumps(dictionary, indent=2)
    with open(anat_input6 + type_norm + '.json', "w") as outfile:
        outfile.write(json_object)


    if check_visualy_each_img == True:
        ####### optional manual acpc center #######
        # Check the result and do manually the finest correction save the file as "ID_acpc_tmp.nii.gz"
        command = (sing_fs + 'freeview -viewport x -v ' + BASE_SS + ' ' + anat_input6 + type_norm + '.nii.gz' +
                   ':opacity=0.6:visible=1 -ras 0 0 0 -cc -transform-volume -subtitle "SET-THE-VOLUME-TO-THE-ACPC-PLANE!"')
        run_cmd.do(command, diary_file)

        if opi(opj(dir_prepro, ID + '_acpc_tmp.nii.gz')):
            norm2template.norm(ID, anat_input2 + type_norm + '.nii.gz', '', dir_prepro,
                               'acpc', opj(dir_prepro, ID + '_acpc_tmp.nii.gz'), '',
                               dir_transfo, list_transfo[refnb2]["type_of_transform"], 'shift', 'acpc',
                               list_transfo[refnb2]["affmetricT"], list_transfo[refnb2]["affmetric"], list_transfo[refnb2]["interpol"],
                               diary_file, sing_wb, '_desc-cropped_' + type_norm, 0)


    ##### Apply transfo to other anat images
    IMG = ants.image_read(output4mask)
    REF = ants.image_read(anat_input6 + type_norm + '.nii.gz')
    msk = ants.apply_transforms(fixed=REF, moving=IMG,
                                    transformlist=opj(dir_transfo, 'acpc_0GenericAffine.mat'),
                                    interpolator='genericLabel', whichtoinvert=[False])
    ants.image_write(msk, msk_img)

    dictionary = {"Sources": [output4mask,
                              anat_input6 + type_norm + '.nii.gz'],
                  "Description": 'Rigid normalization.', }
    json_object = json.dumps(dictionary, indent=2)
    with open(msk_img.replace('.nii.gz', '.json'), "w") as outfile:
        outfile.write(json_object)

    if IgotbothT1T2 == True:
        listTimage2 = list(listTimage)
        listTimage2.append('T1wdividedbyT2w')
    else:
        listTimage2 = list(listTimage)

    for Timage in listTimage2:
        if Timage == 'T1wdividedbyT2w':
            input_Allin = anat_input0 + Timage + '.nii.gz'
        else:
            input_Allin = anat_input1 + Timage + '.nii.gz'

        if not Align_img_to_template == 'No':
            IMG = ants.image_read(input_Allin)
            REF = ants.image_read(anat_input6 + type_norm + '.nii.gz')
            new_img = ants.apply_transforms(fixed=REF, moving=IMG,
                                            transformlist=opj(dir_transfo, 'acpc_0GenericAffine.mat'),
                                            interpolator=list_transfo[refnb2]["interpol"], whichtoinvert=[False])
            ants.image_write(new_img, anat_input6 + Timage + '.nii.gz')
            check_nii.resamp(anat_input6 + Timage + '.nii.gz',anat_input6 + type_norm + '.nii.gz','T1w','','',diary_file, sing_wb)


            dictionary = {"Sources": [input_Allin,
                                      anat_input6 + type_norm + '.nii.gz'],
                          "Description": 'Rigid normalization.', }
            json_object = json.dumps(dictionary, indent=2)
            with open(anat_input6 + Timage + '.json', "w") as outfile:
                outfile.write(json_object)

        else:
            #### ensure that both image are now in the same space, with the same header
            check_nii.resamp(msk_img, anat_input6 + type_norm + '.nii.gz', 'msk', '', '',
                             diary_file,
                             '')
        ######################################################################
        ###     B0 correction ####### ==> create INDIV template !!!!!      ###
        ######################################################################

        IMG = ants.image_read(anat_input6 + Timage + '.nii.gz')
        IMG = ants.denoise_image(IMG, r=3, noise_model='Gaussian')

        ants.image_write(IMG, anat_input7 + Timage + '.nii.gz', ri=False)

        dictionary = {"Sources": anat_input6 + Timage + '.nii.gz',
                      "Description": 'Denoising (ANTspy).', }
        json_object = json.dumps(dictionary, indent=2)
        with open(anat_input7 + Timage + '.json', "w") as outfile:
            outfile.write(json_object)


        ######################################################################
        ###     Skull stripping  !!                                        ###
        ######################################################################
        new_img = IMG * msk
        ants.image_write(new_img, anat_input8 + Timage + '.nii.gz')

        dictionary = {"Sources": [anat_input7 + Timage + '.nii.gz',
                                  msk_img],
                      "Description": 'Skull stripping.', }
        json_object = json.dumps(dictionary, indent=2)
        with open(anat_input8 + Timage + '.json', "w") as outfile:
            outfile.write(json_object)

        ######################################################################
        ###     QC               !!                                        ###
        ######################################################################
        os.makedirs(opj(bids_dir, 'QC', 'skullstrip_step1'), exist_ok=True)
        os.makedirs(opj(bids_dir, 'QC', 'align_rigid_to_template'), exist_ok=True)
        QC_plot.mosaic(anat_input8 + Timage + '.nii.gz',
                       BASE_SS_coregistr,
                       opj(bids_dir, 'QC','align_rigid_to_template',
                           ID + '_' + str(Session) + '_' + Timage + '_align_rigid_to_template.png'))

        ####### check visually indiv template #######
        if check_visualy_each_img == True:
            # now look at the coordinate of the brain and ajust bet2 according to them
            command = (sing_fs + 'freeview -v ' + anat_input8 + Timage + '.nii.gz')
            run_cmd.do(command, diary_file)



