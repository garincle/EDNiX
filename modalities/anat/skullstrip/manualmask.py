import os
import shutil
import json

ope = os.path.exists

from Tools import run_cmd

VIEWERS_ITK = ('itksnap', 'itk', 'itk-snap')


def _open_editor(input_for_msk, output_for_mask, preftool, sing_itk, sing_fs, diary_file):
    """True when the mask editor ran (ITK-SNAP for 'ITK' / 'itksnap', or freeview)"""
    tool = str(preftool).strip().lower()
    if tool in VIEWERS_ITK:
        # 'ITK' is the value of the launchers and the documented one; it used to match nothing (no editor opened)
        command = (sing_itk + 'itksnap -g ' + input_for_msk + ' -s ' + output_for_mask)
        return 'successfully' in run_cmd.wait(command, diary_file)
    if tool == 'freeview':
        cmd = (sing_fs + 'freeview -v ' + input_for_msk + ' ' + output_for_mask +
               ':colormap=heat:opacity=0.5:visible=1')
        try:
            run_cmd.do(cmd, diary_file)
            return True
        except Exception as e:
            run_cmd.msg('WARNING: freeview failed: ' + str(e), diary_file, 'WARNING')
            return False
    run_cmd.msg('WARNING: preftool=' + repr(preftool) + ' is not a mask editor (use \'ITK\' or \'freeview\')',
                diary_file, 'WARNING')
    return False


def do(input_for_msk,output_for_mask,sing_afni,preftool,sing_itk,sing_fs,diary_file):
    """Mask drawn by hand on input_for_msk (ITK-SNAP or freeview). When no mask exists yet, the editor starts from
    step(a), i.e. the whole field of view: if no editor could be opened (no display, run_all / nohup, unknown
    preftool) and nothing was saved, an error is raised instead of going on with that whole-FOV mask."""
    created = not ope(output_for_mask)
    if created:
        command = (sing_afni + '3dcalc -a ' + input_for_msk + ' -expr "step(a)" -prefix ' + output_for_mask)
        run_cmd.do(command, diary_file)

    manualmask = output_for_mask.replace('.nii.gz','_desc-manual.nii.gz')

    nl = 'WARNING1: any modifications should be save as : ' + manualmask
    run_cmd.msg(nl, diary_file, 'WARNING')

    nl = 'WARNING2: These modifications will automatically be taken as "final mask", delete this file if you want to use a Skulltrip method!!'
    run_cmd.msg(nl, diary_file, 'WARNING')

    viewer_ok = _open_editor(input_for_msk, output_for_mask, preftool, sing_itk, sing_fs, diary_file)

    if created and not viewer_ok and not ope(manualmask):
        os.remove(output_for_mask)
        nl = ('ERROR: manual mask needed for ' + input_for_msk + ' but no editor could be opened and no manual mask '
              'exists (' + manualmask + '). The mask would be the whole field of view. Draw it (ITK-SNAP / freeview, '
              'in a session with a display) and save it as ' + manualmask + ', or choose an automatic skull-strip '
              'method.')
        raise RuntimeError(run_cmd.error(nl, diary_file))

    if ope(manualmask):
        shutil.copyfile(manualmask, output_for_mask)
    elif not viewer_ok:
        # nothing drawn (check_visualy_final_mask on an automatic mask, no display): the mask and its sidecar
        # stay those of the automatic method
        run_cmd.msg('WARNING: no editor opened, ' + output_for_mask + ' kept as it was', diary_file, 'WARNING')
        return

    dictionary = {"Sources": input_for_msk,
                  "Description": 'Brain mask (manual drawing with ' + preftool + ').', }
    json_object = json.dumps(dictionary, indent=2)
    with open(output_for_mask[:-7] + '.json', "w") as outfile:
        outfile.write(json_object)