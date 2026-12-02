"""Study template rebuilt over an older one.

studytemplate.create writes into bids_dir/sty_template but never empties it: files of a previous version (other
subjects, other parameters, a manual studyTemplate_final_mask, atlases of the 'use' stage...) stay next to the new
ones and are silently reused by later steps. check() is called by the anat launcher before the study template is
(re)built: if sty_template already holds files, it says so and applies the launcher parameter stytemplate_existing,
with no question asked (works the same in a terminal, with nohup or with run_all_ednix):
  'backup' (default) : rename sty_template to sty_template_old_<YYYYmmdd_HHMMSS> (nothing is lost)
  'delete'           : delete sty_template (a manual studyTemplate_final_mask inside it is lost too)
"""
import os
import shutil
import datetime

opj = os.path.join

MODES = ('backup', 'delete')
MANUAL_MASK = opj('derivatives', 'acpc', 'volumes', 'masks', 'studyTemplate_final_mask.nii.gz')


class ExistingStudyTemplate(Exception):
    pass


def _summary(folder):
    """(number of files, newest modification time, a few key files present)"""
    n, newest = 0, 0.0
    for root, _, files in os.walk(folder):
        for f in files:
            n += 1
            try:
                newest = max(newest, os.path.getmtime(opj(root, f)))
            except OSError:
                pass
    key = [k for k in (opj('derivatives', 'tmp', 'studyTemplate_T1w.nii.gz'),
                       opj('derivatives', 'tmp', 'studyTemplate_T2w.nii.gz'),
                       opj('derivatives', 'tmp', 'studyTemplate_SS_T1w.nii.gz'),
                       opj('derivatives', 'tmp', 'studyTemplate_SS_T2w.nii.gz'),
                       MANUAL_MASK, 'templates') if os.path.exists(opj(folder, k))]
    return n, newest, key


def _apply(mode, folder):
    if mode == 'delete':
        shutil.rmtree(folder)
        print('[EDNiX] study template: ' + folder + ' deleted')
        return None
    dest = folder.rstrip(os.sep) + '_old_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    os.rename(folder, dest)
    print('[EDNiX] study template: ' + folder + ' moved to ' + dest)
    return dest


def check(folder, mode='backup'):
    """mode = launcher parameter stytemplate_existing ('backup' or 'delete').
    Returns 'none' (no previous template), 'backup' or 'delete'. An unknown mode raises ExistingStudyTemplate before
    anything is touched."""
    mode = (mode or 'backup').strip().lower()
    if mode not in MODES:
        raise ExistingStudyTemplate('stytemplate_existing=' + repr(mode) + ': use one of ' + ', '.join(MODES))
    n, newest, key = _summary(folder) if os.path.isdir(folder) else (0, 0.0, [])
    if n == 0:
        return 'none'
    when = datetime.datetime.fromtimestamp(newest).strftime('%Y-%m-%d %H:%M') if newest else '?'
    msg = ('[EDNiX] WARNING: a study template already exists in ' + folder + ' (' + str(n) +
           ' files, last modified ' + when + ')' + (': ' + ', '.join(key) if key else '') + '.\n'
           '        stytemplate_existing=' + mode + ': it is ' +
           ('renamed before the new template is built.' if mode == 'backup' else 'deleted before the new template is built.'))
    if mode == 'delete' and os.path.exists(opj(folder, MANUAL_MASK)):
        msg += '\n        Its manual mask (' + MANUAL_MASK + ') is deleted too.'
    print(msg)
    _apply(mode, folder)
    return mode
