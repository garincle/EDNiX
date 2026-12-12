"""Study template rebuilt over an older one.

studytemplate.create writes into bids_dir/sty_template but never empties it: files of a previous version (other
subjects, other parameters, a manual studyTemplate_final_mask, atlases of the 'use' stage...) stay next to the new
ones and are silently reused by later steps. check() is called by the anat launcher before the study template is
(re)built: if sty_template already holds files, it says so and applies the launcher parameter stytemplate_existing,
with no question asked (works the same in a terminal, with nohup or with run_all_ednix):
  'backup' (default) : rename sty_template to sty_template_old_<YYYYmmdd_HHMMSS> (nothing is lost)
  'delete'           : delete sty_template
In both modes the manual template mask is carried over into the new, empty sty_template, as
derivatives/acpc/volumes/masks/studyTemplate_final_mask.nii.gz (MANUAL_MASK): the skull strip of the template
(skullstrip/Skullstrip_method.py) takes that file first and resamples it onto the new template. Without it,
template_skullstrip='Manual' fell back on a whole field-of-view mask, silently (Zhu, Dec 2026). Sources, first
found wins: MANUAL_MASK, derivatives/tmp/studyTemplate_mask_desc-manual.nii.gz (manualmask.do), and
derivatives/tmp/studyTemplate_mask.nii.gz when it was drawn by hand (template_skullstrip='Manual' or a sidecar
that says 'manual').
"""
import os
import shutil
import json
import datetime

opj = os.path.join

MODES = ('backup', 'delete')
MANUAL_MASK = opj('derivatives', 'acpc', 'volumes', 'masks', 'studyTemplate_final_mask.nii.gz')
TMP_MANUAL = opj('derivatives', 'tmp', 'studyTemplate_mask_desc-manual.nii.gz')
TMP_MASK = opj('derivatives', 'tmp', 'studyTemplate_mask.nii.gz')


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


def _drawn_by_hand(mask):
    """sidecar of a mask written by skullstrip/manualmask.py ('Brain mask (manual drawing with ...)')"""
    try:
        with open(mask.replace('.nii.gz', '.json')) as f:
            return 'manual' in str(json.load(f).get('Description', '')).lower()
    except (OSError, ValueError, AttributeError):
        return False


def manual_mask_source(folder, template_skullstrip=''):
    """path of the manual template mask in folder, or None (order: MANUAL_MASK, TMP_MANUAL, TMP_MASK if drawn by
    hand)"""
    for rel in (MANUAL_MASK, TMP_MANUAL):
        if os.path.isfile(opj(folder, rel)):
            return opj(folder, rel)
    tmp = opj(folder, TMP_MASK)
    if os.path.isfile(tmp) and (str(template_skullstrip).strip().lower() == 'manual' or _drawn_by_hand(tmp)):
        return tmp
    return None


def _carry_over(src, folder, origin=None):
    """copy of the manual mask src as folder/MANUAL_MASK (+ sidecar recording where it comes from)"""
    dst = opj(folder, MANUAL_MASK)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copy2(src, dst)
    with open(dst.replace('.nii.gz', '.json'), 'w') as f:
        json.dump({'Sources': origin or src, 'Description': 'Manual study-template mask carried over from the previous study '
                   'template (existing_template.check); resampled onto the new template by the skull strip. Check '
                   'the template QC: it was drawn on the previous template.'}, f, indent=2)
    print('[EDNiX] study template: manual mask ' + (origin or src) + ' kept as ' + dst)
    return dst


def _apply_keeping_mask(mode, folder, src):
    """_apply(mode, folder), then the manual mask src (path inside folder, or None) copied into the new folder"""
    if not src:
        _apply(mode, folder)
        return
    keep = None
    if mode == 'delete':                               # read before the folder disappears
        keep = folder.rstrip(os.sep) + '_manualmask_tmp'
        os.makedirs(keep, exist_ok=True)
        for ext in ('.nii.gz', '.json'):
            if os.path.isfile(src.replace('.nii.gz', ext)):
                shutil.copy2(src.replace('.nii.gz', ext), opj(keep, 'mask' + ext))
    dest = _apply(mode, folder)
    if dest:                                           # backup: the source moved with the folder
        moved = opj(dest, os.path.relpath(src, folder))
        _carry_over(moved, folder, moved)
    else:
        _carry_over(opj(keep, 'mask.nii.gz'), folder, src)
        shutil.rmtree(keep, ignore_errors=True)


def check(folder, mode='backup', template_skullstrip=''):
    """mode = launcher parameter stytemplate_existing ('backup' or 'delete'); template_skullstrip = launcher
    parameter (with 'Manual', derivatives/tmp/studyTemplate_mask.nii.gz is the hand-drawn mask).
    Returns 'none' (no previous template), 'backup' or 'delete'. An unknown mode raises ExistingStudyTemplate before
    anything is touched. The manual template mask, if any, is carried over into the new sty_template."""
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
    src = manual_mask_source(folder, template_skullstrip)
    if src:
        msg += '\n        Its manual mask (' + os.path.relpath(src, folder) + ') is kept in the new template folder.'
    print(msg)
    _apply_keeping_mask(mode, folder, src)
    return mode
