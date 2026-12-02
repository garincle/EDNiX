"""Study template rebuilt over an older one.

studytemplate.create writes into bids_dir/sty_template but never empties it: files of a previous version (other
subjects, other parameters, a manual studyTemplate_final_mask, atlases of the 'use' stage...) stay next to the new
ones and are silently reused by later steps. check() is called by the anat launcher before the study template is
(re)built: if sty_template already holds files, it says so and applies the launcher parameter stytemplate_existing:
  'ask'    (default) : EDNIX_STYTEMPLATE_EXISTING if set (backup / delete / keep), otherwise ask in a terminal;
                       without a terminal (nohup, run_all_ednix) the run stops before anything is computed
  'backup' : rename sty_template to sty_template_old_<YYYYmmdd_HHMMSS> (nothing is lost, recommended)
  'keep'   : keep it and write over it (behaviour before this check)
  'delete' : delete sty_template after typing the folder name in a terminal; without a terminal (nohup,
             run_all_ednix) the run stops and nothing is touched
  'force_delete' : delete sty_template without any question (for nohup / run_all_ednix)
"""
import os
import sys
import shutil
import datetime

opj = os.path.join

ENV = 'EDNIX_STYTEMPLATE_EXISTING'
MODES = ('ask', 'backup', 'keep', 'delete', 'force_delete')
CHOICES = {'b': 'backup', 'd': 'delete', 'k': 'keep', 'q': 'quit'}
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


def _apply(choice, folder):
    if choice == 'keep':
        print('[EDNiX] study template: existing ' + folder + ' kept, the new template is written over it')
        return None
    if choice in ('delete', 'force_delete'):
        shutil.rmtree(folder)
        print('[EDNiX] study template: ' + folder + ' deleted')
        return None
    dest = folder.rstrip(os.sep) + '_old_' + datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    os.rename(folder, dest)
    print('[EDNiX] study template: ' + folder + ' moved to ' + dest)
    return dest


def _confirm_delete(folder, interactive, ask):
    """True only when the folder name is typed in a terminal (never without a terminal)"""
    name = os.path.basename(folder.rstrip(os.sep))
    if not interactive:
        return False
    a = ask('[EDNiX] Delete ' + folder + ' permanently (no backup)? Type the folder name (' + name +
            ') to confirm, anything else to cancel: ').strip()
    return a == name


def check(folder, mode='ask', interactive=None, ask=input):
    """mode = launcher parameter stytemplate_existing ('ask', 'backup', 'keep', 'delete', 'force_delete').
    Returns 'none' (no previous template), 'keep', 'delete', 'force_delete' or 'backup'; raises ExistingStudyTemplate to stop
    (nothing touched)."""
    mode = (mode or 'ask').strip().lower()
    if mode not in MODES:
        raise ExistingStudyTemplate('stytemplate_existing=' + repr(mode) + ': use one of ' + ', '.join(MODES))
    n, newest, key = _summary(folder) if os.path.isdir(folder) else (0, 0.0, [])
    if n == 0:
        return 'none'
    when = datetime.datetime.fromtimestamp(newest).strftime('%Y-%m-%d %H:%M') if newest else '?'
    msg = ('[EDNiX] WARNING: a study template already exists in ' + folder + ' (' + str(n) +
           ' files, last modified ' + when + ')' + (': ' + ', '.join(key) if key else '') + '.\n'
           '        Files of the previous version would stay next to the new template and be reused by later steps.')
    if os.path.exists(opj(folder, MANUAL_MASK)):
        msg += '\n        It contains a manual mask (' + MANUAL_MASK + '): "backup" keeps it, "delete" loses it.'
    print(msg)

    if interactive is None:
        interactive = sys.stdin is not None and sys.stdin.isatty()

    source = 'stytemplate_existing'
    if mode == 'ask':
        env = os.environ.get(ENV, '').strip().lower()
        if env:
            if env not in MODES[1:]:
                raise ExistingStudyTemplate(ENV + '=' + env + ': use ' + ', '.join(MODES[1:]))
            mode, source = env, ENV

    if mode != 'ask':
        print('[EDNiX] study template: ' + source + '=' + mode)
        if mode == 'delete' and not _confirm_delete(folder, interactive, ask):
            raise ExistingStudyTemplate(
                source + "='delete' but the deletion of " + folder + ' was not confirmed (' +
                ('folder name not typed' if interactive else "no terminal: use 'force_delete' to delete without "
                                                             'a question') +
                '): stopped, nothing touched. Use backup to keep a copy.')
        _apply(mode, folder)
        return mode

    if not interactive:
        raise ExistingStudyTemplate(
            'a study template already exists in ' + folder + ' and there is no terminal to ask what to do. Set the '
            "launcher parameter stytemplate_existing='backup' (rename it, recommended), 'keep' or 'force_delete', "
            'or remove the folder yourself.')

    while True:
        a = ask('[EDNiX] Existing study template: [b]ackup (rename, recommended) / [d]elete / [k]eep and write over '
                'it / [q]uit ? ').strip().lower()[:1]
        choice = CHOICES.get(a)
        if choice == 'quit':
            raise ExistingStudyTemplate('stopped by the user: study template ' + folder + ' left untouched')
        if choice == 'delete' and not _confirm_delete(folder, True, ask):
            print('[EDNiX] deletion not confirmed')
            continue
        if choice:
            _apply(choice, folder)
            return choice
