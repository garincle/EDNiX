#!/usr/bin/env python3
"""Build /scratch2/EDNiX/Macaque/BIDS_BenHamed_anesth (anaesthetised resting state of the BenHamed macaques).

Sources: /home/common/benhalab/data/Resting_State/Anesthetized (RS zips + anaesthesia notes of Elak, Quito, Toumai),
"/scratch2/New Macaque/Quito/Anatomy" (Quito anat DICOM).

Run on gpu-07-01:
    ~/PycharmProjects/EDNiX/venvEDNiX/bin/python ~/bidsify_benhamed_anesth.py            # build (idempotent)
    ~/PycharmProjects/EDNiX/venvEDNiX/bin/python ~/bidsify_benhamed_anesth.py --dry-run  # only print the plan

What it does (nothing in the source folders or in BIDS_BenHamed is modified):
  1. Extracts ONLY the DICOM folders of the selected series from the NEUROCIM zips into
     <BIDS>/sourcedata/dicom/sub-<ID>/<date>/<series>/ (skipped if already extracted).
  2. Converts each series with dcm2niix (-z y, BIDS sidecar, anonymised) and renames it to BIDS:
     sub-<ID>/ses-<n>/func/sub-<ID>_ses-<n>_task-rest_run-<k>_bold.nii.gz (+ .json), one session per scan date.
  3. Anat:
     - animal already processed in BIDS_BenHamed (Elak, Toumai): sub-<ID>/ses-1/anat is a HARD-LINKED copy
       (cp -al) of BIDS_BenHamed/sub-<ID>/ses-1/anat (processed anat reused, never re-run, identical in both states;
       the EDNiX fMRI pipeline only reads anat/).
     - Quito (not in BIDS_BenHamed): T1w = ADD_S14_S16 (average of MPRAGE 14+16, 0.5 mm iso), T2w = SPACE 19
       (0.5 mm iso), converted from the extracted DICOM of the 2017-03-09 session; needs one anat run.
  4. Adds TaskName / Anesthesia fields to every BOLD json, writes dataset_description.json, participants.tsv,
     sessions.tsv, README, and a QC folder (orientation codes + one PNG per image: check the axes BEFORE running EDNiX).
Re-running skips everything that exists (use --overwrite to reconvert the NIfTI; extracted DICOM are kept).
"""
import argparse
import csv
import datetime
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile

RAW = '/scratch2/New Macaque'                                  # Quito anat DICOM (2017-03-09 session)
ANES = '/home/common/benhalab/data/Resting_State/Anesthetized'  # anaesthetised RS zips + *_RS_anes.txt
BENHAMED = '/scratch2/EDNiX/Macaque/BIDS_BenHamed'
OUT = '/scratch2/EDNiX/Macaque/BIDS_BenHamed_anesth'
DCM2NIIX = shutil.which('dcm2niix') or '/usr/bin/dcm2niix'

# Anaesthesia protocol per animal and scan date (written in every BOLD json and in sessions.tsv).
# Agent: isoflurane (Clément, 2026-12-02); dose and induction not in the raw files ("n/a" until known).
ANESTHESIA = {
    ('Elak', '20180621'): dict(AnesthesiaAgent='isoflurane', AnesthesiaDose='n/a', AnesthesiaInduction='n/a'),
    ('Quito', '20180515'): dict(AnesthesiaAgent='isoflurane', AnesthesiaDose='n/a', AnesthesiaInduction='n/a'),
    ('Toumai', '20180621'): dict(AnesthesiaAgent='isoflurane', AnesthesiaDose='n/a', AnesthesiaInduction='n/a'),
}

# Resting-state zips (absolute paths): (subject, zip, scan date, series or None).
# None = automatic: every series whose description contains 'rsfMRI' (not 'QC') with >= MIN_VOLUMES DICOM files
# (single-volume QC series, localisers, field maps, nih3depi excluded), in series-number order = run order.
# Toumai 2020-01-07/08 ('toumaiXX_RestStat', TR 2 s 1.25 mm) are AWAKE sessions: not used.
FUNC = [
    ('Elak', os.path.join(ANES, 'IRM_NEUROCIM_PRIEL04817_20180621_1620.zip'), '20180621', None),
    ('Quito', os.path.join(ANES, 'IRM_NEUROCIM_PRIQU07120_20180515_1830.zip'), '20180515', None),
    ('Toumai', os.path.join(ANES, 'IRM_NEUROCIM_PRITO02927_20180621_1130.zip'), '20180621', None),
]
RS_PATTERN = 'rsfmri'
MIN_VOLUMES = 100

# Anat converted from DICOM for animals absent from BIDS_BenHamed: (subject, folder relative to RAW, suffix)
ANAT_DICOM = [
    ('Quito', 'Quito/Anatomy/scans/101-MR2_ADD_S14_S16_1/DICOM', 'T1w'),
    ('Quito', 'Quito/Anatomy/scans/19_SPACE_TRA_0.5iso_BW710_TR3000_TE366_104_ETL767_FOV160_105_72/DICOM', 'T2w'),
]


def log(msg):
    print(msg, flush=True)


def series_members(zf, series):
    """Members of scans/<series>_<desc>/DICOM/ in a NEUROCIM zip (exact series number, not 1 vs 10)."""
    out = []
    for n in zf.namelist():
        parts = n.split('/')
        for i, part in enumerate(parts[:-2]):
            if part.split('_')[0].split('-')[0] == str(series) and parts[i + 1] == 'DICOM' and not n.endswith('/'):
                out.append(n)
                break
    return out


def series_table(zpath):
    """{series number: (description, n DICOM files)} of a NEUROCIM zip, from the first DICOM of each series."""
    import io
    import pydicom
    by = {}
    with zipfile.ZipFile(zpath) as zf:
        for n in zf.namelist():
            parts = n.split('/')
            if len(parts) >= 3 and parts[-2] == 'DICOM' and not n.endswith('/'):
                by.setdefault('/'.join(parts[:-1]), []).append(n)
        out = {}
        for d, fs in by.items():
            try:
                h = pydicom.dcmread(io.BytesIO(zf.read(sorted(fs)[0])), stop_before_pixels=True, force=True)
                num = int(h.SeriesNumber)
            except Exception:
                continue
            desc = str(getattr(h, 'SeriesDescription', ''))
            if num not in out or len(fs) > out[num][1]:
                out[num] = (desc, len(fs))
    return out


def rs_series(zpath):
    tab = series_table(zpath)
    for num in sorted(tab):
        log(f'      series {num:3d} {tab[num][1]:4d} files  {tab[num][0]}')
    keep = [n for n in sorted(tab) if RS_PATTERN in tab[n][0].lower() and 'qc' not in tab[n][0].lower()
            and tab[n][1] >= MIN_VOLUMES]
    if not keep:
        sys.exit(f'ERROR: no resting-state series found in {zpath}: give the series numbers in FUNC')
    return keep


def extract_series(zpath, series, dest, dry):
    if os.path.isdir(dest) and os.listdir(dest):
        log(f'    = DICOM already extracted: {dest}')
        return dest
    with zipfile.ZipFile(zpath) as zf:
        members = series_members(zf, series)
        if not members:
            sys.exit(f'ERROR: series {series} not found in {zpath}')
        log(f'    + extract series {series}: {len(members)} DICOM -> {dest}')
        if dry:
            return dest
        os.makedirs(dest, exist_ok=True)
        for m in members:
            with zf.open(m) as src, open(os.path.join(dest, os.path.basename(m)), 'wb') as dst:
                shutil.copyfileobj(src, dst)
    return dest


def convert(dicom_dir, target_noext, overwrite, dry):
    """dcm2niix into a temp dir, then move the single magnitude image to target_noext(.nii.gz/.json)."""
    if os.path.exists(target_noext + '.nii.gz') and not overwrite:
        log(f'    = exists: {target_noext}.nii.gz')
        return False
    log(f'    + dcm2niix {dicom_dir} -> {target_noext}.nii.gz')
    if dry:
        return False
    os.makedirs(os.path.dirname(target_noext), exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        r = subprocess.run([DCM2NIIX, '-z', 'y', '-b', 'y', '-ba', 'y', '-f', 'img_%s', '-o', tmp, dicom_dir],
                           capture_output=True, text=True)
        niis = sorted(glob.glob(os.path.join(tmp, '*.nii.gz')))
        mags = [n for n in niis if not any(t in os.path.basename(n) for t in ('_ph', '_real', '_imaginary'))]
        if r.returncode != 0 or len(mags) != 1:
            sys.exit(f'ERROR dcm2niix on {dicom_dir}: return {r.returncode}, images {[os.path.basename(n) for n in niis]}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}')
        shutil.move(mags[0], target_noext + '.nii.gz')
        shutil.move(mags[0].replace('.nii.gz', '.json'), target_noext + '.json')
    return True


def update_json(path, extra):
    with open(path) as f:
        d = json.load(f)
    d.update(extra)
    with open(path, 'w') as f:
        json.dump(d, f, indent=4)


def qc_png(nii, png):
    import nibabel as nib
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    img = nib.as_closest_canonical(nib.load(nii))
    data = np.asanyarray(img.dataobj)
    if data.ndim == 4:
        data = data[..., : min(20, data.shape[3])].mean(-1)
    c = [s // 2 for s in data.shape]
    fig, ax = plt.subplots(1, 3, figsize=(12, 4))
    for a, sl, t in zip(ax, [data[c[0]].T, data[:, c[1]].T, data[:, :, c[2]].T], ['sagittal (A right)', 'coronal (R right)', 'axial (R right, A up)']):
        a.imshow(sl, origin='lower', cmap='gray')
        a.set_title(t)
        a.axis('off')
    fig.suptitle(f'{os.path.basename(nii)}  header axes {"".join(nib.aff2axcodes(nib.load(nii).affine))} (canonical RAS view)')
    fig.savefig(png, dpi=80)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--overwrite', action='store_true', help='reconvert the NIfTI that already exist')
    a = ap.parse_args()
    dry = a.dry_run
    if not os.path.isfile(DCM2NIIX):
        sys.exit('ERROR: dcm2niix not found')
    log(f'dcm2niix: {subprocess.run([DCM2NIIX, "-v"], capture_output=True, text=True).stdout.strip().splitlines()[0]}')
    if not dry:
        os.makedirs(OUT, exist_ok=True)

    subjects = sorted({s for s, *_ in FUNC} | {s for s, *_ in ANAT_DICOM})
    sessions_rows = {s: [] for s in subjects}
    created = []

    # sessions: one per scan date, in date order (ses-1 holds the anat)
    dates = {}
    for sub, _, date, _ in FUNC:
        dates.setdefault(sub, set()).add(date)
    ses_of = {(sub, d): str(i + 1) for sub, ds in dates.items() for i, d in enumerate(sorted(ds))}

    # ---- anat
    for sub in subjects:
        link_dst = os.path.join(OUT, f'sub-{sub}', 'ses-1', 'anat')
        src = os.path.join(BENHAMED, f'sub-{sub}', 'ses-1', 'anat')
        if any(s == sub for s, *_ in ANAT_DICOM):
            continue
        # HARD-LINKED copy (cp -al), not a symlink: the Singularity containers bind only the BIDS folder, so AFNI
        # cannot follow a symlink to BIDS_BenHamed (step 3 then skips anat_space-acpc_res-func and step 5 crashes).
        # Hard links: no extra space, real files inside this BIDS; the fMRI pipeline only reads anat/.
        log(f'[{sub}] anat = hard-linked copy of {src}')
        if not os.path.isdir(src):
            sys.exit(f'ERROR: {src} absent and {sub} has no ANAT_DICOM entry')
        if os.path.islink(link_dst):
            log(f'    - old symlink replaced: {link_dst} -> {os.readlink(link_dst)}')
            if not dry:
                os.unlink(link_dst)
        if os.path.isdir(link_dst):
            log('    = copy exists')
        elif not dry:
            os.makedirs(os.path.dirname(link_dst), exist_ok=True)
            r = subprocess.run(['cp', '-al', src, link_dst], capture_output=True, text=True)
            if r.returncode != 0:        # other filesystem: plain copy
                log(f'    ! cp -al failed ({r.stderr.strip()[:200]}), plain copy')
                subprocess.run(['cp', '-a', src, link_dst], check=True)
            log('    + copy created')
    for sub, rel, suffix in ANAT_DICOM:
        log(f'[{sub}] anat {suffix} from DICOM {rel}')
        target = os.path.join(OUT, f'sub-{sub}', 'ses-1', 'anat', f'sub-{sub}_ses-1_{suffix}')
        if convert(os.path.join(RAW, rel), target, a.overwrite, dry):
            created.append(target + '.nii.gz')

    # ---- func
    for sub, zpath, date, series_list in FUNC:
        ses = ses_of[(sub, date)]
        zrel = os.path.basename(zpath)
        if not os.path.isfile(zpath):
            sys.exit(f'ERROR: zip absent {zpath}')
        if series_list is None:
            log(f'[{sub}] {zrel}: series in the zip')
            series_list = rs_series(zpath)
        log(f'[{sub}] {date} -> ses-{ses}: resting-state series {series_list}')
        txt = os.path.join(ANES, f'{sub}_RS_anes.txt')
        if os.path.isfile(txt):
            note = open(txt, encoding='utf-8', errors='replace').read()
            log('    anaesthesia note: ' + ' | '.join(l.strip() for l in note.splitlines() if l.strip())[:300])
        an = ANESTHESIA.get((sub, date), dict(AnesthesiaAgent='isoflurane', AnesthesiaDose='n/a', AnesthesiaInduction='n/a'))
        for run, series in enumerate(series_list, start=1):
            dcm_dir = extract_series(zpath, series, os.path.join(OUT, 'sourcedata', 'dicom', f'sub-{sub}', date, f'series-{series:02d}'), dry)
            target = os.path.join(OUT, f'sub-{sub}', f'ses-{ses}', 'func', f'sub-{sub}_ses-{ses}_task-rest_run-{run}_bold')
            if convert(dcm_dir, target, a.overwrite, dry):
                created.append(target + '.nii.gz')
            if not dry and os.path.isfile(target + '.json'):
                update_json(target + '.json', dict(TaskName='rest', State='isoflurane', SourceSeriesNumber=series,
                                                   SourceZip=zpath, **an))
        sessions_rows[sub].append(dict(session_id=f'ses-{ses}', acq_date=f'{date[:4]}-{date[4:6]}-{date[6:]}',
                                       state='isoflurane', n_runs=len(series_list), **an))

    if dry:
        log('\n--dry-run: nothing written')
        return

    # ---- dataset files
    with open(os.path.join(OUT, 'dataset_description.json'), 'w') as f:
        json.dump(dict(Name='BenHamed macaques, anaesthetised resting state', BIDSVersion='1.8.0', DatasetType='raw',
                       Authors=['Ben Hamed S', 'Garin C'],
                       GeneratedBy=[dict(Name='bidsify_benhamed_anesth.py', Description='EDNiX project, from ' + ANES + ' and ' + RAW)],
                       SourceDatasets=[dict(URL='file:///scratch2/EDNiX/Macaque/BIDS_BenHamed',
                                            Description='anat of Elak/Toumai (hard-linked copy, already processed)')]),
                  f, indent=4)
    with open(os.path.join(OUT, 'participants.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['participant_id', 'species', 'anat_source'])
        for sub in subjects:
            w.writerow([f'sub-{sub}', 'Macaca mulatta',
                        'DICOM (this dataset)' if any(s == sub for s, *_ in ANAT_DICOM) else 'BIDS_BenHamed (hard-linked copy)'])
    for sub, rows in sessions_rows.items():
        if not rows:
            continue
        with open(os.path.join(OUT, f'sub-{sub}', f'sub-{sub}_sessions.tsv'), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
            w.writeheader()
            w.writerows(rows)
    with open(os.path.join(OUT, 'README'), 'w') as f:
        f.write(f'Built {datetime.date.today()} by bidsify_benhamed_anesth.py from "{RAW}".\n'
                'Anaesthetised resting-state fMRI of the BenHamed macaques (awake data: BIDS_BenHamed).\n'
                'anat/ of animals present in BIDS_BenHamed is a hard-linked copy of their processed anat there.\n')
    with open(os.path.join(OUT, '.bidsignore'), 'w') as f:
        f.write('QC_bidsify/\n')

    # ---- QC: orientation codes + PNG of every image
    import nibabel as nib
    qc = os.path.join(OUT, 'QC_bidsify')
    os.makedirs(qc, exist_ok=True)
    log('\nQC (header axes, shape, voxel, TR, slice timing):')
    for nii in sorted(glob.glob(os.path.join(OUT, 'sub-*', 'ses-*', '*', 'sub-*.nii.gz'))):
        if '/anat/' in nii and not nii.startswith(os.path.join(OUT, 'sub-Quito')):
            continue
        img = nib.load(nii)
        js = nii.replace('.nii.gz', '.json')
        d = json.load(open(js)) if os.path.isfile(js) else {}
        log(f'  {os.path.relpath(nii, OUT)} {"".join(nib.aff2axcodes(img.affine))} {img.shape} '
            f'{tuple(round(float(z), 3) for z in img.header.get_zooms()[:3])} TR={d.get("RepetitionTime")} '
            f'SliceTiming={"yes" if "SliceTiming" in d else "NO"}')
        png = os.path.join(qc, os.path.basename(nii).replace('.nii.gz', '.png'))
        if not os.path.isfile(png) or nii in created:
            qc_png(nii, png)
    log(f'\nDone: {OUT}  ({len(created)} new images). Look at {qc}/*.png: each view must show the brain the right way up.')


if __name__ == '__main__':
    main()
