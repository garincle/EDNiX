#!/usr/bin/env python3
"""Does the run selection hold on data it has not seen? Selection on one temporal half of every run,
evaluation on the other half.

Why: the selection keeps the runs that resemble a target. Runs that resemble it by chance are kept too, and
the mean of the kept runs then resembles the target even when the runs contain no signal ("Einstein from
noise"). Holding out regions (Fig. 4d) does not remove this: the noise of a seed map is spatially smooth, so
the held-out regions share the noise of the regions used by the selection. The noise of two halves of a run is
independent (apart from its autocorrelation at the cut), so a gain that comes from noise disappears here.

For every run of a finished selection (07_state):
  1. the uncensored volumes of the template-space residual (step 7) are cut into two halves in time;
  2. the seed map is computed on each half as in step 11 (same smoothing, seed and mask), then its regional
     profile as in the selection. Control: the map of the whole run, computed here, must be the map written by
     step 11 (r >= MIN_R_REPRODUCED), otherwise the script stops;
  3. the WHOLE selection (invariance, round 1, round 2, rounds 3..N, functions of run_selection/consensus.py)
     is run on the profiles of half 1; the kept runs are measured on half 2; and the reverse. The two
     directions are averaged.
Measures, per dataset, on the half that was not used, kept runs vs random runs of the same number:
  rel   median run-to-run r inside the dataset
  conv  r between the group profile and the leave-one-species-out (LOSO) target of the other species
and the same measures on the half used by the selection (circular; for the size of the bias only).
Inference: P_random = one-sided, mean over datasets against the random draws; P_species = exact one-sided
sign-flip over the species (datasets averaged within species; smallest possible P = 1 / 2^n_species).
stability = Spearman correlation, across the runs of a dataset, of the score of half 1 with that of half 2.

A positive result means that the selected quality is a stable property of the run. It does not show that it is
neuronal: an artefact present in the whole run (anaesthesia, coil, residual motion) is stable too. The step-7
regression was fitted on the whole run, which leaves a weak dependence between the halves.

    python Paper/analysis/validation/run_half_selection.py                      # selection of config_ednix
    python Paper/analysis/validation/run_half_selection.py ROOT --jobs 8        # another selection root
Outputs, in <ROOT>/run_half_selection/ (or --out): run_half_selection.txt, .xlsx, half_profiles.pkl (cache,
reused unless --recompute).
"""
import argparse
import contextlib
import io
import itertools
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BOLD_SUFFIX = "_space-template_desc-fMRI_residual.nii.gz"
MAP_SUFFIX = "_correlations.nii.gz"
MIN_VOLUMES_PER_HALF = 30
MIN_R_REPRODUCED = 0.999
SEED = 0
MEASURES = ("rel", "conv")
PROCESSING = ""        # "" = main processing; name of a second post_treatment_method (e.g. fMRIPrep_style_GS) = its folders


def skey(k):
    return tuple(str(x) for x in k)


# ── seed maps of the two halves of a run ────────────────────────────────────────────────────────────────────
def run_files(bids_dir, key):
    """Files of one run: step-11 map, residual, brain mask and seed on the grid of the residual, atlas."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    sub, ses, run, seed = key
    maps = [p for p in sri.find_raw_corr_maps_for_run(bids_dir, sub, ses, seed)
            if str(sri._extract_run_id(os.path.basename(p))) == str(run)]
    if len(maps) != 1:
        raise FileNotFoundError(f"{bids_dir} {key}: {len(maps)} step-11 map(s) for this run")
    suffix = f"_{PROCESSING}" if PROCESSING else ""
    maps = [maps[0].replace("/Stats/SBA/", f"/Stats{suffix}/SBA/")]
    seed_dir = os.path.dirname(maps[0])
    sba_dir = os.path.dirname(seed_dir)
    template_dir = os.path.dirname(os.path.dirname(sba_dir))
    root = os.path.basename(maps[0])[: -len(MAP_SUFFIX)]
    out = dict(map=maps[0],
               residual=os.path.join(template_dir, "postprocessed_rs" + suffix, root + BOLD_SUFFIX),
               mask=os.path.join(sba_dir, "cortical_mask_funcrsp.nii.gz"),
               seed=os.path.join(seed_dir, f"{seed}rsp.nii.gz"),
               grid=os.path.join(template_dir, "preprocessing", "BASE_SS_fMRI.nii.gz"),
               atlas=sri.find_atlas_volume_path(bids_dir, sub, ses))
    missing = [f"{k}: {v}" for k, v in out.items() if not v or not os.path.isfile(v)]
    if missing:
        raise FileNotFoundError(f"{bids_dir} {key}: missing " + "; ".join(missing))
    return out


def seed_map(brain, seed):
    """Pearson r of the seed with every voxel (brain: volumes x voxels, seed: volumes); 0 = constant voxel."""
    b = brain - brain.mean(0)
    s = seed - seed.mean()
    den = np.sqrt((b ** 2).sum(0) * (s ** 2).sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(den > 0, s @ b / den, 0.0)
    return np.clip(r, -1.0, 1.0)


def read_run(files, fwhm, min_volumes):
    """Uncensored volumes of one run, as step 11 uses them. dict: data (x, y, z, volumes; not smoothed), smoothed (the same, smoothed), brain
    (volumes x voxels of the mask, smoothed), ts (seed, smoothed), mask, seed, affine, n (volumes), r_rep (r of
    the map of the whole run with the step-11 map). Uncensored = not 0 everywhere (3dTproject -cenmode ZERO), as
    in step 10."""
    img = nib.load(files["residual"])
    data = np.asarray(img.dataobj, dtype=np.float32)
    keep = np.flatnonzero(np.any(data != 0, axis=(0, 1, 2)))
    if keep.size < min_volumes:
        raise ValueError(f"{keep.size} uncensored volumes, {min_volumes} needed")
    data = data[..., keep]
    mask = np.squeeze(nib.load(files["mask"]).get_fdata()) > 0
    seed = np.squeeze(nib.load(files["seed"]).get_fdata()) > 0
    if not seed.any():
        raise ValueError("empty seed")
    sm = smooth(data, img.affine, fwhm)
    brain = sm[mask].T.astype(np.float64)
    ts = sm[seed].T.astype(np.float64).mean(1)
    ref = np.squeeze(nib.load(files["map"]).get_fdata())[mask]
    full = seed_map(brain, ts)
    ok = np.isfinite(ref) & (ref != 0)
    r_rep = float(np.corrcoef(full[ok], ref[ok])[0, 1]) if ok.sum() > 2 else np.nan
    return dict(data=data, smoothed=sm, brain=brain, ts=ts, mask=mask, seed=seed, affine=img.affine,
                n=int(keep.size), r_rep=r_rep)


def smooth(data, affine, fwhm):
    from nilearn.image import smooth_img
    if not fwhm:
        return data
    return smooth_img(nib.Nifti1Image(data, affine), fwhm).get_fdata(dtype=np.float32)


def map_image(values, mask, affine):
    vol = np.zeros(mask.shape, np.float32)
    vol[mask] = values
    return nib.Nifti1Image(vol, affine)


def half_maps(files, fwhm):
    """(map of half 1, map of half 2, r with the step-11 map, number of uncensored volumes)."""
    run = read_run(files, fwhm, 2 * MIN_VOLUMES_PER_HALF)
    cut = run["n"] // 2
    h1, h2 = (map_image(seed_map(run["brain"][s], run["ts"][s]), run["mask"], run["affine"])
              for s in (slice(0, cut), slice(cut, None)))
    return h1, h2, run["r_rep"], run["n"]


def channel_profile(map_img, atlas_path, label_df, cfg, spaces):
    """{space: profile} of one map; spaces {name: regions the channels are standardised over}."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    with contextlib.redirect_stdout(io.StringIO()):
        p = sri.compute_region_profile(map_img, atlas_path, label_df, atlas_level=cfg["ATLAS_LEVEL"])
    if cfg["PROFILE_METHOD"] == "median_r":
        return {s: p for s in spaces}
    return {s: sri.to_channel_profile(p, reference=regions) for s, regions in spaces.items()}


def sba_fwhm(smooth_value, files, cb):
    """FWHM (mm) of step 11 for one run: same rule as the pipeline (modalities/fMRI/smoothing.py)."""
    from modalities.fMRI import smoothing
    with contextlib.redirect_stdout(io.StringIO()):
        return smoothing.resolve_fwhm(smooth_value, "smoothSBA", files["grid"], cb["species"])


def read_labels(cb):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    with contextlib.redirect_stdout(io.StringIO()):
        return sri.parse_itk_snap_label_file(cb["label_path"])


def _one_run(job):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    lab, key, cb, cfg, spaces, smooth_value = job
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    files = run_files(cb["bids_dir"], key)
    fwhm = sba_fwhm(smooth_value, files, cb)
    try:
        m1, m2, r_rep, n_vol = half_maps(files, fwhm)
    except ValueError as e:
        return lab, key, None, dict(label=lab, run="/".join(skey(key)), excluded=str(e))
    label_df = read_labels(cb)
    prof = tuple(channel_profile(m, files["atlas"], label_df, cfg, spaces) for m in (m1, m2))
    return lab, key, prof, dict(label=lab, run="/".join(skey(key)), n_volumes=n_vol, fwhm_mm=fwhm,
                                r_with_step11_map=r_rep, excluded="")


def spaces_of(st):
    ss = st.get("selection_space")
    return dict(selection=list(ss["anat_common"]) if ss else list(st["anat_common"]),
                analysis=list(st["anat_common"]))


def map_runs(worker, st, jobs, smooth_value, log):
    """worker((label, run key, dataset, cfg, spaces, smoothing)) -> (label, key, profiles or None, row of the
    table) on every run of the selection. Returns ({label: {key: profiles}}, table of the runs); stops when the
    seed map of a whole run is not the one of step 11."""
    cfg = st["cfg"]
    if cfg["UNIT"] != "run":
        raise RuntimeError(f"this analysis needs UNIT = 'run' (selection made with {cfg['UNIT']!r})")
    cbs = {c["label"]: c for c in st["bids_configs"]}
    spaces = spaces_of(st)
    todo = [(lab, key, cbs[lab], cfg, spaces, smooth_value)
            for lab, profs in sorted(st["profiles_by_label"].items()) for key in profs]
    out, rows, t0 = {}, [], time.time()
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("fork")) as ex:
        for i, (lab, key, prof, row) in enumerate(ex.map(worker, todo), 1):
            rows.append(row)
            if prof is not None:
                out.setdefault(lab, {})[key] = prof
            if i % 50 == 0 or i == len(todo):
                log(f"  {i}/{len(todo)} runs ({time.time() - t0:.0f} s)")
    table = pd.DataFrame(rows)
    done = table[table["excluded"] == ""]
    if done.empty:
        raise RuntimeError("no usable run")
    bad = done[~(done["r_with_step11_map"] >= MIN_R_REPRODUCED)]
    if len(bad):
        raise RuntimeError(
            f"the seed map of the whole run differs from the map of step 11 (r < {MIN_R_REPRODUCED}) in "
            f"{len(bad)}/{len(done)} runs, e.g.\n{bad.head(10).to_string(index=False)}\nThe residuals are not those "
            f"of the maps, or the smoothing of step 11 was not {smooth_value!r} (option --smooth, mm).")
    return out, table


def compute_half_profiles(st, jobs=4, smooth="auto", log=print):
    """({label: {run key: (profiles of half 1, profiles of half 2)}}, table of the runs)."""
    return map_runs(_one_run, st, jobs, smooth, log)


# ── the selection, on given profiles ────────────────────────────────────────────────────────────────────────
def selection_chain(cfg, profiles, common, species_of_label, with_criterion=False):
    """Kept run keys {label: [key]} of the last round (and, with_criterion, the target {label: values} of that
    round, NaN outside the values used): same calls, in the same order, as
    run_selection/selection._run_selection (invariance, round 1, round 2, rounds 3..N)."""
    from Statistics.Group_fMRI.run_selection import consensus as fa
    from Statistics.Group_fMRI.run_selection import profiles as sri
    sol = {lab: species_of_label[lab] for lab in profiles}
    fa.SMALL_DATASET_SPLIT = cfg.get("SMALL_DATASET_SPLIT")        # module variable, as set by selection.run_selection
    with contextlib.redirect_stdout(io.StringIO()):
        refs = {lab: fa.species_profile(sri, p, source=cfg["CONSENSUS_SOURCE"], method=cfg["REFERENCE_METHOD"],
                                        k=cfg["K_REF"], value_col=cfg["VALUE_COL"], metric=cfg["METRIC"])
                for lab, p in profiles.items()}
        inv, _, _ = fa.compute_region_invariance(refs, common, value_col=cfg["VALUE_COL"], species_of_label=sol,
                                                 zscore=cfg["ZSCORE"])
        mask = fa.select_invariant_regions(inv, common, mode=cfg["INVARIANCE_MODE"], value=cfg["INVARIANCE_VALUE"])
        first = fa.run_consensus_selection(
            sri, cfg, profiles, common, n_select=cfg["N_SELECT"], leave_one_out=cfg["LEAVE_ONE_OUT"],
            consensus_source=cfg["CONSENSUS_SOURCE"], similarity=cfg["SIMILARITY"], method=cfg["REFERENCE_METHOD"],
            k=cfg["K_REF"], zscore=cfg["ZSCORE"], threshold_abs=cfg["THRESHOLD_ABS"], species_of_label=sol,
            region_mask=mask, value_col=cfg["VALUE_COL"], metric=cfg["METRIC"], output_dir=None)
        crit, first = dict(first["consensus_by_label"]), first["selections"]
        kept, last = dict(first), 1
        if cfg["RUN_ROUND2_SELECTION"]:
            second = fa.run_round2_selection(sri, cfg, profiles, first, common, n_select=cfg["N_SELECT"],
                                             region_mask=mask)
            kept.update(second["selections"])
            crit.update(second["criterion_by_label"])
            last = 2
        if cfg["RUN_ITERATIVE_SELECTION"] and cfg["N_ITERATIVE_ROUNDS"] > last:
            rounds = fa.run_iterative_selection(
                sri, cfg, profiles, common, n_select=cfg["N_SELECT"], start_selections=kept, start_round=last,
                n_rounds=cfg["N_ITERATIVE_ROUNDS"], species_of_label=sol, region_mask=mask)["rounds"]
            if rounds:
                kept = rounds[max(rounds)]["selections"]
                crit.update(rounds[max(rounds)]["consensus_by_label"])
    kept = {lab: [skey(k) for k in keys] for lab, keys in kept.items()}
    if not with_criterion:
        return kept
    return kept, {lab: np.where(np.asarray(mask, bool), np.asarray(crit[lab], float), np.nan) for lab in kept}


def reproduction_check(st):
    """(number of datasets whose saved selection is given back exactly by selection_chain on the saved profiles of
    the whole runs, number of datasets, {label: 'common/kept'} of the others). A difference means that this code
    is not the version that made the selection."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    cfg, ss = st["cfg"], st.get("selection_space") or st
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    again = selection_chain(cfg, ss["profiles_by_label"], list(ss["common"]), st["species_of_label"])
    differ = {}
    for lab, keys in st["selections_final"].items():
        a, b = {skey(k) for k in keys}, set(again.get(lab, []))
        if a != b:
            differ[lab] = f"{len(a & b)}/{len(a)}"
    n = len(st["selections_final"])
    return n - len(differ), n, differ


# ── evaluation ──────────────────────────────────────────────────────────────────────────────────────────────
def signflip_p(x):
    """Exact one-sided sign-flip P of mean(x) > 0."""
    x = np.asarray(x, float)
    null = np.array([np.mean(x * np.array(s)) for s in itertools.product((1.0, -1.0), repeat=len(x))])
    return float(np.mean(null >= x.mean() - 1e-12))


def evaluate(vecs, ds, sp_of_ds, kept, n_draws=1000, seed=SEED):
    """vecs (V1, V2): runs x values of each half; ds: dataset index of every run; sp_of_ds: species of every
    dataset; kept (rows chosen on half 1 {d: rows}, rows chosen on half 2). See the module docstring."""
    from scipy.stats import spearmanr
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import stats as fs
    rng = np.random.default_rng(seed)
    ds, sp_of_ds = np.asarray(ds), np.asarray(sp_of_ds)
    sets = list(np.unique(ds))
    rows = {d: np.flatnonzero(ds == d) for d in sets}
    R = [pd.DataFrame(v.T).corr(min_periods=3).to_numpy() for v in vecs]
    target = [fa4._loso_targets(v, ds, sp_of_ds, sets) for v in vecs]
    nd, nm = len(sets), len(MEASURES)
    other, same, allr = np.zeros((2, nd, nm)), np.zeros((2, nd, nm)), np.zeros((2, nd, nm))
    rnd = np.zeros((2, n_draws, nd, nm))
    stab = np.full(nd, np.nan)
    for j, d in enumerate(sets):
        sc = [[fs.corr(vecs[h][i], target[h][d]) for i in rows[d]] for h in (0, 1)]
        stab[j] = spearmanr(sc[0], sc[1], nan_policy="omit")[0]
        for h in (0, 1):                      # runs chosen on half h, measured on the other half
            t = 1 - h
            other[h, j] = fa4._heldout_measures(R[t], vecs[t], kept[h][d], target[t][d])
            same[h, j] = fa4._heldout_measures(R[h], vecs[h], kept[h][d], target[h][d])
            allr[h, j] = fa4._heldout_measures(R[t], vecs[t], rows[d], target[t][d])
        # one permutation of the runs for both directions: the draws keep the overlap of the two kept groups, without
        # which their spread, hence P, would be too small
        pos = [np.searchsorted(rows[d], kept[h][d]) for h in (0, 1)]
        for k in range(n_draws):
            perm = rng.permutation(rows[d])
            for h in (0, 1):
                rnd[h, k, j] = fa4._heldout_measures(R[1 - h], vecs[1 - h], perm[pos[h]], target[1 - h][d])
    other, same, allr, rnd = other.mean(0), same.mean(0), allr.mean(0), rnd.mean(0)
    base = rnd.mean(0)
    per, glob = [], []
    for j, d in enumerate(sets):
        row = dict(dataset=int(d), species=sp_of_ds[d], n_runs=len(rows[d]), n_kept=len(kept[0][d]),
                   stability=stab[j], runs_kept_by_both_halves=len(set(kept[0][d]) & set(kept[1][d])))
        for m, name in enumerate(MEASURES):
            row.update({f"{name}_all_runs": allr[j, m], f"{name}_random": base[j, m],
                        f"{name}_kept_other_half": other[j, m], f"{name}_kept_same_half": same[j, m],
                        f"{name}_p_random": fs.p_high(rnd[:, j, m], other[j, m])})
        per.append(row)
    for m, name in enumerate(MEASURES):
        gain = other[:, m] - base[:, m]
        circ = same[:, m] - base[:, m]
        by_sp = [np.mean([gain[j] for j, d in enumerate(sets) if sp_of_ds[d] == s]) for s in dict.fromkeys(sp_of_ds)]
        glob.append(dict(measure=name, random=base[:, m].mean(), kept_other_half=other[:, m].mean(),
                         gain_other_half=gain.mean(), gain_same_half_circular=circ.mean(),
                         share_retained=gain.mean() / circ.mean() if circ.mean() > 0 else np.nan,
                         n_datasets_improved=int((gain > 0).sum()), n_datasets=nd,
                         p_random=fs.p_high(rnd[:, :, m].mean(1), other[:, m].mean()),
                         p_species=signflip_p(by_sp), n_species=len(by_sp), p_species_min=0.5 ** len(by_sp)))
    return pd.DataFrame(per), pd.DataFrame(glob)


def kept_by_half(st, half_profiles, log=print):
    """[{label: kept run keys} with the whole selection made on half 1, the same with half 2]."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    cfg = st["cfg"]
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    ss = st.get("selection_space")
    common_sel = list(ss["common"]) if ss else list(st["common"])
    labels, out = sorted(half_profiles), []
    for h in (0, 1):
        t0 = time.time()
        profs = {lab: {k: v[h]["selection"] for k, v in half_profiles[lab].items()} for lab in labels}
        out.append(selection_chain(cfg, profs, common_sel, st["species_of_label"]))
        log(f"  selection on half {h + 1}: " + ", ".join(f"{lab} {len(out[h][lab])}" for lab in labels)
            + f" ({time.time() - t0:.0f} s)")
    return out


def analyse(st, half_profiles, n_draws=1000, log=print):
    """Selection on each half, evaluation on the other. half_profiles: see compute_half_profiles."""
    from Statistics.Group_fMRI.run_selection import consensus as fa
    cfg, sol, common = st["cfg"], st["species_of_label"], list(st["common"])
    labels = sorted(half_profiles)
    ds, vecs, row_of = [], ([], []), {}
    for i, lab in enumerate(labels):
        for key, halves in half_profiles[lab].items():
            row_of[(lab, skey(key))] = len(ds)
            ds.append(i)
            for h in (0, 1):
                v = fa._ordered_common_values(halves[h]["analysis"], common, cfg["VALUE_COL"])
                vecs[h].append(fa._normalize_values(v, cfg["ZSCORE"]))
    kept = [{i: np.array([row_of[(lab, k)] for k in sel[lab]]) for i, lab in enumerate(labels)}
            for sel in kept_by_half(st, half_profiles, log)]
    per, glob = evaluate(tuple(np.vstack(v) for v in vecs), ds, [sol[lab] for lab in labels], kept, n_draws)
    per["dataset"] = [labels[i] for i in per["dataset"]]
    return per, glob


# ── command line ────────────────────────────────────────────────────────────────────────────────────────────
class Lines(list):
    """Printed lines, kept for the report."""

    def __call__(self, s=""):
        print(s, flush=True)
        self.append(str(s))


def load_checked(root, log):
    """(selection root, its state), with the reproduction check written in the report."""
    from Statistics.Group_fMRI.run_selection.selection import load_state
    if root is None:
        from Paper.run_selection.config_ednix import SELECTION_CONFIG
        root = SELECTION_CONFIG["OUTPUT_ROOT"]
    st = load_state(root)
    log(f"selection {root} (state saved {st.get('saved')})")
    n_ok, n_all, differ = reproduction_check(st)
    log(f"  reproduction check: {n_ok}/{n_all} saved selections given back by the selection chain of this script"
        + (f"; DIFFERENT: {differ}" if differ else ""))
    return root, st


def cached(path, tag, recompute, compute, log):
    """compute(), saved in path and read from there when it was made with the same tag."""
    if os.path.isfile(path) and not recompute:
        with open(path, "rb") as f:
            c = pickle.load(f)
        if c["tag"] == tag:
            log(f"  run profiles read from {path}")
            return c["value"]
    value = compute()
    with open(path, "wb") as f:
        pickle.dump(dict(tag=tag, value=value), f, protocol=4)
    return value


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?", help="selection root (default: OUTPUT_ROOT of config_ednix)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--smooth", default="auto", help="smoothSBA of the launchers: 'auto' or mm (default auto)")
    ap.add_argument("--out", help="output folder (default <root>/run_half_selection)")
    ap.add_argument("--recompute", action="store_true", help="recompute the half profiles")
    a = ap.parse_args(argv)
    log = Lines(["run-half validation of the run selection"])
    root, st = load_checked(a.root, log)
    out = a.out or os.path.join(root, "run_half_selection")
    os.makedirs(out, exist_ok=True)
    halves, table = cached(os.path.join(out, "half_profiles.pkl"), dict(saved=st.get("saved"), smooth=a.smooth),
                           a.recompute, lambda: compute_half_profiles(st, a.jobs, a.smooth, log), log)
    excluded = table[table["excluded"] != ""]
    log(f"  {len(table) - len(excluded)}/{len(table)} runs with two halves; lowest r with the step-11 map "
        f"{table['r_with_step11_map'].min():.5f}")
    for r in excluded.itertuples():
        log(f"    excluded: {r.label} {r.run} ({r.excluded})")
    per, glob = analyse(st, halves, a.draws, log)
    log("\nper dataset\n" + per.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    log("\nall datasets\n" + glob.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    with pd.ExcelWriter(os.path.join(out, "run_half_selection.xlsx")) as xw:
        glob.to_excel(xw, sheet_name="all_datasets", index=False)
        per.to_excel(xw, sheet_name="per_dataset", index=False)
        table.to_excel(xw, sheet_name="runs", index=False)
    with open(os.path.join(out, "run_half_selection.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    print(f"\n[saved] {out}")


if __name__ == "__main__":
    main()
