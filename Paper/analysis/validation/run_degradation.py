#!/usr/bin/env python3
"""Does the run selection reject runs that are known to be bad? Randomized degradation experiment.

On real data nobody knows which runs are bad. Here half of the runs of every dataset, drawn at random, are
degraded by a known amount, the WHOLE selection is rerun on the mixed pool, and one counts how many degraded
runs it keeps. The draw is random, so chance is known exactly, and the clean version of every run is available,
so the group profile obtained can be compared with the one the degradation hides.

Degradations of the template-space residual (step 7) of a run, on its uncensored volumes, before the seed map of
step 11 is computed again (same smoothing, seed, mask). v = temporal variance of a voxel:
  noise      white noise, independent between voxels and volumes, added before smoothing; level = added variance / v
  artefact   bursts (sudden, decaying over a few volumes, 10 % of the volumes hit) with one smooth random spatial
             pattern per run, as residual head motion; level = added variance / v of the smoothed data (mean over
             the brain)
  shared     the same bursts with a pattern made of one value per atlas region, IDENTICAL in every species.
             NEGATIVE CONTROL: the selection looks for what the species share and cannot tell such an artefact
             from biology; it is expected to keep these runs. This is the limit of the method, to be reported.
  short      only the first part of the run is kept; level = fraction of the volumes
  empty      the run is replaced by white noise of the same variance, smoothed like the data: no signal at all.
             Smoothing alone correlates the seed with its neighbours in every run of every species, so an empty
             run still resembles the target; mean_score_degraded says how much
  global     one white time course added to the whole brain (global signal: respiration, arousal); level = added
             variance / v of the smoothed data
  none       nothing is changed (check: the labels must then be kept at chance level)

Per degradation and level, over n_draws random draws of the degraded half:
  kept_degraded     share of degraded runs among the kept runs (chance: their share in the pool)
  mean_score_clean, mean_score_degraded   r with the final criterion of the selection, mean over the runs
  auc               probability that a clean run has a better final score than a degraded one (chance 0.5)
  p_random          one-sided, exact randomization: under the null the draw does not change which runs are kept,
                    so the number of degraded runs kept is hypergeometric (n_null Monte-Carlo sums over datasets
                    and draws)
  recovery          r between the group profile (mean of the runs) and the true profile of the dataset = mean of
                    the CLEAN version of the runs that are not in the group; for the kept runs, for random runs of
                    the mixed pool and for random clean runs (oracle), same number of runs
  share_recovered   (kept - random) / (oracle - random): 0 = no better than random runs, 1 = as good as knowing
                    which runs are clean, < 0 = the selection moves away from the true profile

    python Paper/analysis/validation/run_degradation.py                 # selection of config_ednix
    python Paper/analysis/validation/run_degradation.py ROOT --jobs 8   # another selection root
Outputs, in <ROOT>/run_degradation/ (or --out): run_degradation.txt, .xlsx, degraded_profiles.pkl (cache, reused
unless --recompute).
"""
import argparse
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from Paper.analysis.validation import run_half_selection as rh  # noqa: E402

CONDITIONS = (("none", 0.0),
              ("noise", 1.0), ("noise", 4.0), ("noise", 16.0),
              ("artefact", 0.25), ("artefact", 1.0), ("artefact", 4.0),
              ("short", 0.5), ("short", 0.25), ("short", 0.1),
              ("empty", 1.0),
              ("global", 0.25), ("global", 1.0), ("global", 4.0),
              ("shared", 0.25), ("shared", 1.0), ("shared", 4.0))
BURST_FRACTION = 0.10            # volumes hit by a burst
BURST_DECAY = 0.6                # amplitude kept from one volume to the next
PATTERN_FWHM = 0.25              # smoothness of the artefact pattern, fraction of the brain extent
MIN_VOLUMES = 60
MIN_VOLUMES_SHORT = 15
SEED = 0


def _rng(*parts):
    """Generator that depends only on parts (same degradation of a run whatever the order of the runs)."""
    return np.random.default_rng([SEED] + [zlib.crc32(str(p).encode()) for p in parts])


# ── degradations ────────────────────────────────────────────────────────────────────────────────────────────
def burst_course(n, rng):
    """Time course of the bursts: random sign and size at BURST_FRACTION of the volumes, exponential decay;
    mean 0, variance 1."""
    hit = rng.choice(n, max(1, int(round(BURST_FRACTION * n))), replace=False)
    imp = np.zeros(n)
    imp[hit] = rng.choice([-1.0, 1.0], hit.size) * rng.uniform(0.5, 1.5, hit.size)
    c = np.zeros(n)
    for t in range(n):
        c[t] = imp[t] + (BURST_DECAY * c[t - 1] if t else 0.0)
    return (c - c.mean()) / c.std()


def random_pattern(run, rng):
    """Smooth random field over the grid, root mean square 1 in the brain mask."""
    idx = np.argwhere(run["mask"])
    vox = np.sqrt((np.asarray(run["affine"])[:3, :3] ** 2).sum(0))
    extent = float(np.mean((idx.max(0) - idx.min(0) + 1) * vox))
    f = rh.smooth(rng.normal(size=run["mask"].shape).astype(np.float32), run["affine"], PATTERN_FWHM * extent)
    f = f - f[run["mask"]].mean()
    return f / np.sqrt((f[run["mask"]] ** 2).mean())


def region_pattern(run, atlas_path, label_df, level):
    """One value per atlas region, drawn from the NAME of the region: the same in every dataset and species."""
    atl = np.squeeze(nib.load(atlas_path).get_fdata())
    if atl.ndim == 4:
        atl = atl[..., level - 1]
    f = np.zeros(run["mask"].shape)
    for lid, base in zip(label_df["label_id"].astype(int), label_df["base_name"].astype(str)):
        f[atl.astype(int) == lid] = _rng("region", base.lower().strip()).normal()
    m = run["mask"]
    f = np.where(m, f, 0.0)
    return f / np.sqrt((f[m] ** 2).mean())


def degraded_maps(run, fwhm, conditions, key, region_field):
    """{condition: seed map (image)} of one run."""
    n, m, s = run["n"], run["mask"], run["seed"]
    var_smooth = float(run["brain"].var(0).mean())
    brain_shape = run["brain"].shape
    unit, out = {}, {}

    def added(kind):
        """(brain, seed) time series of the degradation at level 1."""
        rng = _rng(kind, *key)
        if kind in ("noise", "empty"):
            g = rng.normal(size=run["data"].shape).astype(np.float32) * run["data"].std(axis=3, keepdims=True)
            g = rh.smooth(g, run["affine"], fwhm)
            return g[m].T.astype(np.float64), g[s].T.astype(np.float64).mean(1)
        if kind == "global":
            c = rng.normal(size=n)
            c = (c - c.mean()) / c.std() * np.sqrt(var_smooth)
            return np.repeat(c[:, None], brain_shape[1], axis=1), c
        f = random_pattern(run, rng) if kind == "artefact" else region_field
        c = burst_course(n, rng) * np.sqrt(var_smooth)
        return np.outer(c, f[m]), c * f[s].mean()

    for kind, level in conditions:
        brain, ts = run["brain"], run["ts"]
        if kind == "short":
            k = max(MIN_VOLUMES_SHORT, int(round(level * n)))
            brain, ts = brain[:k], ts[:k]
        elif kind == "empty":
            brain, ts = added(kind)
        elif kind != "none":
            if kind not in unit:
                unit[kind] = added(kind)
            brain, ts = (x + np.sqrt(level) * a for x, a in zip((brain, ts), unit[kind]))
        out[(kind, level)] = rh.map_image(rh.seed_map(brain, ts), m, run["affine"])
    return out


def _one_run(job):
    from Statistics.Group_fMRI.run_selection import profiles as sri
    lab, key, cb, cfg, spaces, smooth_value = job
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    files = rh.run_files(cb["bids_dir"], key)
    fwhm = rh.sba_fwhm(smooth_value, files, cb)
    row = dict(label=lab, run="/".join(rh.skey(key)))
    try:
        run = rh.read_run(files, fwhm, MIN_VOLUMES)
    except ValueError as e:
        return lab, key, None, dict(row, excluded=str(e))
    label_df = rh.read_labels(cb)
    maps = degraded_maps(run, fwhm, CONDITIONS, (lab,) + rh.skey(key),
                         region_pattern(run, files["atlas"], label_df, cfg["ATLAS_LEVEL"]))
    prof = {c: rh.channel_profile(img, files["atlas"], label_df, cfg, spaces) for c, img in maps.items()}
    return lab, key, prof, dict(row, n_volumes=run["n"], fwhm_mm=fwhm, r_with_step11_map=run["r_rep"], excluded="")


# ── experiment ──────────────────────────────────────────────────────────────────────────────────────────────
def draw_degraded(profiles, rng):
    """{label: set of run keys}: half of the runs of every dataset, at random."""
    return {lab: {list(p)[i] for i in rng.choice(len(p), len(p) // 2, replace=False)} for lab, p in profiles.items()}


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 2 else np.nan


def one_draw(st, profiles, condition, draw, n_random=200):
    """Selection on the pool where the runs of draw `draw` are degraded; one row per dataset."""
    from scipy.stats import rankdata
    from Statistics.Group_fMRI.run_selection import consensus as fa
    from Statistics.Group_fMRI.run_selection import profiles as sri
    cfg, clean = st["cfg"], ("none", 0.0)
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    ss = st.get("selection_space") or st
    bad = draw_degraded(profiles, _rng("draw", draw))             # same draw for every degradation
    rng = _rng("random runs", draw)

    def vec(p, space, common):
        return fa._normalize_values(fa._ordered_common_values(p[space], common, cfg["VALUE_COL"]), cfg["ZSCORE"])

    mixed = {lab: {k: v[condition if k in bad[lab] else clean] for k, v in p.items()} for lab, p in profiles.items()}
    kept, target = rh.selection_chain(cfg, {lab: {k: v["selection"] for k, v in p.items()} for lab, p in mixed.items()},
                                      list(ss["common"]), st["species_of_label"], with_criterion=True)
    rows = []
    for lab, p in mixed.items():
        keys = list(p)
        is_bad = np.array([k in bad[lab] for k in keys])
        in_kept = np.array([rh.skey(k) in set(kept[lab]) for k in keys])
        score = np.array([_corr(vec(p[k], "selection", list(ss["common"])), target[lab]) for k in keys])
        rk = rankdata(np.nan_to_num(score, nan=-2.0))
        n0, n1 = int((~is_bad).sum()), int(is_bad.sum())
        auc = (rk[~is_bad].sum() - n0 * (n0 + 1) / 2) / (n0 * n1)
        V = np.vstack([vec(p[k], "analysis", list(st["common"])) for k in keys])
        T = np.vstack([vec(profiles[lab][k][clean], "analysis", list(st["common"])) for k in keys])
        n_keep = int(in_kept.sum())

        def recovery(group):
            rest = np.setdiff1d(np.arange(len(keys)), group)
            return _corr(np.nanmean(V[group], axis=0), np.nanmean(T[rest], axis=0))

        good = np.flatnonzero(~is_bad)
        rnd = [recovery(rng.choice(len(keys), n_keep, replace=False)) for _ in range(n_random)]
        orc = [recovery(rng.choice(good, min(n_keep, good.size), replace=False)) for _ in range(n_random)]
        rows.append(dict(degradation=condition[0], level=condition[1], draw=draw, dataset=lab,
                         species=st["species_of_label"][lab], n_runs=len(keys), n_degraded=n1, n_kept=n_keep,
                         n_kept_degraded=int((in_kept & is_bad).sum()), auc=auc,
                         mean_score_clean=float(np.nanmean(score[~is_bad])),
                         mean_score_degraded=float(np.nanmean(score[is_bad])),
                         recovery_kept=recovery(np.flatnonzero(in_kept)), recovery_random=float(np.nanmean(rnd)),
                         recovery_oracle=float(np.nanmean(orc))))
    return rows


_JOB = {}


def _draw_worker(args):
    return one_draw(_JOB["st"], _JOB["profiles"], *args)


def experiment(st, profiles, n_draws=20, jobs=4, log=print):
    """Every condition x draw. profiles {label: {key: {condition: {space: profile}}}}."""
    _JOB.update(st=st, profiles=profiles)
    todo = [(c, d) for c in CONDITIONS for d in range(n_draws)]
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("fork")) as ex:
        for i, r in enumerate(ex.map(_draw_worker, todo), 1):
            rows += r
            if i % n_draws == 0:
                log(f"  {todo[i - 1][0][0]} {todo[i - 1][0][1]:g} done ({i}/{len(todo)} selections, "
                    f"{time.time() - t0:.0f} s)")
    return pd.DataFrame(rows)


def _summary(g, n_null, rng):
    lo = np.zeros(n_null)
    for r in g.itertuples():
        lo += rng.hypergeometric(r.n_degraded, r.n_runs - r.n_degraded, r.n_kept, n_null) / r.n_kept
    share = g["n_kept_degraded"] / g["n_kept"]
    m = g[["recovery_kept", "recovery_random", "recovery_oracle"]].mean()
    room = m["recovery_oracle"] - m["recovery_random"]
    return pd.Series(dict(
        kept_degraded=share.mean(), chance=(g["n_degraded"] / g["n_runs"]).mean(), auc=g["auc"].mean(),
        mean_score_clean=g["mean_score_clean"].mean(), mean_score_degraded=g["mean_score_degraded"].mean(),
        p_random=float((1 + np.sum(lo <= share.sum() + 1e-9)) / (n_null + 1)), **m,
        share_recovered=(m["recovery_kept"] - m["recovery_random"]) / room if room > 0.01 else np.nan))


def summarize(rows, n_null=9999):
    """(all datasets, per dataset): one line per degradation and level."""
    rng = np.random.default_rng(SEED)

    def table(by):
        out = [dict(zip(by, k)) | _summary(g, n_null, rng).to_dict() for k, g in rows.groupby(by, sort=False)]
        return pd.DataFrame(out)

    return table(["degradation", "level"]), table(["degradation", "level", "dataset"])


# ── command line ────────────────────────────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?", help="selection root (default: OUTPUT_ROOT of config_ednix)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--draws", type=int, default=20)
    ap.add_argument("--smooth", default="auto", help="smoothSBA of the launchers: 'auto' or mm (default auto)")
    ap.add_argument("--out", help="output folder (default <root>/run_degradation)")
    ap.add_argument("--recompute", action="store_true", help="recompute the profiles of the degraded runs")
    a = ap.parse_args(argv)
    log = rh.Lines(["randomized degradation test of the run selection"])
    root, st = rh.load_checked(a.root, log)
    out = a.out or os.path.join(root, "run_degradation")
    os.makedirs(out, exist_ok=True)
    tag = dict(saved=st.get("saved"), smooth=a.smooth, conditions=CONDITIONS)
    profiles, table = rh.cached(os.path.join(out, "degraded_profiles.pkl"), tag, a.recompute,
                                lambda: rh.map_runs(_one_run, st, a.jobs, a.smooth, log), log)
    for r in table[table["excluded"] != ""].itertuples():
        log(f"    excluded: {r.label} {r.run} ({r.excluded})")
    rows = experiment(st, profiles, a.draws, a.jobs, log)
    glob, per = summarize(rows)
    log("\nall datasets (kept_degraded below chance = degraded runs rejected; 'shared' = negative control)\n"
        + glob.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    log("\nper dataset\n" + per.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    with pd.ExcelWriter(os.path.join(out, "run_degradation.xlsx")) as xw:
        glob.to_excel(xw, sheet_name="all_datasets", index=False)
        per.to_excel(xw, sheet_name="per_dataset", index=False)
        rows.to_excel(xw, sheet_name="draws", index=False)
        table.to_excel(xw, sheet_name="runs", index=False)
    with open(os.path.join(out, "run_degradation.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    print(f"\n[saved] {out}")


if __name__ == "__main__":
    main()
