#!/usr/bin/env python3
"""How much does the run selection depend on the seed?

The selection of the paper scores the retrosplenial (RSC) seed map of every run. Here the same selection is made
with each seed that step 11 already computed (RSC, PMC, PFC, Thalamus, and V1 as a sensory control), on the same
runs, and the kept runs are compared. Nothing is recomputed in the pipeline: seed maps are read from Stats/SBA,
and the maps of the two temporal halves of each run come from the residuals (as in run_half_selection.py).

A. DEPENDENCE ON THE SEED (the question). For every pair of seeds, on the datasets that have both:
  overlap           runs kept by both seeds / runs kept; chance = runs kept / runs of the dataset;
                    P = exact randomization (hypergeometric within dataset, Monte-Carlo sum over datasets)
  overlap_excess    (overlap - chance) / (1 - chance): 0 = chance, 1 = same runs
  score_rho         Spearman correlation of the final scores of the runs, mean over datasets
  Two seeds of one run share its noise, which inflates both. The same measures are therefore made ACROSS HALVES:
  seed A on half 1 against seed B on half 2, and the reverse. A seed against ITSELF across halves is the ceiling:
  the best agreement that the noise of the data allows. ratio_to_ceiling = excess of the pair / geometric mean of
  the excess of the two seeds with themselves: about 1 = the choice of the seed does not matter, about 0 = each
  seed selects its own runs. It is left empty when a ceiling is below MIN_CEILING (nothing to compare with).
  transfer          runs kept with seed A on one half, measured on the map of seed B on the other half, against
                    random runs of the same number (rel, conv: see run_half_selection.py).

B. PER SEED, for reading A (not a ranking: the seeds differ in size, and a larger seed is less noisy)
  reliability       r between the regional profiles of the two halves of a run, median over runs, then datasets
  n_voxels          voxels of the seed used by step 11
  r_other_species   r between the group profile of a dataset and the median profile of the other species, all runs
                    and kept runs. A biological result: choosing the seed on it would be circular.
This script does not say which seed is the best one; that needs seeds of equal size, whatever they show.

The regions that contain a seed are removed from every profile that is measured (transfer, B), the
same ones for all seeds. The selection itself is that of the paper (region of the seed kept);
--drop-seed-regions removes them there too, to check that the agreement does not come from these regions.

--no-distance  proximity control. Correlation falls with distance to the seed in every brain, with or without a
network, so profiles can agree because of proximity alone. Here the trend of every profile with the log distance
of the regions to its seed is removed (per channel, per run; regions of the seeds removed) before the selection and
every measure. Table D then says how many runs of the paper selection are still kept: near chance, the paper
selection mostly ranks the runs on their fall-off with distance (smoothness of the data) and not on their pattern.
V1 has the same fall-off and serves as control.

    python Paper/analysis/validation/run_seed_dependence.py                 # selection of config_ednix
    python Paper/analysis/validation/run_seed_dependence.py ROOT --jobs 8   # another selection root
Outputs, in <ROOT>/run_seed_dependence/ (or --out): run_seed_dependence.txt, .xlsx, seed_profiles.pkl (cache).
"""
import argparse
import glob
import itertools
import os
import re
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

from Paper.analysis.validation import run_half_selection as rh  # noqa: E402

# folder of Stats/SBA, compared as lower case with every other character replaced by '_'
SEED_PATTERNS = {"RSC": r"ba_26_29_30(_.*)?", "PMC": r"(.*_)?pmc", "PFC": r"(.*_)?pfc",
                 "Thalamus": r"thalamus(_.*)?", "V1": r"ba_17(_.*)?|(.*_)?v1"}
MAIN = "RSC"
MIN_CEILING = 0.10
PARTS = ("whole", "half1", "half2")
SEED = 0


# ── seeds on disk ───────────────────────────────────────────────────────────────────────────────────────────
def find_seeds(bids_dir):
    """{seed: folder name} for one dataset. Left / right folders are ignored; two matches stop the script."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    tail = ("func", "templates", "EDNiX", "Stats", "SBA", "*")
    names = {os.path.basename(d) for mid in (("ses-*",), ()) for d in
             glob.glob(os.path.join(bids_dir, "sub-*", *mid, *tail)) if os.path.isdir(d)}
    names = {n for n in names if not re.match(r"[LR]_", n)}
    out = {}
    for role, pat in SEED_PATTERNS.items():
        hit = sorted(n for n in names if re.fullmatch(pat, sri._name_key(n)))
        if len(hit) > 1:
            raise RuntimeError(f"{bids_dir}: several folders for the seed {role}: {hit}")
        if hit:
            out[role] = hit[0]
    return out


def seed_parents(st, seeds):
    """(regions of the atlas level of the profiles that contain a seed in at least one dataset, table)."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    rows = []
    for cb in st["bids_configs"]:
        atlas = sri.pick_representative_atlas_volume(cb["bids_dir"])
        labels = rh.read_labels(cb)
        for role, name in seeds.get(cb["label"], {}).items():
            r = sri.find_seed_parent_region(atlas, labels, name, st["cfg"]["ATLAS_LEVEL"])
            rows.append(dict(dataset=cb["label"], seed=role, folder=name, region=r["parent"], share=r["share"],
                             problem=r["reason"]))
    t = pd.DataFrame(rows)
    lost = t[t["region"].isna()]
    if len(lost):
        raise RuntimeError("region of the seed not found in the atlas:\n" + lost.to_string(index=False))
    return sorted(set(t["region"])), t


def region_distance(atlas_path, label_df, seed_name, level):
    """{region (lower case): mean distance (mm) of its voxels to the nearest voxel of the seed}, both sides."""
    from scipy.ndimage import distance_transform_edt
    from Statistics.Group_fMRI.run_selection import profiles as sri
    img = nib.load(atlas_path)
    a = np.rint(np.squeeze(img.get_fdata())).astype(int)
    a = a[..., None] if a.ndim == 3 else a
    ids = label_df.loc[label_df["base_name"].map(sri._name_key) == sri._name_key(seed_name), "label_id"].astype(int)
    seed = np.isin(a, ids).any(-1)
    if not seed.any():
        raise RuntimeError(f"{atlas_path}: seed {seed_name} not painted")
    d = distance_transform_edt(~seed, sampling=np.sqrt((img.affine[:3, :3] ** 2).sum(0)))
    lev = a[..., 0] if a.shape[-1] == 1 else a[..., level - 1]
    of = label_df.assign(_b=label_df["base_name"].astype(str).str.lower().str.strip()).groupby("_b")["label_id"]
    return {b: float(d[m].mean()) for b, i in of for m in [np.isin(lev, i.astype(int))] if m.any()}


def remove_distance(p, dist, regions, vcol):
    """Profile without its linear trend with log(distance to the seed), fitted per channel over `regions`, then
    standardised over them as every profile of the selection."""
    p = p.copy()
    names = p["base_name"].astype(str).str.lower().str.strip()
    chan = p["tail_channel"] if "tail_channel" in p else pd.Series("", index=p.index)
    base = names.str.rpartition("|")[0] if "tail_channel" in p else names
    x = np.log(base.map(dist).astype(float).to_numpy())
    v, wanted, out = p[vcol].to_numpy(float), base.isin(regions).to_numpy(), np.full(len(p), np.nan)
    for ch in chan.unique():
        m = (chan == ch).to_numpy() & wanted & np.isfinite(x) & np.isfinite(v)
        first = m & ~pd.Series(np.where(m, names, None)).duplicated().to_numpy()       # one value per region
        if first.sum() < 4:
            continue
        slope, cut = np.polyfit(x[first], v[first], 1)
        e = v - cut - slope * x
        out[m] = e[m] / e[first].std()
    p[vcol] = out
    return p


def profiles_without_distance(st, prof, seeds, regions):
    cbs, vcol = {c["label"]: c for c in st["bids_configs"]}, st["cfg"]["VALUE_COL"]
    from Statistics.Group_fMRI.run_selection import profiles as sri
    out = {}
    for lab, runs in prof.items():
        cb = cbs[lab]
        atlas, labels = sri.pick_representative_atlas_volume(cb["bids_dir"]), rh.read_labels(cb)
        dist = {s: region_distance(atlas, labels, n, st["cfg"]["ATLAS_LEVEL"]) for s, n in seeds[lab].items()}
        out[lab] = {k: {s: {part: {"analysis": remove_distance(sp["analysis"], dist[s], regions, vcol)}
                            for part, sp in parts.items()} for s, parts in v.items()} for k, v in runs.items()}
    return out


# ── profiles of every run, seed and half ────────────────────────────────────────────────────────────────────
def _one_run(job):
    """Profiles {seed: {part: {space: profile}}} of one run, and one row per seed."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    lab, key, cb, cfg, spaces, smooth_value, seeds = job
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    label_df, prof, rows, run = rh.read_labels(cb), {}, [], None
    for role in sorted(seeds, key=lambda r: r != MAIN):               # RSC first
        row = dict(label=lab, run="/".join(rh.skey(key[:3])), seed=role, excluded="", r_with_step11_map=np.nan)
        rows.append(row)
        try:
            files = rh.run_files(cb["bids_dir"], tuple(key[:3]) + (seeds[role],))
            if run is None:
                run = rh.read_run(files, rh.sba_fwhm(smooth_value, files, cb), 2 * rh.MIN_VOLUMES_PER_HALF)
            seed = np.squeeze(nib.load(files["seed"]).get_fdata()) > 0
            if not seed.any():
                raise ValueError("empty seed")
        except (FileNotFoundError, ValueError) as e:
            row["excluded"] = str(e)
            continue
        ts = run["smoothed"][seed].T.astype(np.float64).mean(1)
        cut, m = run["n"] // 2, run["mask"]
        maps = {p: rh.map_image(rh.seed_map(run["brain"][s], ts[s]), m, run["affine"])
                for p, s in zip(PARTS, (slice(None), slice(0, cut), slice(cut, None)))}
        ref, mine = np.squeeze(nib.load(files["map"]).get_fdata())[m], maps["whole"].get_fdata()[m]
        ok = np.isfinite(ref) & (ref != 0)
        row.update(r_with_step11_map=float(np.corrcoef(ref[ok], mine[ok])[0, 1]) if ok.sum() > 2 else np.nan,
                   n_voxels=int(seed.sum()))
        prof[role] = {p: rh.channel_profile(img, files["atlas"], label_df, cfg, spaces) for p, img in maps.items()}
    return lab, key, prof, rows


def compute_profiles(st, seeds, spaces, jobs, smooth_value, log):
    """({label: {run key: {seed: {part: {space: profile}}}}}, one row per run and seed). A run stays only if it
    has every seed of its dataset, so that all seeds choose among the same runs."""
    cbs = {c["label"]: c for c in st["bids_configs"]}
    todo = [(lab, key, cbs[lab], st["cfg"], spaces, smooth_value, seeds[lab])
            for lab, p in sorted(st["profiles_by_label"].items()) for key in p]
    out, rows, t0 = {}, [], time.time()
    with ProcessPoolExecutor(max_workers=jobs, mp_context=mp.get_context("fork")) as ex:
        for i, (lab, key, prof, r) in enumerate(ex.map(_one_run, todo), 1):
            rows += r
            if set(prof) == set(seeds[lab]):
                out.setdefault(lab, {})[key] = prof
            if i % 50 == 0 or i == len(todo):
                log(f"  {i}/{len(todo)} runs ({time.time() - t0:.0f} s)")
    table = pd.DataFrame(rows)
    done = table[table["excluded"] == ""]
    bad = done[~(done["r_with_step11_map"] >= rh.MIN_R_REPRODUCED)]
    if done.empty or len(bad):
        raise RuntimeError(f"{len(bad)}/{len(done)} seed maps differ from those of step 11 (r < "
                           f"{rh.MIN_R_REPRODUCED}): residuals of another run of the pipeline, or smoothing not "
                           f"{smooth_value!r} (--smooth, mm)\n{bad.head(10).to_string(index=False)}")
    return out, table


# ── selections ──────────────────────────────────────────────────────────────────────────────────────────────
class Selections:
    """Selection of the paper with one seed on one part of the runs, for a set of datasets (cached)."""

    def __init__(self, st, prof, space):
        ss = st.get("selection_space") or st
        self.cfg, self.sol, self.prof, self.space, self.done = st["cfg"], st["species_of_label"], prof, space, {}
        self.common = list(ss["common"]) if space == "selection" else list(st["seed_common"])

    def get(self, seed, part, labels):
        """({label: rows of the kept runs}, {label: final score of every run})."""
        from Statistics.Group_fMRI.run_selection import consensus as fa
        tag = (seed, part, tuple(labels))
        if tag not in self.done:
            P = {lab: {k: v[seed][part][self.space] for k, v in self.prof[lab].items()} for lab in labels}
            kept, crit = rh.selection_chain(self.cfg, P, self.common, self.sol, with_criterion=True)
            rows, score = {}, {}
            for lab in labels:
                keys = [rh.skey(k) for k in P[lab]]
                rows[lab] = np.array(sorted(keys.index(k) for k in kept[lab]))
                score[lab] = np.array([_corr(fa._normalize_values(fa._ordered_common_values(
                    p, self.common, self.cfg["VALUE_COL"]), self.cfg["ZSCORE"]), crit[lab]) for p in P[lab].values()])
            self.done[tag] = rows, score
        return self.done[tag]


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 2 else np.nan


def agreement(a, b, n_null, rng):
    """One comparison of two selections a, b = (kept rows, scores), {label: ...}. (per dataset, summary)."""
    from scipy.stats import spearmanr
    rows, null = [], np.zeros(n_null)
    for lab in a[0]:
        n, ka, kb = len(a[1][lab]), len(a[0][lab]), len(b[0][lab])
        both, k = len(np.intersect1d(a[0][lab], b[0][lab])), min(ka, kb)
        chance = max(ka, kb) / n
        null += rng.hypergeometric(ka, n - ka, kb, n_null) / k
        rows.append(dict(dataset=lab, n_runs=n, n_kept=k, n_both=both, overlap=both / k, chance=chance,
                         score_rho=float(spearmanr(a[1][lab], b[1][lab], nan_policy="omit")[0])))
    t = pd.DataFrame(rows)
    ov, ch = t["overlap"].mean(), t["chance"].mean()
    return t, dict(n_datasets=len(t), overlap=ov, chance=ch, overlap_excess=(ov - ch) / (1 - ch) if ch < 1 else np.nan,
                   p_random=float((1 + np.sum(null >= t["overlap"].sum() - 1e-9)) / (n_null + 1)),
                   score_rho=t["score_rho"].mean())


def dependence(sel, seeds, labels_of, n_null=9999):
    """Tables of the pairs of seeds (whole runs; across halves) and of the datasets."""
    rng, glob_, per = np.random.default_rng(SEED), [], []

    def across(a, b, labels):
        out = []
        for p, q in (("half1", "half2"), ("half2", "half1")):
            t, s = agreement(sel.get(a, p, labels), sel.get(b, q, labels), n_null, rng)
            per.append(t.assign(seed_a=a, seed_b=b, comparison=f"{p} / {q}"))
            out.append(s)
        d = {k: np.mean([o[k] for o in out]) for k in out[0]}
        d["p_random"] = min(1.0, 2 * min(o["p_random"] for o in out))         # two directions (Bonferroni)
        return d

    for a, b in itertools.combinations_with_replacement(seeds, 2):
        labels = [lab for lab in labels_of[a] if lab in labels_of[b]]
        row = dict(seed_a=a, seed_b=b)
        if a != b:
            t, s = agreement(sel.get(a, "whole", labels), sel.get(b, "whole", labels), n_null, rng)
            per.append(t.assign(seed_a=a, seed_b=b, comparison="whole runs"))
            row.update({f"whole_{k}": v for k, v in s.items() if k != "n_datasets"})
        x = across(a, b, labels)
        row.update(n_datasets=int(x.pop("n_datasets")), **{f"halves_{k}": v for k, v in x.items()})
        if a != b:
            ca, cb = (across(s, s, labels)["overlap_excess"] for s in (a, b))
            row["ceiling_excess"] = np.sqrt(ca * cb) if min(ca, cb) >= MIN_CEILING else np.nan
            row["ratio_to_ceiling"] = row["halves_overlap_excess"] / row["ceiling_excess"]
        glob_.append(row)
    per = pd.concat(per, ignore_index=True).drop_duplicates(["seed_a", "seed_b", "comparison", "dataset"])
    return pd.DataFrame(glob_), per


def values(st, prof, lab, seed, part):
    """Runs x values of one dataset, regions of the seeds removed."""
    from Statistics.Group_fMRI.run_selection import consensus as fa
    cfg, common = st["cfg"], list(st["seed_common"])
    return np.vstack([fa._normalize_values(fa._ordered_common_values(v[seed][part]["analysis"], common,
                                                                     cfg["VALUE_COL"]), cfg["ZSCORE"])
                      for v in prof[lab].values()])


def transfer(st, prof, sel, seeds, labels_of, n_draws):
    """Runs kept with seed A on one half, measured on seed B on the other half."""
    out = []
    for a, b in itertools.product(seeds, repeat=2):
        labels = [lab for lab in labels_of[a] if lab in labels_of[b]]
        n = [len(prof[lab]) for lab in labels]
        start, ds = np.r_[0, np.cumsum(n)], np.repeat(np.arange(len(labels)), n)
        vecs = tuple(np.vstack([values(st, prof, lab, b, p) for lab in labels]) for p in PARTS[1:])
        kept = tuple({i: start[i] + sel.get(a, p, labels)[0][lab] for i, lab in enumerate(labels)} for p in PARTS[1:])
        _, g = rh.evaluate(vecs, ds, [st["species_of_label"][lab] for lab in labels], kept, n_draws)
        out.append(g[["measure", "random", "kept_other_half", "gain_other_half", "n_datasets_improved", "n_datasets",
                      "p_random", "p_species", "n_species"]].assign(selected_with=a, measured_on=b))
    t = pd.concat(out, ignore_index=True)
    return t[["selected_with", "measured_on"] + [c for c in t if c not in ("selected_with", "measured_on")]]


# ── one line per seed and dataset ───────────────────────────────────────────────────────────────────────────
def per_seed(st, prof, table, sel, seeds, labels_of):
    from Paper.analysis.fig4_maps import analyses as fa4
    from Paper.analysis.fig4_maps import stats as fs
    rows = []
    for s in seeds:
        labels = labels_of[s]
        V = [values(st, prof, lab, s, "whole") for lab in labels]
        ds, sp = np.repeat(np.arange(len(V)), [len(v) for v in V]), np.array([st["species_of_label"][x] for x in labels])
        target, kept = fa4._loso_targets(np.vstack(V), ds, sp, list(range(len(V)))), sel.get(s, "whole", labels)[0]
        for i, lab in enumerate(labels):
            h1, h2 = (values(st, prof, lab, s, p) for p in PARTS[1:])
            t = table[(table["label"] == lab) & (table["seed"] == s) & (table["excluded"] == "")]
            rows.append(dict(seed=s, dataset=lab, species=sp[i], n_runs=len(V[i]), n_voxels=t["n_voxels"].median(),
                             reliability=np.nanmedian([_corr(x, y) for x, y in zip(h1, h2)]),
                             r_other_species_all_runs=fs.corr(np.nanmean(V[i], 0), target[i]),
                             r_other_species_kept_runs=fs.corr(np.nanmean(V[i][kept[lab]], 0), target[i])))
    return pd.DataFrame(rows)


# ── command line ────────────────────────────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?", help="selection root (default: OUTPUT_ROOT of config_ednix)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--smooth", default="auto", help="smoothSBA of the launchers: 'auto' or mm (default auto)")
    ap.add_argument("--drop-seed-regions", action="store_true", help="select without the regions of the seeds")
    ap.add_argument("--no-distance", action="store_true",
                    help="remove the trend with the distance to the seed (implies --drop-seed-regions)")
    ap.add_argument("--out", help="output folder (default <root>/run_seed_dependence)")
    ap.add_argument("--recompute", action="store_true", help="recompute the profiles")
    a = ap.parse_args(argv)
    from Statistics.Group_fMRI.run_selection import profiles as sri
    log = rh.Lines(["dependence of the run selection on the seed"])
    root, st = rh.load_checked(a.root, log)
    if st["cfg"]["UNIT"] != "run":
        raise RuntimeError(f"this analysis needs UNIT = 'run' (selection made with {st['cfg']['UNIT']!r})")
    out = a.out or os.path.join(root, "run_seed_dependence")
    os.makedirs(out, exist_ok=True)

    seeds = {c["label"]: find_seeds(c["bids_dir"]) for c in st["bids_configs"] if c["label"] in st["profiles_by_label"]}
    for lab, s in seeds.items():
        absent = [r for r in SEED_PATTERNS if r not in s]
        log(f"  {lab}: " + ", ".join(f"{r} = {n}" for r, n in s.items()) + (f"; ABSENT: {absent}" if absent else ""))
        if MAIN not in s:
            raise RuntimeError(f"{lab}: no {MAIN} seed map")
    parents, parent_table = seed_parents(st, seeds)
    spaces = rh.spaces_of(st)
    spaces["analysis"] = [r for r in spaces["selection"] if str(r).lower().strip() not in parents]
    log(f"  regions of the seeds, not measured: {parents}; {len(spaces['analysis'])} regions left")
    if len(spaces["analysis"]) < 4:
        raise RuntimeError("too few regions left once those of the seeds are removed")
    st["seed_common"] = (spaces["analysis"] if st["cfg"]["PROFILE_METHOD"] == "median_r" else
                         sri.channel_names(spaces["analysis"], st["cfg"]["PROFILE_METHOD"], st["cfg"]["TAIL_Q"]))
    prof, table = rh.cached(os.path.join(out, "seed_profiles.pkl"),
                            dict(saved=st.get("saved"), smooth=a.smooth, seeds=seeds, spaces=spaces), a.recompute,
                            lambda: compute_profiles(st, seeds, spaces, a.jobs, a.smooth, log), log)
    sri.set_profile_method(st["cfg"]["PROFILE_METHOD"], st["cfg"]["TAIL_Q"], keep_sketch=False)
    for r in table[table["excluded"] != ""].itertuples():
        log(f"    excluded: {r.label} {r.run} {r.seed} ({r.excluded})")
    lost = sorted(set(seeds) - set(prof))
    if lost:
        log(f"  [WARN] no run with every seed in {lost}: dataset(s) left out")
    labels_of = {s: [lab for lab in sorted(prof) if s in seeds[lab]] for s in SEED_PATTERNS}
    used = [s for s in SEED_PATTERNS if len({st["species_of_label"][lab] for lab in labels_of[s]}) >= 3]
    log(f"  seeds compared (at least 3 species): {used}; "
        + ", ".join(f"{lab} {len(p)}" for lab, p in prof.items()) + " runs")

    drop, paper = a.drop_seed_regions or a.no_distance, Selections(st, prof, "selection")
    if a.no_distance:
        prof = profiles_without_distance(st, prof, seeds, [str(x).lower().strip() for x in spaces["analysis"]])
        log("  trend of the profiles with the distance to the seed REMOVED")
    sel = Selections(st, prof, "analysis") if drop else paper
    log(f"  regions of the seeds {'removed from' if drop else 'kept in'} the selection")
    pairs, per = dependence(sel, used, labels_of)
    trans = transfer(st, prof, sel, used, labels_of, a.draws)
    each = per_seed(st, prof, table, sel, used, labels_of)
    b = each.groupby("seed", sort=False).agg(
        datasets=("dataset", "size"), n_voxels=("n_voxels", "median"), reliability=("reliability", "median"),
        r_other_species_all_runs=("r_other_species_all_runs", "median"),
        r_other_species_kept_runs=("r_other_species_kept_runs", "median")).reset_index()

    def show(title, t):
        log(f"\n{title}\n" + t.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

    show("A. DEPENDENCE ON THE SEED: overlap of the kept runs and correlation of the scores", pairs)
    show("A. transfer: selected with one seed on one half, measured on another seed on the other half", trans)
    show("B. per seed, median over the datasets (not a ranking of the seeds)", b)
    sheets = [("A_pairs", pairs), ("A_transfer", trans), ("A_per_dataset", per), ("B_per_seed", each)]
    if drop:
        rng, kept = np.random.default_rng(SEED), []
        for s in used:
            kept.append(dict(seed=s, **agreement(paper.get(s, "whole", labels_of[s]), sel.get(s, "whole", labels_of[s]),
                                                 9999, rng)[1]))
        show("D. runs of the selection as in the paper that this selection also keeps", pd.DataFrame(kept))
        sheets.append(("D_vs_paper_selection", pd.DataFrame(kept)))
    name = "run_seed_dependence" + ("_no_distance" if a.no_distance else "_no_seed_regions" if drop else "")
    with pd.ExcelWriter(os.path.join(out, name + ".xlsx")) as xw:
        for sheet, t in sheets + [("seed_regions", parent_table), ("runs", table)]:
            t.to_excel(xw, sheet_name=sheet, index=False)
    with open(os.path.join(out, name + ".txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    print(f"\n[saved] {out}")


if __name__ == "__main__":
    main()
