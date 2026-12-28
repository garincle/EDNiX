#!/usr/bin/env python3
"""Can a few connections of the region x region matrix find the runs kept by the run selection?

The runs kept by the leave-one-species-out (LOSO) selection on the seed maps are the reference. The question is
whether the correlation matrix of each run (step 10, atlas level of the selection) finds the same runs, and with how
few connections. Rules fixed on 2026-12-28, before any result:

  reference     the selection (same functions, same settings as the saved state given on the command line) is made AGAIN
                in Python on the seed maps now on disk, so that seed maps and matrices come from the same processing.
                Its agreement with the saved selection is reported. Nothing of the saved selection is modified.
  runs          a run is used when its seed map and its matrix come from the same residual, are both newer than it,
                were made since --since, and have not changed for --quiet hours
  connections   regions common to all species: one value per pair of regions (mean Fisher z of its hemispheric versions)
                and one left-right value per region. The mean of all connections of the run is removed, so that the
                general level of correlation does not count.
  within        runs are only compared inside their dataset (ranks), so that sites cannot be learned
  ranking       weight of a connection = Spearman correlation, across the runs of a dataset, with the score of the run in
                the selection; mean over the datasets of a species, then over species
  score         mean of the k connections of largest |weight| (ranked values, sign of the weight), k = 1..MAX_K
  test          one species left out at a time: weights come from the other species, and the scores they are fitted on
                come from a selection made without the species left out. Then the best-scored runs of the species left
                out are compared with its reference runs (as many runs in both).
  recovery      (shared runs - expected by chance) / (runs kept - expected by chance): 0 = chance, 1 = same runs
  number        smallest k whose mean recovery over species is within one standard error of the best k
  P             one-sided; runs shuffled inside every dataset, whole procedure done again (choice of k included)
Everything is done with all connections and without those of the region that contains the seed, whose row of the matrix
is close to the seed map itself. Comparison: one connection (left-right somatosensory), and all connections together.

Finding the reference runs shows resemblance, not quality: the seed maps of the runs chosen this way still have to be
judged on data not used to choose them (run_network_contrast.py).

    python run_matrix_criterion.py STATE_ROOT --out NEW_FOLDER       (reads the datasets, writes only in NEW_FOLDER)
Outputs: run_matrix_criterion.txt / .xlsx, matrix_criterion.png / .pdf + caption, runs.pkl (values read, reused when
the settings and the list of files are the same).
"""
import argparse
import glob
import os
import re
import sys
import time
import warnings
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("EDNIX_REPO") or os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

try:
    from Paper.analysis.validation import run_half_selection as rh  # noqa: E402
except ImportError:                    # checkout older than run_half_selection.py: copy delivered next to this file
    sys.path.insert(1, HERE)
    import run_half_selection as rh  # noqa: E402

MAX_K = 20
SEED = 0
SETS = {"all": "all connections", "no_seed": "without the seed region"}
LINK, HOMO = " <> ", " |left-right"


# ── files ───────────────────────────────────────────────────────────────────────────────────────────────────
def norm(x):
    x = "" if x is None else str(x)
    return (x.lstrip("0") or "0") if x.isdigit() else x


def run_id(key):
    return tuple(norm(x) for x in key[:3])


def sessions(bids_dir):
    """[(subject, session)] with a func folder; session '1' when there is no ses- folder, as in the selection."""
    out = []
    for d in sorted(glob.glob(os.path.join(bids_dir, "sub-*"))):
        sub = os.path.basename(d)[4:]
        ses = [os.path.basename(s)[4:] for s in sorted(glob.glob(os.path.join(d, "ses-*")))]
        out += [(sub, s) for s in ses or ["1"]]
    return out


def file_problem(residual, matrix, seed_map, since, now, quiet_h):
    """'' if the matrix and the seed map are both outputs of this residual, otherwise the reason."""
    if not residual or not os.path.isfile(residual):
        return "residual absent"
    t, m, s = (os.path.getmtime(p) for p in (residual, matrix, seed_map))
    if min(t, m, s) < since:
        return "older than --since"
    if m < t or s < t:
        return "matrix or seed map older than the residual"
    if max(t, m, s) > now - 3600 * quiet_h:
        return "changed too recently"
    return ""


def list_runs(cb, cfg, subjects, since, now, quiet_h):
    """(usable runs, one row per seed map or matrix found). The matrix and the map of a run are paired by the name of
    their BOLD file; the residual of the matrix is the one written in its json by step 10."""
    from Paper.analysis.sensitivity_analysis.fmri_selection import matrices as mx
    from Statistics.Group_fMRI.run_selection import profiles as sri
    runs, rows, level = [], [], cfg["ATLAS_LEVEL"] - 1
    for sub, ses in sessions(cb["bids_dir"]):
        maps = {os.path.basename(p)[: -len(rh.MAP_SUFFIX)]: p
                for p in sri.find_raw_corr_maps_for_run(cb["bids_dir"], sub, ses, cfg["SEED"])}
        mats = {}
        for i, csv in mx.find_matrix_files(cb["bids_dir"], sub, ses, "EDNIxCSCLR", level, "correlation"):
            res = mx.residual_from_json(csv, "EDNIxCSCLR", level, i)
            mats[mx.bold_root(res) if res else f"unresolved run {i}"] = (csv, res)
        for root in sorted(set(maps) | set(mats)):
            csv, res = mats.get(root, (None, None))
            atlas = sri.find_atlas_volume_path(cb["bids_dir"], sub, ses)
            why = ("subject not in the saved selection" if norm(sub) not in subjects else "no matrix" if csv is None
                   else "no seed map" if root not in maps else "no atlas" if atlas is None
                   else file_problem(res, csv, maps[root], since, now, quiet_h))
            token = sri._extract_run_id(os.path.basename(maps[root])) if root in maps else None
            rows.append(dict(label=cb["label"], subject=sub, session=ses, run=token, bold=root, excluded=why))
            if not why:
                runs.append(dict(key=(sub, ses, token, cfg["SEED"]), map=maps[root], csv=csv, atlas=atlas,
                                 time=os.path.getmtime(csv)))
    twice = [k for k, n in Counter(r["key"] for r in runs).items() if n > 1]
    if twice:
        raise RuntimeError(f"{cb['label']}: several seed maps for the same run key: {twice[:3]}")
    return runs, rows


def connection_values(names, m, lut, regions):
    """{connection: mean Fisher z of its hemispheric versions} among `regions`; m: correlation matrix of `names`."""
    from Paper.analysis.sensitivity_analysis.fmri_selection import matrices as mx
    node, z, out = [mx.node_info(n, lut) for n in names], np.arctanh(np.clip(m, -0.999999, 0.999999)), {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            (a, ha), (b, hb) = node[i], node[j]
            if a in regions and b in regions and (a != b or ha != hb) and np.isfinite(z[i, j]):
                out.setdefault(a + HOMO if a == b else LINK.join(sorted((a, b))), []).append(z[i, j])
    return {k: float(np.mean(v)) for k, v in out.items()}


def connections(csv, lut, regions):
    from Paper.analysis.sensitivity_analysis.fmri_selection import matrices as mx
    return connection_values(*mx.read_matrix(csv), lut, regions)


def read_all(st, listed, log):
    """{label: {run key: (profile of the seed map, connections)}}"""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    cfg, spaces = st["cfg"], {"selection": rh.spaces_of(st)["selection"]}
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    out, regions = {}, {r.lower().strip() for r in spaces["selection"]}
    for cb in st["bids_configs"]:
        runs, t0 = listed.get(cb["label"], []), time.time()
        if not runs:
            continue
        labels = rh.read_labels(cb)
        lut = {str(r.region_name): (r.base_name, r.hemisphere) for r in labels.itertuples()}
        out[cb["label"]] = {r["key"]: (rh.channel_profile(r["map"], r["atlas"], labels, cfg, spaces)["selection"],
                                       connections(r["csv"], lut, regions)) for r in runs}
        log(f"  {cb['label']}: {len(runs)} runs read ({time.time() - t0:.0f} s)")
    return out


# ── reference ───────────────────────────────────────────────────────────────────────────────────────────────
def scores(cfg, common, profiles, crit):
    """Score of every run (r with the target of its dataset), in the order of `profiles`."""
    from Statistics.Group_fMRI.run_selection import consensus as fa
    out = []
    for p in profiles.values():
        v = np.asarray(fa._normalize_values(fa._ordered_common_values(p, common, cfg["VALUE_COL"]), cfg["ZSCORE"]), float)
        ok = np.isfinite(v) & np.isfinite(crit)
        out.append(np.corrcoef(v[ok], crit[ok])[0, 1])
    return np.array(out)


def reference(cfg, common, profiles, species_of_label):
    """{label: (bool array kept, score)} of the selection made on `profiles`."""
    kept, crit = rh.selection_chain(cfg, profiles, common, species_of_label, with_criterion=True)
    return {lab: (np.array([rh.skey(k) in set(kept[lab]) for k in p]), scores(cfg, common, p, crit[lab]))
            for lab, p in profiles.items()}


def agreement(st, cfg, common, profiles, ref):
    """New selection against the saved one, on the runs present in both."""
    from scipy.stats import spearmanr
    ss = st.get("selection_space") or st
    old = {lab: p for lab, p in ss["profiles_by_label"].items()}
    old_ref = reference(cfg, common, old, st["species_of_label"])
    rows = []
    for lab in ref:
        a = {run_id(k): (x, y) for k, x, y in zip(old[lab], *old_ref[lab])}
        b = {run_id(k): (x, y) for k, x, y in zip(profiles[lab], *ref[lab])}
        both = sorted(set(a) & set(b))
        ka, kb = ({k for k in both if d[k][0]} for d in (a, b))
        rho = spearmanr([a[k][1] for k in both], [b[k][1] for k in both])[0] if len(both) > 2 else np.nan
        rows.append(dict(dataset=lab, runs_saved=len(a), runs_now=len(b), runs_in_both=len(both), spearman_scores=rho,
                         kept_saved=len(ka), kept_now=len(kb), kept_in_both=len(ka & kb),
                         expected_by_chance=len(ka) * len(kb) / len(both) if both else np.nan))
    return pd.DataFrame(rows)


# ── criterion ───────────────────────────────────────────────────────────────────────────────────────────────
def ranked(x):
    """Ranks of the columns, mean 0, SD 1 (0 for a constant column)."""
    r = pd.DataFrame(x).rank().to_numpy()
    r = r - r.mean(0)
    sd = r.std(0)
    return np.divide(r, sd, out=np.zeros_like(r), where=sd > 0)


def species_mean(values, sp):
    """Mean over the datasets of each species, {species: value}."""
    return {s: np.mean([v for lab, v in values.items() if sp[lab] == s], axis=0)
            for s in dict.fromkeys(sp[lab] for lab in values)}


def weights(Z, notes, sp):
    """Mean over species of the Spearman correlation of every connection with the score. notes: ranked scores."""
    return np.mean(list(species_mean({lab: Z[lab].T @ n / len(n) for lab, n in notes.items()}, sp).values()), axis=0)


def recovery(score, kept):
    """Recovery of the kept runs by the best-scored runs. score: runs x k."""
    n, m = len(kept), int(kept.sum())
    top = np.argsort(-score, axis=0, kind="stable")[:m]
    chance = m * m / n
    return (kept[top].sum(0) - chance) / (m - chance)


def criterion(Z, w, k):
    order = np.argsort(-np.abs(w), kind="stable")[:k]
    return np.cumsum(Z[:, order] * np.sign(w[order]), axis=1), order


def smallest_k(by_species):
    """by_species: species x k. Smallest k within one standard error of the best."""
    m = by_species.mean(0)
    best = int(np.argmax(m))
    se = by_species[:, best].std(ddof=1) / np.sqrt(len(by_species))
    return int(np.flatnonzero(m >= m[best] - se)[0]) + 1


def leave_species_out(Z, kept, notes, sp, max_k):
    """({label: recovery for k = 1..}, {species left out: weights}). notes {species left out: {label: ranked score}}."""
    rec, W = {}, {}
    for s, train in notes.items():
        W[s] = weights(Z, train, sp)
        for lab in Z:
            if sp[lab] == s:
                rec[lab] = recovery(criterion(Z[lab], W[s], max_k)[0], kept[lab])
    return rec, W


def summary(rec, sp):
    by = np.array(list(species_mean(rec, sp).values()))
    k = smallest_k(by)
    return by, k, float(by[:, k - 1].mean())


def null(Z, kept, notes, sp, max_k, n_perm, seed=SEED):
    """Mean recovery at the chosen k, runs of every dataset shuffled against their matrices."""
    rng = np.random.default_rng(seed)
    out = np.empty(n_perm)
    for i in range(n_perm):
        shuffled = {lab: z[rng.permutation(len(z))] for lab, z in Z.items()}
        out[i] = summary(leave_species_out(shuffled, kept, notes, sp, max_k)[0], sp)[2]
    return out


def fixed_score(Z, kept, sp, score):
    """(mean over species, {label: value}) of a criterion without any fit."""
    rec = {lab: float(recovery(score(z)[:, None], kept[lab])[0]) for lab, z in Z.items()}
    return float(np.mean(list(species_mean(rec, sp).values()))), rec


def edge_arrays(data, drop=()):
    """({label: runs x connections, mean of the run removed}, names): connections present in every run."""
    names = sorted(set.intersection(*(set(e) for runs in data.values() for _, e in runs.values())))
    X = {lab: np.array([[e[n] for n in names] for _, e in runs.values()]) for lab, runs in data.items()}
    X = {lab: x - x.mean(1, keepdims=True) for lab, x in X.items()}
    ok = [i for i, n in enumerate(names) if not set(n.replace(HOMO, "").split(LINK)) & set(drop)]
    return {lab: x[:, ok] for lab, x in X.items()}, [names[i] for i in ok]


def by_state(cb, keys, kept, chosen):
    """Kept runs per arousal state, for the datasets whose state is written in the name of the subject."""
    st = cb.get("state")
    if not isinstance(st, dict) or st.get("from") != "subject":
        return None
    state = np.array([next((v for pat, v in st["map"] if re.search(pat, str(k[0]))), "?") for k in keys])
    return "; ".join(f"{s}: {int((state == s).sum())} runs, reference {int(kept[state == s].sum())}, connections "
                     f"{int(chosen[state == s].sum())}" for s in sorted(set(state)))


# ── one analysis ────────────────────────────────────────────────────────────────────────────────────────────
def analyse(st, data, invariance, n_perm, log):
    """Tables of one value of INVARIANCE_VALUE."""
    from scipy.stats import rankdata
    cfg = dict(st["cfg"], INVARIANCE_VALUE=invariance)
    common = list((st.get("selection_space") or st)["common"])
    sp = {lab: st["species_of_label"][lab] for lab in data}
    prof = {lab: {k: v[0] for k, v in runs.items()} for lab, runs in data.items()}
    log(f"\n== invariance {invariance}")
    ref = reference(cfg, common, prof, sp)
    agree = agreement(st, cfg, common, prof, ref)
    log("  reference made again on the seed maps now on disk, against the saved selection with the same settings\n"
        + agree.round(2).to_string(index=False))
    kept = {lab: r[0] for lab, r in ref.items()}
    notes = {}
    for s in dict.fromkeys(sp.values()):
        part = reference(cfg, common, {lab: p for lab, p in prof.items() if sp[lab] != s}, sp)
        notes[s] = {lab: ranked(r[1][:, None])[:, 0] for lab, r in part.items()}
    seed_region = {r.lower().strip() for r in rh.spaces_of(st)["selection"]} - {
        r.lower().strip() for r in rh.spaces_of(st)["analysis"]}
    if not seed_region:
        raise RuntimeError("the region of the seed is not marked in the saved state")
    res = dict(agreement=agree, curves=[], datasets=[], panel=[], tests=[])
    for name, drop in (("all", ()), ("no_seed", seed_region)):
        X, edges = edge_arrays(data, drop)
        Z = {lab: ranked(x) for lab, x in X.items()}
        max_k = min(MAX_K, len(edges))
        rec, W = leave_species_out(Z, kept, notes, sp, max_k)
        by, k, value = summary(rec, sp)
        nul = null(Z, kept, notes, sp, max_k, n_perm)
        p = (1 + int((nul >= value).sum())) / (1 + n_perm)
        s1 = [i for i, e in enumerate(edges) if e.startswith("somatosensory") and e.endswith(HOMO)]
        if len(s1) != 1:
            raise RuntimeError(f"left-right somatosensory connection not found among {edges}")
        one, one_by = fixed_score(Z, kept, sp, lambda z: z[:, s1[0]])
        every = {lab: float(recovery((Z[lab] @ W[sp[lab]])[:, None], kept[lab])[0]) for lab in Z}
        every_m = float(np.mean(list(species_mean(every, sp).values())))
        log(f"\n  {SETS[name]} ({len(edges)}): {k} connection(s), recovery {value:.2f} (0 = chance, 1 = same runs), "
            f"P = {p:.4f}; shuffled runs {nul.mean():.2f}, 95th percentile {np.percentile(nul, 95):.2f}\n"
            f"    left-right somatosensory alone {one:.2f}; all connections, weighted {every_m:.2f}")
        res["tests"].append(dict(connections=name, n_connections=len(edges), k=k, recovery=value, p=p,
                                 shuffled_mean=nul.mean(), shuffled_p95=np.percentile(nul, 95),
                                 s1_left_right=one, all_weighted=every_m))
        se = by.std(0, ddof=1) / np.sqrt(len(by))
        res["curves"] += [dict(connections=name, k=i + 1, recovery=by[:, i].mean(), se=se[i]) for i in range(max_k)]
        for lab in Z:
            score, order = criterion(Z[lab], W[sp[lab]], k)
            m, r = int(kept[lab].sum()), rankdata(score[:, -1])
            top = np.zeros(len(r), bool)
            top[np.argsort(-score[:, -1], kind="stable")[:m]] = True
            auc = (r[kept[lab]].sum() - m * (m + 1) / 2) / (m * (len(r) - m))
            row = dict(connections=name, dataset=lab, species=sp[lab], runs=len(r), kept=m,
                       found=int((top & kept[lab]).sum()), expected_by_chance=m * m / len(r), recovery=rec[lab][k - 1],
                       auc=auc, recovery_s1_left_right=one_by[lab])
            cb = next(c for c in st["bids_configs"] if c["label"] == lab)
            row["by_state"] = by_state(cb, list(prof[lab]), kept[lab], top)
            res["datasets"].append(row)
        w = weights(Z, {lab: ranked(ref[lab][1][:, None])[:, 0] for lab in Z}, sp)
        top_all = np.argsort(-np.abs(w), kind="stable")[:max_k]
        chosen = {s: set(criterion(next(iter(Z.values())), W[s], k)[1]) for s in W}
        values = species_mean({lab: x.mean(0) for lab, x in X.items()}, sp)
        per_sp = species_mean({lab: Z[lab].T @ ranked(ref[lab][1][:, None])[:, 0] / len(Z[lab]) for lab in Z}, sp)
        for rank, e in enumerate(top_all, 1):
            res["panel"].append(dict(connections=name, rank=rank, in_criterion=rank <= k, connection=edges[e], weight=w[e],
                                     species_same_sign=sum(np.sign(v[e]) == np.sign(w[e]) for v in per_sp.values()),
                                     chosen_when_left_out=", ".join(s for s in W if e in chosen[s]),
                                     **{f"rho_{s}": v[e] for s, v in per_sp.items()},
                                     **{f"z_{s}": v[e] for s, v in values.items()}))
        t = pd.DataFrame([r for r in res["datasets"] if r["connections"] == name])
        log(t.drop(columns=["connections", "by_state"]).round(2).to_string(index=False))
        log("    " + "\n    ".join(f"{r.dataset}: {r.by_state}" for r in t.itertuples() if r.by_state))
        q = pd.DataFrame([r for r in res["panel"] if r["connections"] == name and r["in_criterion"]])
        log(q[["rank", "connection", "weight", "species_same_sign", "chosen_when_left_out"]].round(2).to_string(index=False))
    return {k: v if isinstance(v, pd.DataFrame) else pd.DataFrame(v) for k, v in res.items()}


# ── figure ──────────────────────────────────────────────────────────────────────────────────────────────────
def draw(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif", "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    colour = {"all": "#1b4f8a", "no_seed": "#d9822b"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=(1, 1.45), wspace=0.28))
    tests = res["tests"].set_index("connections")
    for name, c in colour.items():
        t = res["curves"][res["curves"]["connections"] == name]
        a.fill_between(t["k"], t["recovery"] - t["se"], t["recovery"] + t["se"], color=c, alpha=0.18, lw=0)
        a.plot(t["k"], t["recovery"], color=c, lw=1.3, label=SETS[name])
        a.plot(tests.loc[name, "k"], tests.loc[name, "recovery"], "o", color=c, ms=5)
    a.axhline(0, color="0.5", lw=0.7)
    a.set(xlabel="Number of connections", ylabel="Recovery of the selected runs", xlim=(0.5, res["curves"]["k"].max() + 0.5))
    a.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0.2)
    d = res["datasets"]
    labs = list(dict.fromkeys(d["dataset"]))
    for i, (name, c) in enumerate(colour.items()):
        t = d[d["connections"] == name].set_index("dataset").loc[labs]
        b.bar(np.arange(len(labs)) + (i - 0.5) * 0.38, t["recovery"], 0.36, color=c)
    b.axhline(0, color="0.5", lw=0.7)
    b.set_xticks(range(len(labs)), [x.replace("_", " ") for x in labs], fontsize=6, rotation=45, ha="right")
    b.set_ylabel("Recovery of the selected runs")
    for ax, letter in ((a, "a"), (b, "b")):
        ax.text(-0.13, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(f"{path}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


CAPTION = """Runs chosen from a few connections of the correlation matrix, compared with the runs kept by the run selection.
a, Recovery of the selected runs (0 = chance, 1 = same runs) for an increasing number of connections, in species that
were not used to choose the connections; mean and standard error over species. Dot, smallest number of connections
within one standard error of the best. b, Recovery in every dataset with that number of connections. Blue, all
connections; orange, without the connections of the region that contains the seed.
PROVISIONAL: outputs of a relaunch still in progress ({labels}).
"""


# ── command line ────────────────────────────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", help="folder of a saved selection (contains 07_state); only read")
    ap.add_argument("--out", required=True, help="new folder for the results")
    ap.add_argument("--invariance", type=float, nargs="+", default=[0.5, 0.8], help="first = main")
    ap.add_argument("--since", default="2026-12-21", help="oldest date accepted for the files (YYYY-MM-DD)")
    ap.add_argument("--quiet", type=float, default=3, help="hours without change required")
    ap.add_argument("--perm", type=int, default=1000)
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=FutureWarning)
    if os.path.abspath(a.out).startswith(os.path.abspath(a.root) + os.sep):
        raise SystemExit("--out must be outside the saved selection")
    os.makedirs(a.out, exist_ok=True)
    from Statistics.Group_fMRI.run_selection.selection import load_state
    log = rh.Lines()
    log(f"runs found from a few connections, {time.strftime('%Y-%m-%d %H:%M')} -- PROVISIONAL")
    st = load_state(a.root)
    cfg = st["cfg"]
    if cfg["UNIT"] != "run" or not cfg["LEAVE_ONE_OUT"]:
        raise SystemExit("needs a selection of runs made with LEAVE_ONE_OUT = True")
    log(f"settings of {a.root} (saved {st.get('saved')}), atlas level {cfg['ATLAS_LEVEL']}")
    listed, rows = {}, []
    for cb in st["bids_configs"]:
        subjects = {norm(k[0]) for k in st["profiles_by_label"].get(cb["label"], {})}
        runs, r = list_runs(cb, cfg, subjects, time.mktime(time.strptime(a.since, "%Y-%m-%d")), time.time(), a.quiet)
        rows += r
        why = Counter(x["excluded"] for x in r if x["excluded"])
        log(f"  {cb['label']}: {len(runs)} usable runs" + (f"; left out: {dict(why)}" if why else ""))
        if len(runs) >= 6:
            listed[cb["label"]] = runs
        elif runs:
            log(f"    {cb['label']} left out: fewer than 6 runs")
    species = {st["species_of_label"][lab] for lab in listed}
    if len(species) < 3:
        raise SystemExit(f"only {len(species)} species with runs: not enough to leave one out")
    tag = dict(root=a.root, saved=st.get("saved"), runs={lab: [(r["map"], os.path.getmtime(r["map"]), r["csv"], r["time"])
                                                               for r in v] for lab, v in listed.items()})
    data = rh.cached(os.path.join(a.out, "runs.pkl"), tag, False, lambda: read_all(st, listed, log), log)
    for i, inv in enumerate(a.invariance):
        res = analyse(st, data, inv, a.perm, log)
        name = "" if i == 0 else f"_inv{round(100 * inv)}"
        with pd.ExcelWriter(os.path.join(a.out, f"run_matrix_criterion{name}.xlsx")) as xw:
            for sheet, t in res.items():
                t.to_excel(xw, sheet_name=sheet, index=False)
            pd.DataFrame(rows).to_excel(xw, sheet_name="runs", index=False)
        draw(res, os.path.join(a.out, f"matrix_criterion{name}"))
    with open(os.path.join(a.out, "matrix_criterion_caption.txt"), "w") as f:
        f.write(CAPTION.format(labels=", ".join(f"{lab} {len(v)} runs" for lab, v in listed.items())))
    log("\nEND_MATRIX_CRITERION")
    with open(os.path.join(a.out, "run_matrix_criterion.txt"), "w") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
