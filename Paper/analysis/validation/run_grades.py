#!/usr/bin/env python3
"""A graded quality of every run, against a norm, instead of a fixed number of runs per dataset.

Input: runs.pkl of run_matrix_criterion.py (regional profile of the seed map of every run: 80th and 20th percentile of
each region, each standardised over the regions, without the region of the seed). No image is read. Fixed on
2026-12-28, before any result:

  grade_own      r of the run with the mean profile of the OTHER animals of its dataset (one vote per animal). High = the
                 run shows what the dataset shows
  grade_common   r of the run with the profile common to the OTHER species (one vote per species)
  noise level    ONE value per grade for all datasets, the norm: 95th percentile of the same r for simulated runs
                 without any pattern but with the spatial correlation of the real noise. Covariance of the noise = that
                 of the deviations of the runs from their dataset mean, the pattern itself taken out and replaced by the
                 average variance (otherwise good and bad runs of a dataset look like very structured noise). The noise
                 of the other species is used (one vote per species) and the level is averaged over the datasets.
                 In simulation 3 to 7 % of pure noise runs pass. Permuting the regions lets 10 to 20 % pass when
                 neighbouring regions are correlated; raw deviations give a level that rises with the spread of quality
  above noise    share of the runs of a dataset over the noise level

Per dataset, to tell noise from a real difference between species:
  reproducibility  r between the mean profiles of two halves of the animals (mean of the splits), corrected to the full
                   number of animals (Spearman-Brown)
  similarity       r of the mean profile of the dataset with the common profile of the other species;
                   similarity_corrected = similarity / sqrt(reproducibility): what it would be without noise in the
                   dataset (only when reproducibility >= 0.3)
  other_datasets   r of the mean profile with that of the other datasets of the species. An artefact shared by all the
                   runs of a dataset raises grade_own; it should not raise this one
  similarity_rodents_one_vote  mouse and rat count for one vote, and are not compared with each other
  rho_own_common   Spearman r between the two grades across runs. Near 0 or negative: choosing the runs closest to the
                   other species does not choose the most typical runs of the species
  selected_...     where the runs kept by the current selection (made again on the same profiles) fall in grade_own:
                   mean percentile in the dataset (50 = as random runs)

Limits. grade_own cannot tell a network from an artefact shared by the dataset; one dataset for a species = no check.
With few animals the reference is noisy, hence lower grades for the same quality: see n_animals. A species whose
arousal states are mixed is graded against the mixture; the table by_state gives both the grade against the dataset and
against the animals in the same state.

    python run_grades.py RUNS_PKL --out NEW_FOLDER
Outputs: run_grades.txt / .xlsx (datasets, runs, by_state), run_grades.png / .pdf + caption.
"""
import argparse
import os
import pickle
import re
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("EDNIX_REPO") or os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

try:
    from Paper.analysis.validation import run_half_selection as rh  # noqa: E402
    from Paper.analysis.validation import run_matrix_criterion as mc  # noqa: E402
except ImportError:                    # checkout older than these scripts: copies delivered next to this file
    sys.path.insert(1, HERE)
    import run_half_selection as rh  # noqa: E402
    import run_matrix_criterion as mc  # noqa: E402

NOISE_QUANTILE = 0.95
MIN_REPRODUCIBILITY = 0.3
RODENTS = ("Mouse", "Rat")
N_NOISE = 4000            # noise runs per species
N_SPLITS = 200
SEED = 0


# ── profiles ────────────────────────────────────────────────────────────────────────────────────────────────
def standard(v):
    """Last axis = regions, mean 0 and SD 1: the mean product of two profiles is then the mean r of the channels."""
    v = v - v.mean(-1, keepdims=True)
    return v / v.std(-1, keepdims=True)


def corr(runs, ref):
    """r of every run (runs x 2 x regions) with one profile (2 x regions)."""
    return (standard(runs) * standard(ref)).mean((-1, -2))


def animal_mean(X, animal, rows=None):
    """Mean profile, one vote per animal."""
    rows = np.arange(len(X)) if rows is None else np.asarray(rows)
    return np.mean([X[rows[animal[rows] == a]].mean(0) for a in np.unique(animal[rows])], axis=0)


def without_animal(X, animal, among=None):
    """{animal: mean profile of the other animals (of `among`, boolean, if given)}; None when there is none."""
    among = np.ones(len(X), bool) if among is None else among
    out = {}
    for a in np.unique(animal[among]):
        rows = np.flatnonzero(among & (animal != a))
        out[a] = animal_mean(X, animal, rows) if rows.size else None
    return out


def species_votes(means, sp, exclude, rodents_one_vote=False):
    """Common profile of the species not in `exclude`: datasets averaged in species, then one vote per species."""
    votes = {}
    for lab, m in means.items():
        if sp[lab] not in exclude:
            votes.setdefault(sp[lab], []).append(standard(m))
    votes = {s: standard(np.mean(v, axis=0)) for s, v in votes.items()}
    if rodents_one_vote and all(r in votes for r in RODENTS):
        votes["rodents"] = standard(np.mean([votes.pop(r) for r in RODENTS], axis=0))
    return np.mean(list(votes.values()), axis=0)


def noise_covariance(x, mean):
    """Covariance of the noise of one dataset (values of the 2 channels x regions), see the module docstring."""
    m = standard(mean).ravel()
    m = m / np.linalg.norm(m)
    e = standard(x).reshape(len(x), -1)
    e = e - (e @ m)[:, None] * m
    e = e - e.mean(0)
    c = e.T @ e / len(e)
    return c + np.trace(c @ c) / np.trace(c) * np.outer(m, m)


def noise_runs(cov, shape, sp, species, rng):
    """N_NOISE runs without any pattern for each of the other species, its datasets having the same weight."""
    out = []
    for s in dict.fromkeys(sp[lab] for lab in cov):
        labs = [lab for lab in cov if sp[lab] == s]
        if s != species:
            out += [rng.multivariate_normal(np.zeros(len(cov[lab])), cov[lab], N_NOISE // len(labs)).reshape(-1, *shape)
                    for lab in labs]
    return np.concatenate(out)


def reproducibility(X, animal, rng):
    """Mean r between halves of the animals, corrected to all the animals (Spearman-Brown); NaN under 4 animals."""
    ids = np.unique(animal)
    if len(ids) < 4:
        return np.nan
    m = np.array([X[animal == a].mean(0) for a in ids])
    r = []
    for _ in range(N_SPLITS):
        p = rng.permutation(len(ids))
        a, b = m[p[: len(ids) // 2]].mean(0), m[p[len(ids) // 2:]].mean(0)
        r.append(float(corr(a[None], b)[0]))
    r = np.mean(r)
    return 2 * r / (1 + r)


# ── grades ──────────────────────────────────────────────────────────────────────────────────────────────────
def grades(X, animal, sp, state=None, kept=None, seed=SEED):
    """X {label: runs x 2 x regions}, animal {label: id of every run}. (table of datasets, {label: table of runs},
    table by state)."""
    from scipy.stats import rankdata, spearmanr
    means = {lab: animal_mean(x, animal[lab]) for lab, x in X.items()}
    data, runs, states = [], {}, []
    cov = {lab: noise_covariance(x, means[lab]) for lab, x in X.items()}
    refs, commons, levels = {}, {}, []
    for j, (lab, x) in enumerate(X.items()):
        refs[lab] = without_animal(x, animal[lab])
        if len(refs[lab]) < 2:
            raise RuntimeError(f"{lab}: one animal, no internal reference")
        commons[lab] = species_votes(means, sp, {sp[lab]})
        noise = noise_runs(cov, x.shape[1:], sp, sp[lab], np.random.default_rng([seed, 1, j]))
        levels.append([np.quantile(np.concatenate([corr(noise, m) for m in refs[lab].values()]), NOISE_QUANTILE),
                       np.quantile(corr(noise, commons[lab]), NOISE_QUANTILE)])
    level_own, level_com = np.mean(levels, axis=0)
    for j, (lab, x) in enumerate(X.items()):
        rng, an, s, ref, common = np.random.default_rng([seed, j]), animal[lab], sp[lab], refs[lab], commons[lab]
        own = np.array([corr(x[i:i + 1], ref[an[i]])[0] for i in range(len(x))])
        com = corr(x, common)
        rep = reproducibility(x, an, rng)
        sim = float(corr(means[lab][None], common)[0])
        one = species_votes(means, sp, set(RODENTS) if s in RODENTS else {s}, rodents_one_vote=True)
        others = [standard(means[o]) for o in X if o != lab and sp[o] == s]
        row = dict(dataset=lab, species=s, n_runs=len(x), n_animals=len(ref), grade_own_median=np.median(own),
                   noise_level_own=level_own, noise_level_own_alone=levels[j][0],
                   above_noise_own=np.mean(own > level_own),
                   n_above_noise_own=int((own > level_own).sum()), grade_common_median=np.median(com),
                   noise_level_common=level_com, noise_level_common_alone=levels[j][1],
                   above_noise_common=np.mean(com > level_com),
                   reproducibility=rep, similarity=sim,
                   similarity_corrected=sim / np.sqrt(rep) if rep >= MIN_REPRODUCIBILITY else np.nan,
                   other_datasets=float(corr(means[lab][None], np.mean(others, axis=0))[0]) if others else np.nan,
                   similarity_rodents_one_vote=float(corr(means[lab][None], one)[0]),
                   rho_own_common=spearmanr(own, com)[0])
        t = pd.DataFrame(dict(animal=an, grade_own=own, above_noise_own=own > level_own, grade_common=com,
                              above_noise_common=com > level_com))
        if kept is not None:
            t["selected"] = kept[lab]
            row.update(n_selected=int(kept[lab].sum()),
                       selected_percentile_own=100 * np.mean((rankdata(own)[kept[lab]] - 0.5) / len(own)),
                       selected_above_noise_own=np.mean(own[kept[lab]] > level_own))
        if state is not None:
            t["state"] = st = state[lab]
            for name in np.unique(st) if len(set(st)) > 1 else ():
                same = without_animal(x, an, st == name)
                g = np.array([corr(x[i:i + 1], same[an[i]])[0] if same[an[i]] is not None else np.nan
                              for i in np.flatnonzero(st == name)])
                states.append(dict(dataset=lab, state=name, n_runs=int((st == name).sum()),
                                   n_animals=len(same), grade_own_median=np.median(own[st == name]),
                                   above_noise_own=np.mean(own[st == name] > level_own),
                                   grade_same_state_median=np.nanmedian(g) if np.isfinite(g).any() else np.nan,
                                   grade_common_median=np.median(com[st == name]),
                                   above_noise_common=np.mean(com[st == name] > level_com),
                                   n_selected=int(kept[lab][st == name].sum()) if kept is not None else np.nan))
        data.append(row)
        runs[lab] = t
    return pd.DataFrame(data), runs, pd.DataFrame(states)


# ── data ────────────────────────────────────────────────────────────────────────────────────────────────────
def load(path):
    """(state of the selection whose settings were used, {label: {run key: profile}})."""
    from Statistics.Group_fMRI.run_selection.selection import load_state
    with open(path, "rb") as f:
        c = pickle.load(f)
    return load_state(c["tag"]["root"]), {lab: {k: v[0] for k, v in d.items()} for lab, d in c["value"].items()}


def arrays(st, prof):
    """{label: runs x 2 channels x regions}, regions of the analysis (without the seed region)."""
    from Statistics.Group_fMRI.run_selection import consensus as fa
    names = [str(c) for c in st["common"]]
    regions = list(dict.fromkeys(n.rpartition("|")[0] for n in names))
    channels = list(dict.fromkeys(n.rpartition("|")[2] for n in names))
    if len(channels) != 2 or len(names) != 2 * len(regions):
        raise RuntimeError(f"unexpected profile values: {names[:4]}")
    order = [names.index(f"{r}|{c}") for c in channels for r in regions]
    X = {}
    for lab, d in prof.items():
        v = np.array([np.asarray(fa._ordered_common_values(p, st["common"], st["cfg"]["VALUE_COL"]), float)[order]
                      for p in d.values()]).reshape(len(d), 2, len(regions))
        if not np.isfinite(v).all():
            raise RuntimeError(f"{lab}: missing values in {int((~np.isfinite(v)).any((1, 2)).sum())} runs")
        X[lab] = standard(v)
    return X


def animals_and_states(cb, keys):
    rule = cb.get("state")
    sub = [str(k[0]) for k in keys]
    if not isinstance(rule, dict) or rule.get("from") != "subject":       # Hori (state in the task) is not in runs.pkl
        return np.array(sub), np.array(["" if isinstance(rule, dict) else str(rule)] * len(sub))
    pat = rule.get("animal")
    return (np.array([re.sub(pat, "", s) if pat else s for s in sub]),
            np.array([next((v for p, v in rule["map"] if re.search(p, s)), "?") for s in sub]))


# ── figure ──────────────────────────────────────────────────────────────────────────────────────────────────
def draw(data, runs, path):
    """a, grade_own; b, grade_common: every run, noise level, runs of the current selection."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Paper.analysis import paper_style as ps
    t = data.set_index("dataset")
    labels = ps.dataset_sort(list(t.index), t["species"].to_dict())
    rng = np.random.default_rng(0)
    with plt.rc_context(ps.PAPER_RC):
        fig, axes = plt.subplots(2, 1, figsize=(ps.WIDTH_2COL, 4.6), sharex=True, gridspec_kw=dict(hspace=0.14))
        for ax, col, letter, title in ((axes[0], "own", "a", "Similarity to the\nother animals (r)"),
                                       (axes[1], "common", "b", "Similarity to the\nother species (r)")):
            for x, lab in enumerate(labels):
                d, c = runs[lab], ps.dataset_color(lab, t.loc[lab, "species"])
                dx = rng.uniform(-0.28, 0.28, len(d))
                sel = d["selected"].to_numpy() if "selected" in d else np.zeros(len(d), bool)
                y = d[f"grade_{col}"].to_numpy()
                ax.plot(x + dx[~sel], y[~sel], "o", ms=2.6, mfc=c, mec="none", alpha=0.45)
                ax.plot(x + dx[sel], y[sel], "o", ms=3.6, mfc=c, mec="black", mew=0.7)
            ax.axhline(0, color="#999999", lw=0.5, zorder=0)
            ax.axhline(t[f"noise_level_{col}"].iloc[0], color="black", lw=0.8, ls=(0, (4, 3)), zorder=1)
            ax.set_ylabel(title)
            ax.set_ylim(-0.8, 1.04)
            ax.text(-0.085, 1.0, letter, transform=ax.transAxes, fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold")
        axes[1].set_xticks(range(len(labels)))
        axes[1].set_xticklabels([f"{t.loc[lab, 'species']}\n" + ps.dataset_short(lab, t.loc[lab, "species"])
                                 .replace("_", "\n") for lab in labels])
        axes[1].set_xlim(-0.6, len(labels) - 0.4)
        for ext in ("png", "pdf"):
            fig.savefig(f"{path}.{ext}", dpi=300, bbox_inches="tight")
        plt.close(fig)


CAPTION = """Grade of every run. One dot per run. a, Correlation of the regional profile of the seed map of the run with the
mean profile of the other animals of its dataset. b, Correlation with the profile common to the other species (one vote
per species). Dashed line, noise level: 95th percentile of the same correlation for simulated runs without any pattern,
with the spatial correlation of the noise of the data (one value for all datasets). Dots with a black edge, runs kept by
the current selection.
The region of the seed is not used. PROVISIONAL: relaunch in progress, marmosets of Hori missing.
"""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", help="runs.pkl of run_matrix_criterion.py; only read")
    ap.add_argument("--out", required=True, help="new folder")
    ap.add_argument("--invariance", type=float, default=0.5)
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore", category=FutureWarning)
    os.makedirs(a.out, exist_ok=True)
    log = rh.Lines()
    log(f"grade of every run -- PROVISIONAL\n{a.runs}")
    st, prof = load(a.runs)
    from Statistics.Group_fMRI.run_selection import profiles as sri
    cfg = dict(st["cfg"], INVARIANCE_VALUE=a.invariance)
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    sp = {lab: st["species_of_label"][lab] for lab in prof}
    cbs = {c["label"]: c for c in st["bids_configs"]}
    animal, state = {}, {}
    for lab, d in prof.items():
        animal[lab], state[lab] = animals_and_states(cbs[lab], list(d))
    common = list((st.get("selection_space") or st)["common"])
    kept = {lab: r[0] for lab, r in mc.reference(cfg, common, prof, sp).items()}
    data, runs, states = grades(arrays(st, prof), animal, sp, state, kept)

    def show(t):
        return t.to_string(index=False, float_format=lambda v: f"{v:.2f}")
    first = ["dataset", "n_runs", "n_animals", "grade_own_median", "above_noise_own", "n_above_noise_own",
             "grade_common_median", "above_noise_common", "noise_level_own_alone", "noise_level_common_alone"]
    log(f"\nevery run against the norm: noise level {data['noise_level_own'].iloc[0]:.2f} (own), "
        f"{data['noise_level_common'].iloc[0]:.2f} (common)\n" + show(data[first]))
    log("\nnoise or real difference\n" + show(data[["dataset", "reproducibility", "similarity", "similarity_corrected",
                                                    "other_datasets", "similarity_rodents_one_vote"]]))
    log(f"\ncurrent selection (invariance {a.invariance}) in the grades\n"
        + show(data[["dataset", "n_selected", "selected_percentile_own", "selected_above_noise_own", "rho_own_common"]]))
    if len(states):
        log("\nby arousal state\n" + show(states))
    table = pd.concat([t.assign(dataset=lab, run=["/".join(rh.skey(k)[:3]) for k in prof[lab]])
                       for lab, t in runs.items()])
    with pd.ExcelWriter(os.path.join(a.out, "run_grades.xlsx")) as xw:
        data.to_excel(xw, sheet_name="datasets", index=False)
        table.to_excel(xw, sheet_name="runs", index=False)
        states.to_excel(xw, sheet_name="by_state", index=False)
    draw(data, runs, os.path.join(a.out, "run_grades"))
    with open(os.path.join(a.out, "run_grades_caption.txt"), "w") as f:
        f.write(CAPTION)
    log("\nEND_RUN_GRADES")
    with open(os.path.join(a.out, "run_grades.txt"), "w") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
