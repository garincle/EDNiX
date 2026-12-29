#!/usr/bin/env python3
"""Do the selected runs show the network better than random runs? Network contrast of the seed map, on the half of
the runs that the selection has not used.

Why: the scores of the selection and of Fig. 4 are correlations between profiles standardised across regions. They
see the shape of a map and not its strength, whereas the eye sees both on Fig. 5. The contrast is the simplest
number that sees both: mean Fisher z inside the network minus mean Fisher z outside. A signal added to the whole
brain (global signal) adds the same value to both terms and cancels out.

DEFINITION, fixed on 2026-12-28, before the outputs of the December 2026 relaunch were examined. One number per dataset;
nothing here is to be tuned on the results.
  halves     the uncensored volumes of every run are cut into two halves in time (run_half_selection.py). The WHOLE
             selection is run on one half, everything below is measured on the other half, both directions averaged
  voxels     cortical regions of the atlas (level of the profiles) inside the mask of step 11, farther than
             2 x FWHM of the smoothing from the seed: closer, the correlation comes from the smoothing
  network    the NETWORK_SHARE = 20 % of these voxels with the highest mean Fisher z in a reference map made of
             ALL runs, without any selection (20 % = the share used by the P80 of the profiles)
  reference  several datasets for the species: the all-runs map of the other datasets of the species (whole runs,
             equal weight per dataset). One dataset for the species: its own all-runs map on the half used by the
             selection, whose noise is independent of the half that is measured
  contrast   mean Fisher z in the network - mean Fisher z in the other voxels. It is linear: the contrast of a group
             map (mean of the Fisher z maps) is the mean of the contrasts of its runs
  chance     n_draws draws of as many runs of the same dataset, on the same halves (random permutations of the runs,
             which keep the number of runs common to the two directions)
Per dataset: contrast of the kept runs, mean contrast of the draws, their difference, share of the draws at least as
high. All datasets: ONE P, on the mean over datasets of (contrast - mean of the draws) / SD across runs, so that a
dataset with a strong signal does not weigh more. The result is reported whatever it is.

SECOND RULE, fixed on 2026-12-29 before any contrast was computed (it replaces the test of one connection, planned on
2026-12-28 and never run). Should the close species weigh more in the target of the selection? Present rule: median of the
other species. Second rule: profile predicted for the species from the others by a Brownian model on the dated tree of the
article (TREE_PATH), mean not known: weights C^-1 c + C^-1 1 (1 - 1' C^-1 c) / (1' C^-1 1), C = shared time between the
other species, c = shared time with the species left out. No parameter is fitted. Everything else is the same code and
the same settings, for all the species; the runs are chosen and measured on the same halves as above.
  adopted, for ALL the species, if BOTH, on all datasets together:
    1. better than chance: P (random draws) <= 0.05
    2. better than equal weights: the lower limit of the one-sided 95 % interval of (contrast with the phylogenetic
       weights - contrast with equal weights) / SD across runs, mean over datasets, is above 0. Standard error from the
       runs, grouped by animal
  otherwise equal weights stay: the simpler rule is kept unless the other one is shown to be better.
  descriptive only, no decision: every dataset (dog and human with their own interval); the two groups of species of
  PATTERN_GROUPS (expectation of the author, from the maps of the earlier selection, written before this analysis: the
  pattern of human and dog may differ); draws that keep the number of runs per arousal state, for the datasets that mix
  states, because both rules could sort the states and not the quality of the runs.
If the weights are adopted, no measure of the kept runs can be used as evidence of a phylogenetic signal: they were
chosen to follow the tree.

PROCESSING, with or without global signal regression (GSR), fixed on 2026-12-29 before any contrast was computed. The
processing is chosen first, on ALL the runs and without any selection (matrix_selection/gsr_20261229/gsr_selection.py,
criterion `identity`), never on the contrast below: GSR changes the scale of the correlations, so the contrasts of the two
processings are not compared. The selection, the reference network and the contrast are then computed inside the chosen
processing (--processing fMRIPrep_style_GS for GSR) and the two rules above are applied to it alone. The other processing is
run too and reported as sensitivity analysis, without any decision.

Limits. A quality that lasts the whole run is kept in both halves whether it is neuronal or not; only what is uniform
over the cortex cancels out. The reference of a species with one dataset comes from the same runs (other half): it
measures agreement inside the dataset, not between sites. BenHamed awake / anaesthetised and the two dog datasets
have animals in common.

Figure: group map of the kept runs next to that of random runs, both on the unused halves (mean of the two
directions), one colour range per dataset. The random map is the draw whose contrast is the median of the draws.

    python Paper/analysis/validation/run_network_contrast.py                 # selection of config_ednix
    python Paper/analysis/validation/run_network_contrast.py ROOT --jobs 8   # another selection root
    python Paper/analysis/validation/run_network_contrast.py ROOT --no-surfaces   # numbers only
Outputs, in <ROOT>/run_network_contrast/ (or --out): run_network_contrast.txt, .xlsx, network_contrast.pdf / .png
with its caption (network_contrast_caption.txt), network_contrast_phylo.pdf / .png (the same with the runs kept
with the phylogenetic weights) with its caption, maps/ (one .npz per run, reused unless --recompute), group_maps/.
"""
import argparse
import contextlib
import os
import re
import sys
from functools import partial

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from Paper.analysis.validation import run_half_selection as rh  # noqa: E402

NETWORK_SHARE = 0.20
SEED_MARGIN_FWHM = 2.0
CORTICAL_LOBES = ("Frontal_lobe", "Insular_lobe", "Temporal_lobe", "Parietal_lobe", "Occipital_lobe",
                  "Periarchicortex")
MIN_VOXELS = 50
SEED = 0
PATTERN_GROUPS = {"shared pattern": ("Mouse", "Rat", "Mouselemur", "Marmoset", "Macaque"),
                  "maybe different": ("Human", "Dog")}            # by species


# ── maps of every run ───────────────────────────────────────────────────────────────────────────────────────
def map_file(folder, label, key):
    return os.path.join(folder, label, "__".join(rh.skey(key)).replace(os.sep, "_") + ".npz")


def _one_run(folder, job):
    """Worker of run_half_selection.map_runs: profiles of the two halves, and the seed maps saved in `folder`."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    lab, key, cb, cfg, spaces, smooth_value = job
    sri.set_profile_method(cfg["PROFILE_METHOD"], cfg["TAIL_Q"], keep_sketch=False)
    files = rh.run_files(cb["bids_dir"], key)
    fwhm = rh.sba_fwhm(smooth_value, files, cb)
    try:
        run = rh.read_run(files, fwhm, 2 * rh.MIN_VOLUMES_PER_HALF)
    except ValueError as e:
        return lab, key, None, dict(label=lab, run="/".join(rh.skey(key)), excluded=str(e))
    cut = run["n"] // 2
    r = [rh.seed_map(run["brain"][s], run["ts"][s]) for s in (slice(0, cut), slice(cut, None), slice(None))]
    label_df = rh.read_labels(cb)
    path = map_file(folder, lab, key)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, half1=r[0].astype(np.float32), half2=r[1].astype(np.float32), whole=r[2].astype(np.float32),
             vox=np.flatnonzero(run["mask"]).astype(np.int32), shape=np.array(run["mask"].shape),
             affine=run["affine"], seed=np.flatnonzero(run["seed"]).astype(np.int32), fwhm=float(fwhm or 0.0),
             atlas=files["atlas"], bold=os.path.basename(files["map"]))
    prof = tuple(rh.channel_profile(rh.map_image(m, run["mask"], run["affine"]), files["atlas"], label_df, cfg,
                                    spaces) for m in r[:2])
    return lab, key, prof, dict(label=lab, run="/".join(rh.skey(key)), n_volumes=run["n"], fwhm_mm=fwhm,
                                r_with_step11_map=run["r_rep"], excluded="")


def read_atlas(atlas_path, level):
    a = np.rint(np.squeeze(nib.load(atlas_path).get_fdata())).astype(int)
    return a[..., level - 1] if a.ndim == 4 else a


def cortical_voxels(atlas_path, label_df, level):
    """Cortical voxels (boolean volume) of the atlas at the level of the profiles."""
    from atlases import Atlas_nomenclature as AN
    a = read_atlas(atlas_path, level)
    ids = [int(i) for i, b in zip(label_df["label_id"], label_df["base_name"]) if AN.lobe_of(b) in CORTICAL_LOBES]
    return np.isin(a, ids)


class Maps:
    """Fisher z seed maps of the runs of one dataset, on the voxels where the contrast is measured."""

    def __init__(self, folder, label, keys, label_df, level):
        from scipy.ndimage import distance_transform_edt
        self.label, self.keys = label, [rh.skey(k) for k in keys]
        self.files = [map_file(folder, label, k) for k in self.keys]
        with np.load(self.files[0]) as f:
            self.shape, self.affine, self.atlas = tuple(f["shape"]), f["affine"], str(f["atlas"])
        self.bold = []
        seed, n_in, fwhm = np.zeros(self.shape, bool), np.zeros(int(np.prod(self.shape)), int), 0.0
        for p in self.files:
            with np.load(p) as f:
                if tuple(f["shape"]) != self.shape or not np.allclose(f["affine"], self.affine, atol=1e-3):
                    raise RuntimeError(f"{label}: the runs are not all on the same grid ({p})")
                n_in[f["vox"]] += 1
                seed.ravel()[f["seed"]] = True
                fwhm = max(fwhm, float(f["fwhm"]))
                self.bold.append(str(f["bold"]))
        far = distance_transform_edt(~seed, sampling=np.sqrt((self.affine[:3, :3] ** 2).sum(0)))
        # voxels present in every run, so that the contrast of the group map is the mean of those of the runs
        self.brain = np.flatnonzero(n_in == len(self.files))
        use = (cortical_voxels(self.atlas, label_df, level) & (far > SEED_MARGIN_FWHM * fwhm)).ravel()
        self.sel = np.flatnonzero(use[self.brain])
        self.share = self.sel.size / max(int((use & (n_in > 0)).sum()), 1)
        if self.sel.size < MIN_VOXELS:
            raise RuntimeError(f"{label}: {self.sel.size} cortical voxels shared by all runs outside the seed margin")

    def z(self, i, part):
        """Fisher z of run i on self.brain; part: 'half1', 'half2' or 'whole'."""
        with np.load(self.files[i]) as f:
            v = np.zeros(int(np.prod(self.shape)), np.float32)
            v[f["vox"]] = f[part]
        return np.arctanh(np.clip(v[self.brain], -0.999999, 0.999999))

    def mean(self, rows, part):
        return np.mean([self.z(i, part) for i in rows], axis=0, dtype=np.float64)

    def image(self, values):
        v = np.zeros(int(np.prod(self.shape)), np.float32)
        v[self.brain] = values
        return nib.Nifti1Image(v.reshape(self.shape), self.affine)


# ── network and contrast ────────────────────────────────────────────────────────────────────────────────────
def network_of(reference):
    """Boolean: the NETWORK_SHARE of the voxels with the highest reference value (NaN = not covered: out)."""
    ok = np.isfinite(reference)
    return ok & (reference >= np.quantile(reference[ok], 1.0 - NETWORK_SHARE))


def references(maps, species_of_label):
    """{label: (reference for the test on half 1, on half 2, labels of the datasets of the reference)}, values on the
    measured voxels of the dataset. See the module docstring."""
    from nilearn.image import resample_to_img
    whole, out = {}, {}
    siblings = {lab: [o for o in maps if o != lab and species_of_label[o] == species_of_label[lab]] for lab in maps}
    for lab, m in maps.items():
        rows = range(len(m.keys))
        if not siblings[lab]:
            # measured on half 1 = selected on half 2: reference from half 2, and the reverse
            out[lab] = (m.mean(rows, "half2")[m.sel], m.mean(rows, "half1")[m.sel], [lab])
            continue
        refs = []
        for o in siblings[lab]:
            if o not in whole:
                whole[o] = maps[o].image(maps[o].mean(range(len(maps[o].keys)), "whole"))
            r = resample_to_img(whole[o], m.image(np.ones(m.brain.size)), interpolation="linear").get_fdata()
            v = np.squeeze(r).ravel()[m.brain][m.sel]
            refs.append(np.where(v != 0, v, np.nan))
        ref = np.mean(refs, axis=0)
        if np.isfinite(ref).mean() < 0.8:
            raise RuntimeError(f"{lab}: the reference {siblings[lab]} covers {np.isfinite(ref).mean():.0%} of the "
                               f"voxels: are these datasets in the same template space?")
        out[lab] = (ref, ref, siblings[lab])
    return out


def run_contrasts(m, ref):
    """runs x 2: contrast of every run on half 1 and on half 2."""
    c = np.zeros((len(m.keys), 2))
    for h, part in enumerate(("half1", "half2")):
        ok, net = np.isfinite(ref[h]), network_of(ref[h])
        for i in range(len(m.keys)):
            z = m.z(i, part)[m.sel]
            c[i, h] = z[net].mean() - z[ok & ~net].mean()
    return c


def shuffle(rng, n, strata=None):
    """Permutation of n runs; strata: state of every run, runs exchanged within a state only."""
    if strata is None:
        return rng.permutation(n)
    out = np.arange(n)
    for s in np.unique(strata):
        rows = np.flatnonzero(strata == s)
        out[rows] = rng.permutation(rows)
    return out


def evaluate(contrasts, kept, species_of_label, n_draws=1000, seed=SEED, strata=None):
    """contrasts {label: runs x 2}; kept ({label: rows chosen on half 1}, {label: rows chosen on half 2}).
    (table per dataset, summary of all datasets, {label: contrasts of the draws}, {label: rows of the median draw,
    one array per direction}). strata {label: state of every run}: see shuffle."""
    labels = sorted(contrasts)
    rows, null, median, gain, gnull = [], {}, {}, [], []
    for j, lab in enumerate(labels):
        rng = np.random.default_rng([seed, j])
        c = contrasts[lab]
        # rows chosen on half h, measured on half 1 - h
        obs = np.mean([c[kept[h][lab], 1 - h].mean() for h in (0, 1)])
        # one permutation of the runs for both directions: the draws keep the overlap of the two kept groups, without
        # which their spread, hence P, would be too small
        picks = [[perm[kept[h][lab]] for h in (0, 1)] 
                 for perm in (shuffle(rng, len(c), (strata or {}).get(lab)) for _ in range(n_draws))]
        d = np.array([np.mean([c[p[h], 1 - h].mean() for h in (0, 1)]) for p in picks])
        sd = c.mean(1).std(ddof=1)
        null[lab] = d
        median[lab] = picks[int(np.argsort(d)[(n_draws - 1) // 2])]
        gain.append((obs - d.mean()) / sd)
        gnull.append((d - d.mean()) / sd)
        rows.append(dict(dataset=lab, species=species_of_label[lab], n_runs=len(c), n_kept=len(kept[0][lab]),
                         contrast_kept=obs, contrast_random=d.mean(), gain=obs - d.mean(), gain_sd=gain[-1],
                         p_random=(1 + np.sum(d >= obs - 1e-12)) / (n_draws + 1)))
    per = pd.DataFrame(rows)
    g, gn = float(np.mean(gain)), np.mean(gnull, axis=0)
    by_sp = per.groupby("species")["gain_sd"].mean()
    return per, dict(gain_sd=g, p_random=float((1 + np.sum(gn >= g - 1e-12)) / (n_draws + 1)),
                     n_datasets=len(per), n_datasets_higher=int((per["gain"] > 0).sum()),
                     n_species=len(by_sp), n_species_higher=int((by_sp > 0).sum())), null, median


# ── second rule: phylogenetic weights ───────────────────────────────────────────────────────────────────────
def phylo_weights(species, others, age):
    """{other species: weight} of the Brownian prediction of `species`; age(a, b): age of the common ancestor."""
    root = max(age(a, b) for a in [species, *others] for b in [species, *others])
    C = np.array([[root - age(a, b) for b in others] for a in others], float)
    c = np.array([root - age(species, b) for b in others], float)
    one = np.ones(len(others))
    ci, co = np.linalg.solve(C, c), np.linalg.solve(C, one)
    return dict(zip(others, ci + co * (1 - one @ ci) / (one @ co)))


def phylo_target(age):
    """Function with the signature of consensus.build_consensus_pattern, species weighted by phylo_weights."""
    from Statistics.Group_fMRI.run_selection import consensus as fa

    def build(species_profiles, common_base_names, value_col="median_r", exclude_label=None, zscore=True,
              threshold_abs=None, species_of_label=None, verbose=True):
        if threshold_abs is not None or not species_of_label or exclude_label is None:
            raise RuntimeError("needs LEAVE_ONE_OUT = True and THRESHOLD_ABS = None")
        out, by, used = species_of_label[exclude_label], {}, []
        for lab, prof in sorted(species_profiles.items()):
            v = fa._ordered_common_values(prof, common_base_names, value_col)
            if species_of_label[lab] != out and np.isfinite(v).any():
                by.setdefault(species_of_label[lab], []).append(fa._normalize_values(v, zscore))
                used.append(lab)
        if not by:                                                     # same answer as the original function
            return np.full(len(common_base_names), np.nan), []
        names = sorted(by)
        x = np.array([np.nanmedian(np.vstack(by[s]), axis=0) for s in names])
        target = np.full(x.shape[1], np.nan)
        for j in range(x.shape[1]):                                    # a species without this value: weights again
            ok = np.isfinite(x[:, j])
            if ok.any():
                here = [s for s, o in zip(names, ok) if o]
                w = phylo_weights(out, here, age)
                target[j] = x[ok, j] @ np.array([w[s] for s in here])
        return target, used
    return build


def tree_ages(st):
    """age(a, b) of the common ancestor of two species, from the dated tree of the article."""
    from Paper.analysis.fmri_fingerprints import phylo
    from Statistics.Group_fMRI.run_selection.selection import CONFIG
    tree, tips = st["cfg"].get("TREE_PATH"), CONFIG["SPECIES_TO_TREE_TIP"]
    if not tree or not os.path.isfile(tree):
        raise RuntimeError(f"dated tree not found: {tree}")
    species = sorted(set(st["species_of_label"].values()))
    phylo.use_newick_tree(tree, {s: tips[s] for s in species})
    return phylo.mrca_age


@contextlib.contextmanager
def phylogenetic_target(age):
    from Statistics.Group_fMRI.run_selection import consensus as fa
    old = fa.build_consensus_pattern
    try:
        fa.build_consensus_pattern = phylo_target(age)
        yield
    finally:
        fa.build_consensus_pattern = old


def compare(contrasts, first, second, animals):
    """Difference of contrast second - first, in SD across runs: (table per dataset, summary). The standard error is
    that of a difference of two means of the same runs (linearised, runs of one animal summed)."""
    rows = []
    for lab in sorted(contrasts):
        c, e, diff = contrasts[lab], np.zeros(len(contrasts[lab])), 0.0
        for h in (0, 1):
            y = c[:, 1 - h]
            for sign, k in ((1, second[h][lab]), (-1, first[h][lab])):
                diff += sign * y[k].mean() / 2
                e[k] += sign * (y[k] - y[k].mean()) / len(k) / 2
        by = pd.Series(e).groupby(np.asarray(animals[lab])).sum().to_numpy()
        n = np.count_nonzero(by)
        sd = c.mean(1).std(ddof=1)
        rows.append(dict(dataset=lab, difference_sd=diff / sd,
                         se=np.sqrt((by ** 2).sum() * n / max(n - 1, 1)) / sd,
                         common_runs=np.mean([len(set(first[h][lab]) & set(second[h][lab])) for h in (0, 1)])))
    t = pd.DataFrame(rows)
    d, se = t["difference_sd"].mean(), np.sqrt((t["se"] ** 2).sum()) / len(t)
    return t, dict(difference_sd=d, se=se, lower_95=d - 1.645 * se, upper_95=d + 1.645 * se)


def states(cb, m):
    """Arousal state of every run, from the rule of config_ednix.BIDS_CONFIGS."""
    rule = cb.get("state")
    if not isinstance(rule, dict):
        return np.array([str(rule)] * len(m.keys))
    if rule["from"] == "task":
        task = [re.search(r"_task-([a-zA-Z0-9]+)", b) for b in m.bold]
        return np.array([rule["map"].get(t.group(1), "?") if t else "?" for t in task])
    return np.array([next((v for pat, v in rule["map"] if re.search(pat, k[0])), "?") for k in m.keys])


def animals_of(cb, m):
    rule = cb.get("state")
    pat = rule.get("animal") if isinstance(rule, dict) else None
    return [re.sub(pat, "", k[0]) if pat else k[0] for k in m.keys]


def group_of(species):
    return next((g for g, members in PATTERN_GROUPS.items() if species in members), "not classified")


def second_rule(maps, contrasts, kept, alt, sol, cbs, n_draws):
    """dict(per, summary, median, kept, groups, states). alt: as `kept`, runs of the second rule."""
    per, summary, _, median = evaluate(contrasts, alt, sol, n_draws)
    diff, total = compare(contrasts, kept, alt, {lab: animals_of(cbs[lab], m) for lab, m in maps.items()})
    first = evaluate(contrasts, kept, sol, n_draws)[0]
    t = pd.DataFrame(dict(dataset=per["dataset"], species=per["species"], n_runs=per["n_runs"], n_kept=per["n_kept"],
                          group=[group_of(x) for x in per["species"]], contrast_random=per["contrast_random"],
                          contrast_selection=first["contrast_kept"], contrast_phylo=per["contrast_kept"],
                          gain_sd_selection=first["gain_sd"], gain_sd_phylo=per["gain_sd"],
                          p_selection=first["p_random"], p_phylo=per["p_random"])).merge(diff, on="dataset")
    groups = t.groupby("group").agg(datasets=("dataset", "size"), gain_sd_selection=("gain_sd_selection", "mean"),
                                    gain_sd_phylo=("gain_sd_phylo", "mean"),
                                    difference_sd=("difference_sd", "mean")).reset_index()
    state = {lab: states(cbs[lab], m) for lab, m in maps.items()}
    mixed = {lab: s for lab, s in state.items() if len(set(s)) > 1}
    rows = []
    for name, k in (("selection", kept), ("phylo", alt)):
        if not mixed:
            break
        e = evaluate({lab: contrasts[lab] for lab in mixed}, k, sol, n_draws, strata=mixed)[0].set_index("dataset")
        rows += [dict(dataset=lab, criterion=name, gain_sd_same_states=e.loc[lab, "gain_sd"],
                      p_same_states=e.loc[lab, "p_random"],
                      runs="; ".join(f"{x} {np.sum(s == x)}" for x in np.unique(s)),
                      kept="; ".join(f"{x} {np.mean([np.sum(s[k[h][lab]] == x) for h in (0, 1)]):g}"
                                     for x in np.unique(s))) for lab, s in mixed.items()]
    total.update(gain_sd_phylo=summary["gain_sd"], p_phylo=summary["p_random"],
                 better_than_chance=summary["p_random"] <= 0.05, better_than_equal=bool(total["lower_95"] > 0))
    total["adopted"] = total["better_than_chance"] and total["better_than_equal"]
    return dict(per=t, summary=total, median=median, kept=alt, groups=groups, states=pd.DataFrame(rows))


def analyse(st, half_profiles, folder, n_draws=1000, log=print):
    """dict(per, summary, null, images {label: {'kept' | 'phylo' | 'random': image}}, second, ...)."""
    sol, level = st["species_of_label"], st["cfg"]["ATLAS_LEVEL"]
    cbs = {c["label"]: c for c in st["bids_configs"]}
    maps = {lab: Maps(folder, lab, list(p), rh.read_labels(cbs[lab]), level)
            for lab, p in sorted(half_profiles.items())}
    refs = references(maps, sol)
    contrasts = {lab: run_contrasts(m, refs[lab]) for lab, m in maps.items()}
    rows_of = lambda sels: [{lab: np.array([maps[lab].keys.index(k) for k in sel[lab]]) for lab in maps}  # noqa: E731
                            for sel in sels]
    kept, age = rows_of(rh.kept_by_half(st, half_profiles, log)), tree_ages(st)
    names = sorted({sol[lab] for lab in maps})
    log("  phylogenetic weights: " + "; ".join(f"{s} from " + ", ".join(f"{o} {w:.2f}" for o, w in phylo_weights(
        s, [o for o in names if o != s], age).items()) for s in names))
    with phylogenetic_target(age):
        kept_phylo = rows_of(rh.kept_by_half(st, half_profiles, log))
    per, summary, null, median = evaluate(contrasts, kept, sol, n_draws)
    per["reference"] = [" + ".join(refs[lab][2]) if refs[lab][2] != [lab] else "own runs, other half"
                        for lab in per["dataset"]]
    per["n_voxels"] = [maps[lab].sel.size for lab in per["dataset"]]
    per["share_of_cortex"] = [maps[lab].share for lab in per["dataset"]]      # low = a run with a small mask
    second = second_rule(maps, contrasts, kept, kept_phylo, sol, cbs, n_draws)
    images = {lab: {name: m.image(np.mean([m.mean(rows[h], ("half2", "half1")[h]) for h in (0, 1)], axis=0))
                    for name, rows in (("kept", [k[lab] for k in kept]),
                                       ("phylo", [k[lab] for k in second["kept"]]), ("random", median[lab]))}
              for lab, m in maps.items()}
    return dict(per=per, summary=summary, null=null, images=images, contrasts=contrasts, maps=maps, kept=kept,
                second=second)


# ── figure ──────────────────────────────────────────────────────────────────────────────────────────────────
def surface_pngs(images, st, out):
    """{(label, 'kept' | 'phylo' | 'random'): png}: inflated surfaces of Fig. 5, maps centred as in Fig. 5, one colour
    range per dataset."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    files = {}
    for lab, gs in images.items():
        for g, img in gs.items():
            p = os.path.join(out, "group_maps", lab, g, f"{lab}_{g}.nii.gz")   # one folder per map (_oversampled)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            nib.save(img, p)
            files.setdefault(lab, {})[g] = p
    levels = srf.mean_levels(sri, files, st["bids_configs"], st["anat_common"], st["cfg"]["ATLAS_LEVEL"])
    return srf.render_common_scale(sri, os.path.join(out, "surfaces"), files, st["species_of_label"], levels=levels)[0]


def _crop(paths):
    """Images of one dataset, cut to the box that holds the brains of all of them (white background)."""
    from matplotlib.image import imread
    ims = [imread(p)[..., :3] for p in paths]
    if len({im.shape for im in ims}) > 1:
        return ims
    ink = np.any([(im < 0.98).any(-1) for im in ims], axis=0)
    r, c = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
    return [im[r[0]:r[-1] + 1, c[0]:c[-1] + 1] for im in ims] if r.size else ims


def draw(per, null, pngs, path_no_ext, note=None, second=None):
    """second: table of the second criterion, adds its maps and markers. a, kept and random map of every dataset with its contrast; b, contrast of the kept runs against the draws."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Paper.analysis import paper_style as ps
    t = per.set_index("dataset")
    labels = ps.dataset_sort(list(t.index), t["species"].to_dict())
    groups = {"kept": "selected", "random": "random"}
    if second is not None:
        t["contrast_phylo"] = second.set_index("dataset")["contrast_phylo"]
        groups = {"kept": "selected", "phylo": "phylogenetic weights", "random": "random"}
    n_g = len(groups)
    names = {lab: f"{t.loc[lab, 'species']} {ps.dataset_short(lab, t.loc[lab, 'species'])}" for lab in labels}
    with plt.rc_context(ps.PAPER_RC):
        show = [lab for lab in labels if all((lab, g) in pngs for g in groups)]
        n_row = -(-len(show) // 2)
        h_a, h_b = (24 if n_g == 2 else 18) * n_row, 48
        fig = plt.figure(figsize=(ps.WIDTH_2COL, (h_a + h_b + 14) * ps.MM))
        gs = fig.add_gridspec(2 if show else 1, 1, height_ratios=[h_a, h_b] if show else None, hspace=0.12,
                              left=0.065, right=0.995, top=0.965 if n_g == 2 else 0.95, bottom=0.12)
        if show:
            ga = gs[0].subgridspec(n_row, 2 * n_g + 1, width_ratios=[1] * n_g + [0.08] + [1] * n_g, wspace=0.04,
                                   hspace=0.38 if n_g == 2 else 0.5)
            for i, lab in enumerate(show):
                for j, (g, im) in enumerate(zip(groups, _crop([pngs[(lab, g)] for g in groups]))):
                    ax = fig.add_subplot(ga[i // 2, (n_g + 1) * (i % 2) + j])
                    ax.imshow(im, interpolation="lanczos")
                    ax.axis("off")
                    ax.text(0.5, -0.04, f"{t.loc[lab, 'contrast_' + g]:.2f}", transform=ax.transAxes, ha="center",
                            va="top", fontsize=6, fontweight="bold" if g == "kept" else "normal")
                    if j == 0:
                        ax.text(0.0, 1.04, names[lab], transform=ax.transAxes, ha="left", va="bottom", fontsize=6)
                    if i < 2:
                        # three maps: narrow, the name of the group goes above the name of the dataset
                        side = j == 0 and n_g == 2
                        ax.text(1.0 if side else 0.5, 1.04 if n_g == 2 else 1.22, groups[g], transform=ax.transAxes,
                                ha="right" if side else "center", va="bottom", fontsize=6)
            fig.text(0.004, 0.985, "a", fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold", va="top")
        ax = fig.add_subplot(gs[-1])
        dx = 0.0 if second is None else 0.17
        for x, lab in enumerate(labels):
            c = ps.dataset_color(lab, t.loc[lab, "species"])
            ps.violin(ax, null[lab], x, ps.VIOLIN_GREY, width=0.75, alpha=0.6)
            ax.plot(x - dx, t.loc[lab, "contrast_kept"], ls="", marker=ps.dataset_marker(lab, t.loc[lab, "species"]),
                    ms=4.5, mfc=c if t.loc[lab, "p_random"] < 0.05 else "white", mec=c, mew=0.9, zorder=5)
            if second is not None:
                ax.plot(x + dx, t.loc[lab, "contrast_phylo"], ls="", marker="_", ms=8, mec="black", mew=1.6,
                        zorder=6)
        ax.axhline(0, color="#999999", lw=0.5, zorder=0)
        if second is not None:
            ax.plot([], [], ls="", marker="o", ms=4.5, mfc="#777777", mec="#777777", label="selected")
            ax.plot([], [], ls="", marker="_", ms=8, mec="black", mew=1.6, label="phylogenetic weights")
            ax.legend(frameon=False, fontsize=6, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, borderaxespad=0)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels([names[lab].replace(" ", "\n", 1).replace("_", "\n") for lab in labels])
        ax.set_xlim(-0.6, len(labels) - 0.4)
        ax.set_ylabel("Network contrast (Fisher z, in − out)")
        if show:
            fig.text(0.004, ax.get_position().y1 + 0.012, "b", fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold",
                     va="bottom")
        if note:
            fig.text(0.995, 0.995, note, ha="right", va="top", fontsize=6, color="#999999")
        out = ps.save(fig, path_no_ext)
        plt.close(fig)
    return out


def second_caption(s):
    return (
        "As the figure network_contrast, with the runs selected with phylogenetic weights: same selection, but the "
        "target of a species is the profile predicted from the other species by a Brownian model on the dated tree, "
        "instead of their median. b, Black line, contrast of these runs. Mean over datasets: gain over random runs "
        f"{s['gain_sd_phylo']:.2f} SD across runs (P = {s['p_phylo']:.4f}); difference with equal weights "
        f"{s['difference_sd']:.2f} SD (one-sided 95% lower limit {s['lower_95']:.2f}).\n")


def caption(per, summary, n_draws):
    own = [r.dataset for r in per.itertuples() if r.reference == "own runs, other half"]
    return (
        "Network contrast of the selected runs, on the half of the runs that the selection has not used. "
        "a, Retrosplenial seed map (mean Fisher z) of the selected runs and of as many random runs of the same "
        "dataset (the draw whose contrast is the median of the draws). The runs were selected on one half of their "
        "volumes and mapped on the other half (mean of the two directions). One symmetric colour range per dataset; "
        "colours are not comparable across datasets. Maps centred as in Fig. 5 (the contrast does not change). Number under each map, network contrast: mean Fisher z in the "
        f"network minus mean Fisher z in the rest of the cortex; for the random runs, mean of the {n_draws:,} draws. "
        f"The network is the {NETWORK_SHARE:.0%} of the cortex most correlated with the seed in the map of all runs "
        "(no selection) of the other datasets of the species"
        + (f"; for the species with one dataset ({', '.join(own)}), in the map of all its runs on the half used by "
           "the selection" if own else "")
        + f". Voxels closer to the seed than {SEED_MARGIN_FWHM:g} times the smoothing kernel (FWHM) are left out. "
        f"b, Contrast of the selected runs (marker; filled when at most 5% of the draws are as high) and of the "
        f"{n_draws:,} draws of as many random runs (violin; lines, quartiles). The contrast was higher with the "
        f"selected runs in {summary['n_datasets_higher']} of {summary['n_datasets']} datasets and "
        f"{summary['n_species_higher']} of {summary['n_species']} species (mean gain "
        f"{summary['gain_sd']:.2f} SD across runs; P = {summary['p_random']:.4f}, share of the draws with a mean "
        "gain over datasets at least as high).\n")


# ── command line ────────────────────────────────────────────────────────────────────────────────────────────
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?", help="selection root (default: OUTPUT_ROOT of config_ednix)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--smooth", default="auto", help="smoothSBA of the launchers: 'auto' or mm (default auto)")
    ap.add_argument("--out", help="output folder (default <root>/run_network_contrast)")
    ap.add_argument("--processing", default="", help="second post_treatment_method of the launchers, e.g. "
                    "fMRIPrep_style_GS (default: main processing)")
    ap.add_argument("--recompute", action="store_true", help="recompute the maps of the runs")
    ap.add_argument("--no-surfaces", action="store_true", help="no surface render (wb_command): panel b only")
    a = ap.parse_args(argv)
    log = rh.Lines(["network contrast of the selected runs, on the unused half"])
    root, st = rh.load_checked(a.root, log)
    rh.PROCESSING = a.processing                                       # read by run_files, also in the forked workers
    log(f"processing: {a.processing or 'main'}")
    out = a.out or os.path.join(root, "run_network_contrast" + (f"_{a.processing}" if a.processing else ""))
    folder = os.path.join(out, "maps")
    os.makedirs(folder, exist_ok=True)
    halves, table = rh.cached(os.path.join(out, "half_profiles.pkl"), dict(saved=st.get("saved"), smooth=a.smooth, v=3,
                                                                      processing=a.processing),
                              a.recompute, lambda: rh.map_runs(partial(_one_run, folder), st, a.jobs, a.smooth, log), log)
    for r in table[table["excluded"] != ""].itertuples():
        log(f"    excluded: {r.label} {r.run} ({r.excluded})")
    res = analyse(st, halves, folder, a.draws, log)
    per, s = res["per"], res["summary"]
    log("\nper dataset\n" + per.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    log(f"\nall datasets: higher with the kept runs in {s['n_datasets_higher']}/{s['n_datasets']} datasets, "
        f"{s['n_species_higher']}/{s['n_species']} species; mean gain {s['gain_sd']:+.3f} SD across runs, "
        f"P (random draws) {s['p_random']:.4f}")
    b = res["second"]
    v = b["summary"]
    show = lambda t: t.to_string(index=False, float_format=lambda x: f"{x:.3f}")  # noqa: E731
    log("\n== second rule: phylogenetic weights\n" + show(b["per"]))
    log(f"\nall datasets: gain over random runs {v['gain_sd_phylo']:+.3f} SD, P {v['p_phylo']:.4f}; difference "
        f"with equal weights {v['difference_sd']:+.3f} SD, one-sided 95 % lower limit {v['lower_95']:+.3f}\n"
        f"  1. better than chance: {'yes' if v['better_than_chance'] else 'NO'}\n"
        f"  2. better than equal weights: {'yes' if v['better_than_equal'] else 'NOT SHOWN'}\n"
        f"  -> {'phylogenetic weights ADOPTED' if v['adopted'] else 'EQUAL WEIGHTS STAY'}")
    log("\ndescriptive, groups of species written beforehand\n" + show(b["groups"]))
    if len(b["states"]):
        log("\ndescriptive, random runs with the same number of runs per arousal state\n" + show(b["states"]))
    with pd.ExcelWriter(os.path.join(out, "run_network_contrast.xlsx")) as xw:
        per.to_excel(xw, sheet_name="per_dataset", index=False)
        pd.DataFrame([s]).to_excel(xw, sheet_name="all_datasets", index=False)
        b["per"].to_excel(xw, sheet_name="second_rule", index=False)
        pd.DataFrame([v]).to_excel(xw, sheet_name="second_all_datasets", index=False)
        b["groups"].to_excel(xw, sheet_name="second_groups", index=False)
        b["states"].to_excel(xw, sheet_name="second_states", index=False)
        pd.concat([pd.DataFrame(dict(dataset=lab, run=["/".join(k) for k in res["maps"][lab].keys],
                                     contrast_half1=c[:, 0], contrast_half2=c[:, 1],
                                     kept_on_half1=np.isin(np.arange(len(c)), res["kept"][0][lab]),
                                     kept_on_half2=np.isin(np.arange(len(c)), res["kept"][1][lab]),
                                     phylo_on_half1=np.isin(np.arange(len(c)), b["kept"][0][lab]),
                                     phylo_on_half2=np.isin(np.arange(len(c)), b["kept"][1][lab])))
                   for lab, c in res["contrasts"].items()]).to_excel(xw, sheet_name="runs", index=False)
    with open(os.path.join(out, "run_network_contrast.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    pngs = {} if a.no_surfaces else surface_pngs(res["images"], st, out)
    missing = sorted({lab for lab in res["images"] if not {(lab, g) for g in res["images"][lab]} <= set(pngs)})
    if missing and not a.no_surfaces:
        print(f"[WARN] no surface render, left out of panel a: {missing}")
    draw(per, res["null"], pngs, os.path.join(out, "network_contrast"))
    with open(os.path.join(out, "network_contrast_caption.txt"), "w", encoding="utf-8") as f:
        f.write(caption(per, s, a.draws))
    draw(per, res["null"], pngs, os.path.join(out, "network_contrast_phylo"), second=b["per"])
    with open(os.path.join(out, "network_contrast_phylo_caption.txt"), "w", encoding="utf-8") as f:
        f.write(second_caption(v))
    print(f"\n[saved] {out}\nEND_NETWORK_CONTRAST")


if __name__ == "__main__":
    main()
