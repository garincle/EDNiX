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
with its caption (network_contrast_caption.txt), maps/ (one .npz per run, reused unless --recompute), group_maps/.
"""
import argparse
import os
import sys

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


# ── maps of every run ───────────────────────────────────────────────────────────────────────────────────────
def map_file(folder, label, key):
    return os.path.join(folder, label, "__".join(rh.skey(key)).replace(os.sep, "_") + ".npz")


def make_worker(folder):
    """Worker of run_half_selection.map_runs: profiles of the two halves, and the seed maps saved in `folder`."""
    global _FOLDER
    _FOLDER = folder
    return _one_run


def _one_run(job):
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
    path = map_file(_FOLDER, lab, key)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, half1=r[0].astype(np.float32), half2=r[1].astype(np.float32), whole=r[2].astype(np.float32),
             vox=np.flatnonzero(run["mask"]).astype(np.int32), shape=np.array(run["mask"].shape),
             affine=run["affine"], seed=np.flatnonzero(run["seed"]).astype(np.int32), fwhm=float(fwhm or 0.0),
             atlas=files["atlas"])
    label_df = rh.read_labels(cb)
    prof = tuple(rh.channel_profile(rh.map_image(m, run["mask"], run["affine"]), files["atlas"], label_df, cfg,
                                    spaces) for m in r[:2])
    return lab, key, prof, dict(label=lab, run="/".join(rh.skey(key)), n_volumes=run["n"], fwhm_mm=fwhm,
                                r_with_step11_map=run["r_rep"], excluded="")


def cortical_voxels(atlas_path, label_df, level):
    """Cortical voxels (boolean volume) of the atlas at the level of the profiles."""
    from atlases import Atlas_nomenclature as AN
    a = np.rint(np.squeeze(nib.load(atlas_path).get_fdata())).astype(int)
    if a.ndim == 4:
        a = a[..., level - 1]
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
        seed, n_in, fwhm = np.zeros(self.shape, bool), np.zeros(int(np.prod(self.shape)), int), 0.0
        for p in self.files:
            with np.load(p) as f:
                if tuple(f["shape"]) != self.shape or not np.allclose(f["affine"], self.affine, atol=1e-3):
                    raise RuntimeError(f"{label}: the runs are not all on the same grid ({p})")
                n_in[f["vox"]] += 1
                seed.ravel()[f["seed"]] = True
                fwhm = max(fwhm, float(f["fwhm"]))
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


def evaluate(contrasts, kept, species_of_label, n_draws=1000, seed=SEED):
    """contrasts {label: runs x 2}; kept ({label: rows chosen on half 1}, {label: rows chosen on half 2}).
    (table per dataset, summary of all datasets, {label: contrasts of the draws}, {label: rows of the median draw,
    one array per direction})."""
    labels = sorted(contrasts)
    rows, null, median, gain, gnull = [], {}, {}, [], []
    for j, lab in enumerate(labels):
        rng = np.random.default_rng([seed, j])
        c = contrasts[lab]
        # rows chosen on half h, measured on half 1 - h
        obs = np.mean([c[kept[h][lab], 1 - h].mean() for h in (0, 1)])
        # one permutation of the runs for both directions: the draws keep the overlap of the two kept groups, without
        # which their spread, hence P, would be too small
        picks = [[perm[kept[h][lab]] for h in (0, 1)] for perm in (rng.permutation(len(c)) for _ in range(n_draws))]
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


def analyse(st, half_profiles, folder, n_draws=1000, log=print):
    """dict(per, summary, null, images {label: {'kept': image, 'random': image}})."""
    sol, level = st["species_of_label"], st["cfg"]["ATLAS_LEVEL"]
    cbs = {c["label"]: c for c in st["bids_configs"]}
    maps = {lab: Maps(folder, lab, list(p), rh.read_labels(cbs[lab]), level)
            for lab, p in sorted(half_profiles.items())}
    refs = references(maps, sol)
    contrasts = {lab: run_contrasts(m, refs[lab]) for lab, m in maps.items()}
    kept = [{lab: np.array([maps[lab].keys.index(k) for k in sel[lab]]) for lab in maps}
            for sel in rh.kept_by_half(st, half_profiles, log)]
    per, summary, null, median = evaluate(contrasts, kept, sol, n_draws)
    per["reference"] = [" + ".join(refs[lab][2]) if refs[lab][2] != [lab] else "own runs, other half"
                        for lab in per["dataset"]]
    per["n_voxels"] = [maps[lab].sel.size for lab in per["dataset"]]
    per["share_of_cortex"] = [maps[lab].share for lab in per["dataset"]]      # low = a run with a small mask
    images = {lab: {name: m.image(np.mean([m.mean(rows[h], ("half2", "half1")[h]) for h in (0, 1)], axis=0))
                    for name, rows in (("kept", [k[lab] for k in kept]), ("random", median[lab]))}
              for lab, m in maps.items()}
    return dict(per=per, summary=summary, null=null, images=images, contrasts=contrasts, maps=maps, kept=kept)


# ── figure ──────────────────────────────────────────────────────────────────────────────────────────────────
def surface_pngs(images, species_of_label, out):
    """{(label, 'kept' | 'random'): png}: inflated surfaces of Fig. 5, one colour range per dataset."""
    from Statistics.Group_fMRI.run_selection import profiles as sri
    from Statistics.Group_fMRI.run_selection import surfaces as srf
    files = {}
    for lab, gs in images.items():
        for g, img in gs.items():
            p = os.path.join(out, "group_maps", lab, g, f"{lab}_{g}.nii.gz")   # one folder per map (_oversampled)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            nib.save(img, p)
            files.setdefault(lab, {})[g] = p
    return srf.render_common_scale(sri, os.path.join(out, "surfaces"), files, species_of_label)[0]


def _crop(paths):
    """Images of one dataset, cut to the box that holds the brains of all of them (white background)."""
    from matplotlib.image import imread
    ims = [imread(p)[..., :3] for p in paths]
    if len({im.shape for im in ims}) > 1:
        return ims
    ink = np.any([(im < 0.98).any(-1) for im in ims], axis=0)
    r, c = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
    return [im[r[0]:r[-1] + 1, c[0]:c[-1] + 1] for im in ims] if r.size else ims


def draw(per, null, pngs, path_no_ext, note=None):
    """a, kept and random map of every dataset with its contrast; b, contrast of the kept runs against the draws."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Paper.analysis import paper_style as ps
    t = per.set_index("dataset")
    labels = ps.dataset_sort(list(t.index), t["species"].to_dict())
    names = {lab: f"{t.loc[lab, 'species']} {ps.dataset_short(lab, t.loc[lab, 'species'])}" for lab in labels}
    with plt.rc_context(ps.PAPER_RC):
        show = [lab for lab in labels if (lab, "kept") in pngs and (lab, "random") in pngs]
        n_row = -(-len(show) // 2)
        h_a, h_b = 24 * n_row, 48
        fig = plt.figure(figsize=(ps.WIDTH_2COL, (h_a + h_b + 14) * ps.MM))
        gs = fig.add_gridspec(2 if show else 1, 1, height_ratios=[h_a, h_b] if show else None, hspace=0.12,
                              left=0.065, right=0.995, top=0.965, bottom=0.12)
        if show:
            ga = gs[0].subgridspec(n_row, 5, width_ratios=[1, 1, 0.08, 1, 1], wspace=0.04, hspace=0.38)
            for i, lab in enumerate(show):
                for j, (g, im) in enumerate(zip(("kept", "random"),
                                                _crop([pngs[(lab, "kept")], pngs[(lab, "random")]]))):
                    ax = fig.add_subplot(ga[i // 2, 3 * (i % 2) + j])
                    ax.imshow(im, interpolation="lanczos")
                    ax.axis("off")
                    ax.text(0.5, -0.04, f"{t.loc[lab, 'contrast_' + g]:.2f}", transform=ax.transAxes, ha="center",
                            va="top", fontsize=6, fontweight="bold" if g == "kept" else "normal")
                    if j == 0:
                        ax.text(0.0, 1.04, names[lab], transform=ax.transAxes, ha="left", va="bottom", fontsize=6)
                    if i < 2:
                        ax.text(1.0 if j == 0 else 0.5, 1.04, ("selected", "random")[j], transform=ax.transAxes,
                                ha="right" if j == 0 else "center", va="bottom", fontsize=6)
            fig.text(0.004, 0.985, "a", fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold", va="top")
        ax = fig.add_subplot(gs[-1])
        for x, lab in enumerate(labels):
            c = ps.dataset_color(lab, t.loc[lab, "species"])
            ps.violin(ax, null[lab], x, ps.VIOLIN_GREY, width=0.75, alpha=0.6)
            ax.plot(x, t.loc[lab, "contrast_kept"], ls="", marker=ps.dataset_marker(lab, t.loc[lab, "species"]),
                    ms=4.5, mfc=c if t.loc[lab, "p_random"] < 0.05 else "white", mec=c, mew=0.9, zorder=5)
        ax.axhline(0, color="#999999", lw=0.5, zorder=0)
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


def caption(per, summary, n_draws):
    own = [r.dataset for r in per.itertuples() if r.reference == "own runs, other half"]
    return (
        "Network contrast of the selected runs, on the half of the runs that the selection has not used. "
        "a, Retrosplenial seed map (mean Fisher z) of the selected runs and of as many random runs of the same "
        "dataset (the draw whose contrast is the median of the draws). The runs were selected on one half of their "
        "volumes and mapped on the other half (mean of the two directions). One symmetric colour range per dataset; "
        "colours are not comparable across datasets. Number under each map, network contrast: mean Fisher z in the "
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
    ap.add_argument("--recompute", action="store_true", help="recompute the maps of the runs")
    ap.add_argument("--no-surfaces", action="store_true", help="no surface render (wb_command): panel b only")
    a = ap.parse_args(argv)
    log = rh.Lines(["network contrast of the selected runs, on the unused half"])
    root, st = rh.load_checked(a.root, log)
    out = a.out or os.path.join(root, "run_network_contrast")
    folder = os.path.join(out, "maps")
    os.makedirs(folder, exist_ok=True)
    halves, table = rh.cached(os.path.join(out, "half_profiles.pkl"), dict(saved=st.get("saved"), smooth=a.smooth),
                              a.recompute, lambda: rh.map_runs(make_worker(folder), st, a.jobs, a.smooth, log), log)
    for r in table[table["excluded"] != ""].itertuples():
        log(f"    excluded: {r.label} {r.run} ({r.excluded})")
    res = analyse(st, halves, folder, a.draws, log)
    per, s = res["per"], res["summary"]
    log("\nper dataset\n" + per.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    log(f"\nall datasets: higher with the kept runs in {s['n_datasets_higher']}/{s['n_datasets']} datasets, "
        f"{s['n_species_higher']}/{s['n_species']} species; mean gain {s['gain_sd']:+.3f} SD across runs, "
        f"P (random draws) {s['p_random']:.4f}")
    with pd.ExcelWriter(os.path.join(out, "run_network_contrast.xlsx")) as xw:
        per.to_excel(xw, sheet_name="per_dataset", index=False)
        pd.DataFrame([s]).to_excel(xw, sheet_name="all_datasets", index=False)
        pd.concat([pd.DataFrame(dict(dataset=lab, run=["/".join(k) for k in res["maps"][lab].keys],
                                     contrast_half1=c[:, 0], contrast_half2=c[:, 1],
                                     kept_on_half1=np.isin(np.arange(len(c)), res["kept"][0][lab]),
                                     kept_on_half2=np.isin(np.arange(len(c)), res["kept"][1][lab])))
                   for lab, c in res["contrasts"].items()]).to_excel(xw, sheet_name="runs", index=False)
    with open(os.path.join(out, "run_network_contrast.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log) + "\n")
    pngs = {} if a.no_surfaces else surface_pngs(res["images"], st["species_of_label"], out)
    missing = sorted({lab for lab in res["images"] if not {(lab, "kept"), (lab, "random")} <= set(pngs)})
    if missing and not a.no_surfaces:
        print(f"[WARN] no surface render, left out of panel a: {missing}")
    draw(per, res["null"], pngs, os.path.join(out, "network_contrast"))
    with open(os.path.join(out, "network_contrast_caption.txt"), "w", encoding="utf-8") as f:
        f.write(caption(per, s, a.draws))
    print(f"\n[saved] {out}")


if __name__ == "__main__":
    main()
