"""Panels of the paper Figure 4 and of its Supp. Fig. 14 (sections figure4 / supp14 of
paper_stats and paper_figures, 2026-11-29). One key message:
  "Retrosplenial connectivity follows a profile shared by mammals, its departures follow
   the phylogeny, and EDNiX measures them reproducibly from one site to another."

  a  common profile + every dataset over its LOSO consensus (figure4_panels.
     fig4a_common_profile, unchanged drawing; all-runs 3D maps as b-d)
  b  departures follow the tree: K_mult of the all-runs maps (profiles and LOSO residuals)
     against its exact null over the 7! species permutations
  c  each species has its signature: dataset x dataset similarity of the residuals
  d  reproducible across sites, harmonised by the selection: sibling hits vs their null
     (species labels shuffled over datasets) | amplitude ratio same / between species,
     selected vs random runs of the same number
Supp. 14: a proximity of every dataset, row by row; b similarity of the raw profiles;
     c K_mult with the datasets as tips (all / random / selected runs)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from Paper.analysis import paper_style as ps  # noqa: E402
from Paper.analysis.fig4_maps import figures as ff4  # noqa: E402

MM = ps.MM
INK, RED, GREY = ff4.INK, "#C0392B", ff4.GREY
FS = 5.5


def panel_b(ph, out, width_mm=80, height_mm=55):
    obs = ph["obs"]["all runs"]
    with ff4._style():
        fig, ax = plt.subplots(figsize=(width_mm * MM, height_mm * MM))
        for j, (key, color, lab) in enumerate((("K_raw", INK, "profiles"),
                                               ("K_resLOSO", RED, "residuals"))):
            k, p, null = obs[key]
            ax.hist(null, bins=60, color=color, alpha=0.25, density=True, lw=0)
            ax.axvline(k, color=color, lw=1.0)
            ax.text(0.02, 0.98 - 0.13 * j, f"{lab}: K = {k:.2f}, {ff4._ptxt(p)}", color=color,
                    fontsize=FS - 0.2, va="top", transform=ax.transAxes, bbox=ff4._BOX)
        ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
        ax.set_xlabel("Multivariate K (Adams 2014)")
        ax.set_ylabel("Density (7! species permutations)")
        ax.set_title("Departures follow the phylogeny", loc="left", fontweight="bold")
        return ff4._save(fig, out)


def _matrix(D, sol, out, title, width_mm=80, height_mm=62):
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    with ff4._style():
        fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
        side = 40.0
        ax = fig.add_axes([24.0 / width_mm, 4.0 / height_mm, side / width_mm, side / height_mm])
        cax = fig.add_axes([(24.0 + side + 1.5) / width_mm, 4.0 / height_mm, 1.2 / width_mm,
                            side / height_mm])
        f4._matrix_r(ax, cax, D, sol)
        ax.set_title(title, loc="left", fontweight="bold", pad=22)
        return ff4._save(fig, out)


def panel_c(ctx, pr, out):
    return _matrix(pr["D_res"], ctx.c["species_of_label"], out,
                   "Each species has its signature (common profile removed)")


def _sibling_axis(ax, s):
    vals, cnt = np.unique(s["null_hits"], return_counts=True)
    ax.bar(vals, cnt / cnt.sum(), color=GREY, width=0.8, lw=0)
    ax.axvline(s["hits"], color=RED, lw=1.0)
    ax.set_xlim(-0.6, s["n_sibling"] + 0.6)
    ax.set_xticks(range(0, s["n_sibling"] + 1))
    ax.set_xlabel(f"Datasets whose nearest dataset\nis of their species (of {s['n_sibling']})")
    ax.set_ylabel("Share of label shuffles")
    ax.text(0.55, 0.97, f"observed {s['hits']}/{s['n_sibling']}\n{ff4._ptxt(s['p_hits'])}",
            transform=ax.transAxes, ha="center", va="top", color=RED, fontsize=FS - 0.3,
            bbox=ff4._BOX)


def panel_d(sib, am, out, kind="res", width_mm=183, height_mm=50):
    with ff4._style():
        fig, (ax, ax2) = plt.subplots(1, 2, figsize=(width_mm * MM, height_mm * MM),
                                      gridspec_kw=dict(wspace=0.35))
        _sibling_axis(ax, sib[("all runs", kind)])
        ax.set_title("Reproducible across sites", loc="left", fontweight="bold")
        ff4._ratio_panel(ax2, am, "Selection harmonises the datasets of a species")
        ax2.set_xlabel("Amplitude difference, same / between species")
        return ff4._save(fig, out)


def supp14_matrix(ctx, pr, out):
    return _matrix(pr["D"], ctx.c["species_of_label"], out, "Profiles (common profile kept)")


def supp14_kdataset(dk, out, width_mm=90, height_mm=50, eps=None):
    eps = dk["eps"][0] if eps is None else eps
    with ff4._style():
        fig, axes = plt.subplots(1, 2, figsize=(width_mm * MM, height_mm * MM),
                                 gridspec_kw=dict(wspace=0.6), sharey=False)
        for ax, kind, title in ((axes[0], "raw", "Profiles"), (axes[1], "resLOSO", "Residuals")):
            r = dk["res"][(kind, eps)]
            rnd = r["random"]
            if len(rnd):
                ax.boxplot([rnd], positions=[1], widths=0.5, showfliers=False,
                           medianprops=dict(color=INK, lw=0.8), boxprops=dict(color=GREY),
                           whiskerprops=dict(color=GREY), capprops=dict(color=GREY))
            ax.scatter([0], [r["all"][0]], s=14, facecolors="white", edgecolors=INK, zorder=3)
            ax.scatter([2], [r["selected"][0]], s=14, color=RED, zorder=3)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["all", "random", "selected"], rotation=30, ha="right",
                               rotation_mode="anchor")
            ax.set_xlim(-0.6, 2.6)
            ax.set_ylabel(f"K, datasets as tips ({eps:g} Mya)")
            if np.isfinite(r["p_size"]):
                ax.text(0.03, 0.98, f"selected vs random\n{ff4._ptxt(r['p_size'])}",
                        transform=ax.transAxes, va="top", fontsize=FS - 0.6, bbox=ff4._BOX)
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, hi + 0.3 * (hi - lo))
            ax.set_title(title, loc="left", fontweight="bold")
        return ff4._save(fig, out)
