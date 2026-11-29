"""Panels of the paper Figure 4 and of its Supp. Fig. 12 (sections figure4 / supp12 of
paper_stats and paper_figures, 2026-11-29). One key message:
  "Retrosplenial connectivity follows a profile shared by mammals, its departures follow
   the phylogeny, and EDNiX measures them reproducibly from one site to another."

  a  common profile + every dataset over its LOSO consensus (figure4_panels.
     fig4a_common_profile, unchanged drawing; all-runs 3D maps as b-d)
  b  departures follow the tree: K_mult of the all-runs maps (profiles and LOSO residuals)
     against its exact null over the 7! species permutations
  c  each species has its signature, reproducible across sites: dataset x dataset
     similarity of the residuals (scale centred on 0, same-species blocks framed); the
     sibling test (nearest dataset of the same species, null = species labels shuffled
     over datasets) is written under the matrix
  d  the selection is not circular and harmonises: held-out split-half test (runs chosen
     on half of the regions, measured on the other half, vs random runs of the same
     number) | amplitude ratio same / between species, selected vs random runs
Supp. 12: a proximity of every dataset, row by row; b similarity of the raw profiles
(K with the datasets as tips is computed for the tables only: selected vs random n.s.)
Panels carry no titles (journal style); the legend says what each one shows.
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


def panel_b(ph, out, width_mm=75, height_mm=62):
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
        return ff4._save(fig, out)


def _matrix(D, sol, out, width_mm=90, height_mm=96, side=62.0, diverging=False, note=None):
    """Dataset x dataset r, as large as the panel allows (names on two sides); same-species
    blocks framed; optional one-line note under the matrix."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    with ff4._style():
        fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
        x0, y0 = 22.0, 9.0
        ax = fig.add_axes([x0 / width_mm, y0 / height_mm, side / width_mm, side / height_mm])
        cax = fig.add_axes([(x0 + side + 1.5) / width_mm, y0 / height_mm, 1.4 / width_mm,
                            side / height_mm])
        f4._matrix_r(ax, cax, D, sol, diverging=diverging, frame=True)
        if note:
            fig.text((x0 + side / 2) / width_mm, 2.0 / height_mm, note, ha="center",
                     va="bottom", fontsize=FS - 0.2)
        return ff4._save(fig, out)


def _sibling_note(s):
    return (f"nearest dataset of the same species: {s['hits']}/{s['n_sibling']} datasets "
            f"(label shuffles: median {s['null_hits_median']:.0f}, {ff4._ptxt(s['p_hits'])})")


def panel_c(ctx, pr, sib, out):
    """Residual similarity of the all-runs maps + sibling test of the SAME profiles."""
    return _matrix(pr["D_res"], ctx.c["species_of_label"], out, diverging=True,
                   note=_sibling_note(sib[("all runs", "res")]))


MEASURES = (("rel", "Run-to-run r\nwithin dataset"),
            ("conv", "Dataset profile vs\nother species (r)"))


def _heldout_axis(ax, ho, sol_color):
    """Per dataset: mean of random draws -> selected runs, both on the test half only."""
    pdt = ho["per_dataset"]
    for g, (m, lab) in enumerate(MEASURES):
        x0 = 2.6 * g
        for r in pdt.itertuples():
            col = sol_color(r.species)
            y = (getattr(r, f"{m}_random"), getattr(r, f"{m}_selected"))
            ax.plot([x0, x0 + 1], y, color=col, lw=0.7, alpha=0.9)
            ax.plot([x0, x0 + 1], y, ls="", marker="o", ms=2.4, color=col, mec="white",
                    mew=0.3, zorder=3)
        res = ho[m]
        ax.text(x0 + 0.5, 1.0, f"{res['n_improved']}/{len(pdt)} up\n{ff4._ptxt(res['p_size'])}",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FS - 0.4)
    ax.set_xticks([0, 1, 2.6, 3.6])
    ax.set_xticklabels(["random", "selected"] * 2, fontsize=FS - 0.5)
    for g, (m, lab) in enumerate(MEASURES):
        ax.text(2.6 * g + 0.5, -0.16, lab, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=FS - 0.3)
    ax.set_xlim(-0.4, 4.0)
    ax.set_ylabel("r on held-out regions")


def panel_d(ho, am, out, width_mm=183, height_mm=52):
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    sol_color = fsp._tcol
    with ff4._style():
        fig, (ax, ax2) = plt.subplots(1, 2, figsize=(width_mm * MM, height_mm * MM),
                                      gridspec_kw=dict(wspace=0.35))
        _heldout_axis(ax, ho, sol_color)
        ff4._ratio_panel(ax2, am, "")
        ax2.set_xlabel("Amplitude difference, same / between species")
        fig.subplots_adjust(bottom=0.3, top=0.85)
        return ff4._save(fig, out)


def supp12_matrix(ctx, pr, out):
    """Supp. Fig. 12b: similarity of the raw profiles (common profile kept)."""
    return _matrix(pr["D"], ctx.c["species_of_label"], out)
