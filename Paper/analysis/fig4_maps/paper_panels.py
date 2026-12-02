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
     over datasets) is in the tables and the legend, not on the figure
  d  the selection is not circular: held-out split-half test (runs chosen on half of the
     regions, measured on the other half, vs random runs of the same number)
  e  the selection harmonises the sites: amplitude ratio same / between species,
     selected vs random runs
Supp. 12: a proximity of every dataset, row by row; b similarity of the raw profiles
(K with the datasets as tips is computed for the tables only: selected vs random n.s.)
Panels carry no titles (journal style); the legend says what each one shows.
2026-12-02 (Clément): b and c drawn as ONE figure (panel_bc) so that the lower edge of the matrix is level with the
x axis of b; matrix names on the left only (species colour strip above the columns); d narrower, its two pairs of
columns closer; a with larger dataset radars (figure4_panels.fig4a_common_profile wrap_cols).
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
    """b alone (standalone use; the paper figure draws b with c: panel_bc)."""
    with ff4._style():
        fig, ax = plt.subplots(figsize=(width_mm * MM, height_mm * MM))
        _hist_b(ax, ph)
        return ff4._save(fig, out)


def _hist_b(ax, ph):
    obs = ph["obs"]["all runs"]
    for j, (key, color, lab) in enumerate((("K_raw", INK, "profiles"),
                                           ("K_resLOSO", RED, "residuals"))):
        k, p, null = obs[key]
        ax.hist(null, bins=60, color=color, alpha=0.25, density=True, lw=0)
        ax.axvline(k, color=color, lw=1.0)
        ax.text(0.02, 0.98 - 0.11 * j, f"{lab}: K = {k:.2f}, {ff4._ptxt(p)}", color=color,
                fontsize=FS - 0.2, va="top", transform=ax.transAxes, bbox=ff4._BOX)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
    ax.set_xlabel("Multivariate K")
    ax.set_ylabel("Density")


BC_WIDTH_MM, BC_SIDE_MM = 183.0, 56.0     # b + c: total width, side of the matrix (b is as tall)


def panel_bc(ph, ctx, pr, out, width_mm=BC_WIDTH_MM, side=BC_SIDE_MM):
    """b (K_mult) and c (residual similarity) in ONE figure: the axes of b are exactly as tall as the matrix and share
    its lower edge (Clément 2026-12-02: bottom of c level with the x axis of b). Letters b and c drawn here."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    bottom, top_pad = 11.0, 3.5                     # x tick labels + x label of b; room for the species strip
    H = bottom + side + top_pad
    cbar_w, cbar_gap, cbar_lab = 1.4, 1.5, 7.0
    xm = width_mm - cbar_lab - cbar_w - cbar_gap - side          # left edge of the matrix
    xb, wb = 11.0, xm - 11.0 - 30.0                              # b axes; 30 mm: matrix row names + gap
    with ff4._style():
        fig = plt.figure(figsize=(width_mm * MM, H * MM))
        axb = fig.add_axes([xb / width_mm, bottom / H, wb / width_mm, side / H])
        _hist_b(axb, ph)
        ax = fig.add_axes([xm / width_mm, bottom / H, side / width_mm, side / H])
        cax = fig.add_axes([(xm + side + cbar_gap) / width_mm, bottom / H, cbar_w / width_mm, side / H])
        f4._matrix_r(ax, cax, pr["D_res"], ctx.c["species_of_label"], diverging=True, frame=True,
                     top_labels=False)
        for letter, x in (("b", 0.0), ("c", xb + wb + 6.0)):
            fig.text(x / width_mm, 1.0, letter, fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold",
                     va="top", ha="left")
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


def panel_c(ctx, pr, out):
    """Residual similarity of the all-runs maps (sibling test: tables and legend)."""
    return _matrix(pr["D_res"], ctx.c["species_of_label"], out, diverging=True)


D_GROUP_STEP = 1.9          # x of the second random/selected pair (was 2.6: empty band between the pairs)
MEASURES = (("rel", "Runs of a dataset\nwith each other\n(median run-run r)"),
            ("conv", "Dataset profile\nvs other species\n(r with LOSO consensus)"))


def _heldout_axis(ax, ho, sol_color):
    """Per dataset: mean of random draws -> selected runs, both on the test half only;
    P = selected vs random draws (mean over datasets)."""
    pdt = ho["per_dataset"]
    for g, (m, lab) in enumerate(MEASURES):
        x0 = D_GROUP_STEP * g
        for r in pdt.itertuples():
            col = sol_color(r.species)
            y = (getattr(r, f"{m}_random"), getattr(r, f"{m}_selected"))
            ax.plot([x0, x0 + 1], y, color=col, lw=0.7, alpha=0.9)
            ax.plot([x0, x0 + 1], y, ls="", marker="o", ms=2.4, color=col, mec="white",
                    mew=0.3, zorder=3)
        ax.text(x0 + 0.5, 1.0, ff4._ptxt(ho[m]["p_size"]), transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=FS - 0.4)
    ax.set_xticks([0, 1, D_GROUP_STEP, D_GROUP_STEP + 1])
    ax.set_xticklabels(["random", "selected"] * 2, fontsize=FS - 0.5)
    for g, (m, lab) in enumerate(MEASURES):
        ax.text(D_GROUP_STEP * g + 0.5, -0.14, lab, transform=ax.get_xaxis_transform(), ha="center",
                va="top", fontsize=FS - 0.3)
    ax.set_xlim(-0.35, D_GROUP_STEP + 1.35)
    ax.set_ylabel("r on regions not used\nby the selection")


def panel_d(ho, out, width_mm=66, height_mm=46):
    """Held-out split-half test of the selection."""
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    with ff4._style():
        fig, ax = plt.subplots(figsize=(width_mm * MM, height_mm * MM))
        _heldout_axis(ax, ho, fsp._tcol)
        fig.subplots_adjust(left=0.2, bottom=0.32, top=0.9, right=0.98)
        return ff4._save(fig, out)


def panel_e(am, out, width_mm=110, height_mm=46):
    """Harmonisation: amplitude ratio same / between species, selected vs random runs."""
    with ff4._style():
        fig, ax = plt.subplots(figsize=(width_mm * MM, height_mm * MM))
        ff4._ratio_panel(ax, am, "")
        ax.set_xlabel("Amplitude difference, same / between species")
        ax.set_ylabel("Density")
        fig.subplots_adjust(left=0.18, bottom=0.3, top=0.88, right=0.97)
        return ff4._save(fig, out)


def supp12_matrix(ctx, pr, out):
    """Supp. Fig. 12b: similarity of the raw profiles (common profile kept)."""
    return _matrix(pr["D"], ctx.c["species_of_label"], out)
