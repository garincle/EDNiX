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


def _hist_b(ax, ph, line_step=0.11):
    obs = ph["obs"]["all runs"]
    for j, (key, color, lab) in enumerate((("K_raw", INK, "profiles"),
                                           ("K_resLOSO", RED, "residuals"))):
        k, p, null = obs[key]
        ax.hist(null, bins=60, color=color, alpha=0.25, density=True, lw=0)
        ax.axvline(k, color=color, lw=1.0)
        ax.text(0.02, 0.98 - line_step * j, f"{lab}: K = {k:.2f}, {ff4._ptxt(p)}", color=color,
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


# ── Figure 4 layout of 2026-12-04 (Clément): a+b, c+d, e+f+g, three rows of 183 mm ──────────────────────────────
#   a  dataset radars grouped by species (order of the matrices), 4 columns, legend underneath
#   b  K_mult of the all-runs maps (right of a)
#   c  common profile (IQR across species) with the spoke names
#   d  residual similarity matrix (unchanged)
#   e  held-out split-half test, one row per dataset: violin = random draws of as many runs, dot = selected
#   f  gap r same species (other site) - r different species: all runs, random (violin), selected
#   g  same on the residuals after regression on the LOSO consensus
ROW_W = 183.0
EFG_H_MM = 74.0                          # e/f/g row height (was 66)
A_COLS, A_CELL, A_STEP = 4, 30.5, 1.10   # a: radar = 0.92 cell (28 mm), rows 1.10 cell apart
CD_SIDE_MM, CD_H_MM = 66.0, 72.0          # c/d row: matrix side, row height (was 56 / 84: empty band around d)


def _fig4a_P(ctx, pr):
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    c = ctx.c
    common = c["common"]
    vf1 = ff.group_vectors(c["ana_species_profiles"], common, c["cfg"]["VALUE_COL"],
                           c["cfg"]["ZSCORE"]) if c.get("ana_species_profiles") else {}
    order = (ff._region_order(ff.consensus(vf1, c["species_of_label"]), common) if vf1
             else np.arange(len(common)))
    return f4.fig4a_prepare(pr["vecs"], pr["dist"], c["species_of_label"], common, order,
                            c.get("region_mask"), by_species=True)


def _letter(fig, letter, x_mm, y_mm, W, H):
    fig.text(x_mm / W, y_mm / H, letter, fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold", va="top", ha="left")


def panel_ab(ctx, pr, ph, out, width_mm=ROW_W):
    """a (dataset radars by species, 4 columns) and b (K_mult) on its right; the legend of a sits under b
    (Clément 2026-12-04 afternoon: no empty band under the radars, the figure must fit a portrait page)."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = _fig4a_P(ctx, pr)
    if P is None:
        return None
    n = len(P["pairs"])
    nrows = int(np.ceil(n / A_COLS))
    side, step, top = A_CELL * 0.92, A_CELL * A_STEP, 4.0
    H = top + nrows * step
    W = width_mm
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        for k in range(n):
            i, j = divmod(k, A_COLS)
            ax = fig.add_axes([(j * A_CELL + (A_CELL - side) / 2) / W, (H - top - (i + 1) * step + 0.8) / H,
                               side / W, side / H], projection="polar")
            f4.fig4a_dataset_radar(ax, P, k)
        xb = A_COLS * A_CELL + 11.0
        leg_h = 15.0                                      # 6 legend lines of a, one column, under b
        fig.legend(handles=f4.fig4a_handles(P["n_sp"]), loc="lower left", ncol=1, fontsize=5, frameon=False,
                   bbox_to_anchor=((xb - 10.0) / W, 0.3 / H), handlelength=1.8, labelspacing=0.35,
                   borderaxespad=0.0)
        fig.text((xb - 10.0) / W, (leg_h + 0.6) / H, "a:", fontsize=5, fontweight="bold", va="bottom")
        yb0 = leg_h + 12.0                                # legend + x tick labels + 2-line x label of b
        hb = H - top - 4.0 - yb0
        axb = fig.add_axes([xb / W, yb0 / H, (W - xb - 1.0) / W, hb / H])
        _hist_b(axb, ph, line_step=0.05)
        axb.set_xlabel("Multivariate K\n(null: species permuted on the tree)")
        _letter(fig, "a", 0.0, H, W, H)
        _letter(fig, "b", xb - 9.0, H, W, H)
        return ff4._save(fig, out)


def panel_cd(ctx, pr, out, width_mm=ROW_W, side=CD_SIDE_MM, height_mm=CD_H_MM):
    """c (common profile, spoke names) and d (residual similarity, as panel_bc's matrix). The matrix fills the
    row height (side = height - colour strip - margin), the radar takes the rest of the width."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = _fig4a_P(ctx, pr)
    W, H = width_mm, height_mm
    cbar_w, cbar_gap, cbar_lab, names = 1.4, 1.5, 7.0, 31.0
    xm = W - cbar_lab - cbar_w - cbar_gap - side
    ym = 1.0
    lab = 11.5                                            # room for the spoke names around the radar
    r_mm = min(xm - names - 2 * lab, H - 2 * lab + 2.0)
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        if P is not None:
            x_r = (xm - names - r_mm) / 2
            bax = fig.add_axes([x_r / W, (H - r_mm) / 2 / H, r_mm / W, r_mm / H], projection="polar")
            f4.fig4a_common_radar(bax, P)
        ax = fig.add_axes([xm / W, ym / H, side / W, side / H])
        cax = fig.add_axes([(xm + side + cbar_gap) / W, ym / H, cbar_w / W, side / H])
        f4._matrix_r(ax, cax, pr["D_res"], ctx.c["species_of_label"], diverging=True, frame=True, top_labels=False)
        _letter(fig, "c", 0.0, H, W, H)
        _letter(fig, "d", xm - names, H, W, H)
        return ff4._save(fig, out)


def _violin(ax, data, pos, horizontal, width):
    data = np.asarray(data, float)
    data = data[np.isfinite(data)]
    if data.size < 2:
        return
    kw = dict(positions=[pos], widths=width, showextrema=False, showmedians=False)
    try:
        v = ax.violinplot([data], orientation="horizontal" if horizontal else "vertical", **kw)
    except TypeError:                                     # matplotlib < 3.10
        v = ax.violinplot([data], vert=not horizontal, **kw)
    for b in v["bodies"]:
        b.set_facecolor(GREY)
        b.set_edgecolor("none")
        b.set_alpha(0.45)
    med, h = float(np.median(data)), width * 0.25
    if horizontal:
        ax.plot([med, med], [pos - h, pos + h], color="#555555", lw=0.7)
    else:
        ax.plot([pos - h, pos + h], [med, med], color="#555555", lw=0.7)


def _heldout_forest(axes, ho, sol):
    """e: one row per dataset (order of the matrices); violin = the random draws of as many runs (each averaged
    over the splits), dot = selected runs, full when above the 95th percentile of the draws."""
    from Paper.analysis.fmri_fingerprints import supp_panels as fsp
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    pdt = ho["per_dataset"].set_index("dataset")
    labels = fsp._labels_sorted(list(pdt.index), sol)
    y = np.arange(len(labels))[::-1]
    titles = ("Runs agree with\neach other (run-run r)",
              "Dataset agrees with\nother species (r LOSO)")
    for g, (ax, (m, _), title) in enumerate(zip(axes, MEASURES, titles)):
        for yi, lab in zip(y, labels):
            draws = ho["random_draws"][lab][:, g]
            _violin(ax, draws, yi, True, 0.85)
            sel = float(pdt.loc[lab, f"{m}_selected"])
            above = sel > np.nanpercentile(draws, 95)
            ax.plot([sel], [yi], marker="o", ms=3.0, color=fsp._tcol(pdt.loc[lab, "species"]), mec="white",
                    mew=0.3, zorder=3, alpha=1.0 if above else 0.45)
        ax.set_yticks(y)
        ax.set_yticklabels([ff.pretty_label(lab) for lab in labels] if g == 0 else [], fontsize=FS - 0.3)
        ax.set_ylim(-0.7, len(labels) - 0.3)
        ax.set_title(title, fontsize=FS - 0.3, loc="left")
        ax.set_xlabel("r on regions not used\nby the selection", fontsize=FS - 0.3)
        o = ho[m]
        ax.text(0.98, 0.02, f"{o['n_improved']}/{len(labels)} improved\n{ff4._ptxt(o['p_size'])}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=FS - 0.5, bbox=ff4._BOX)


def _site_axis(ax, ss, kind, title):
    """f / g (Clément 2026-12-04): one value per group, the gap = mean r same species (other site) - mean r
    different species, for all runs, random runs (violin of the draws) and selected runs; P = selected vs random.
    A difference, not a ratio: r between species of the residuals is close to 0 and changes sign, so a ratio
    would be unstable."""
    rnd = np.asarray(ss[("random", kind)]["gap"], float)
    g_all = ss["all runs"][kind][0] - ss["all runs"][kind][1]
    g_sel = ss["selected"][kind][0] - ss["selected"][kind][1]
    _violin(ax, rnd, 1, False, 0.6)
    ax.plot([0], [g_all], "o", ms=4.0, color=INK, mec="white", mew=0.3, zorder=3)
    ax.plot([2], [g_sel], "o", ms=4.0, color=RED, mec="white", mew=0.3, zorder=3)
    vals = np.r_[rnd, g_all, g_sel]
    lo, hi = float(np.nanmin(vals)), float(np.nanmax(vals))
    base = min(0.0, lo)
    span = max(hi - base, 0.05)
    ax.set_ylim(base - (0.08 * span if lo < 0 else 0.0), hi + 0.22 * span)
    for x, v, col in ((0, g_all, INK), (1, float(np.median(rnd)), INK), (2, g_sel, RED)):
        ax.text(x, v + 0.06 * span, f"{v:+.2f}", fontsize=FS - 0.8, ha="center", va="bottom", color=col)
    ax.text(0.98, 0.03, f"selected vs random: {ff4._ptxt(fs_p_high(rnd, g_sel))}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=FS - 0.9, bbox=ff4._BOX)
    ax.axhline(0, color="0.85", lw=0.5, zorder=0)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["all runs", "random", "selected"], fontsize=FS - 0.4)
    ax.set_xlim(-0.55, 2.55)
    ax.set_title(title, fontsize=FS - 0.2, loc="left")


def fs_p_high(null, obs):
    from Paper.analysis.fig4_maps import stats as fs
    return fs.p_high(null, obs)


def panel_efg(ctx, ho, ss, out, width_mm=ROW_W, height_mm=EFG_H_MM):
    """e held-out split-half forest plot; f and g similarity of the sites, raw profiles and LOSO residuals.
    Axes fill the row: e names 0-27 mm, two columns of 31 mm; f and g share the rest (no legend: the three x
    groups are named on the axis)."""
    W, H = width_mm, height_mm
    yb, top = 13.0, 8.0
    hb = H - yb - top
    xe, we, ge = 27.0, 31.0, 3.0
    xf = xe + 2 * we + ge + 13.0
    gfg = 9.0
    wf = (W - xf - 1.0 - gfg) / 2
    xg = xf + wf + gfg
    with ff4._style():
        fig = plt.figure(figsize=(W * MM, H * MM))
        axes_e = (fig.add_axes([xe / W, yb / H, we / W, hb / H]),
                  fig.add_axes([(xe + we + ge) / W, yb / H, we / W, hb / H]))
        _heldout_forest(axes_e, ho, ctx.c["species_of_label"])
        axf = fig.add_axes([xf / W, yb / H, wf / W, hb / H])
        axg = fig.add_axes([xg / W, yb / H, wf / W, hb / H])
        _site_axis(axf, ss, "raw", "Profiles")
        _site_axis(axg, ss, "res", "Residuals\n(LOSO consensus removed)")
        axf.set_ylabel("r same species (other site)\n\u2212 r different species")
        for letter, x in (("e", 0.0), ("f", xf - 12.0), ("g", xg - 8.0)):
            _letter(fig, letter, x, H, W, H)
        return ff4._save(fig, out)


def supp12_matrix(ctx, pr, out):
    """Supp. Fig. 12b: similarity of the raw profiles (common profile kept)."""
    return _matrix(pr["D"], ctx.c["species_of_label"], out)
