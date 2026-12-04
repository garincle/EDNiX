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
#   (flip of 2026-12-04 afternoon)
#   a  K_mult of the all-runs maps (left), legend of b underneath
#   b  dataset radars grouped by species (order of the matrices), 4 columns, all runs dashed / selected in colour;
#      below them, without a letter, the common profile (IQR across species) with the spoke names
#   c  residual similarity matrix (left of the common profile)
#   d  held-out split-half test, one row per dataset: violin = random draws of as many runs, dot = selected
#   e  gap r same species (other site) - r different species, profiles and residuals, all runs and selected,
#      violin = null of shuffled species labels (siblings())
#   f  grouped bars r same / different species, all runs and selected (does the selection erase the differences?)
ROW_W = 183.0
EFG_H_MM = 69.0                          # d/e/f row height
A_COLS, A_CELL, A_STEP = 4, 30.5, 1.10   # a: radar = 0.92 cell (28 mm), rows 1.10 cell apart
CD_SIDE_MM, CD_H_MM = 65.0, 75.0          # c/d row: matrix side, row height (was 56 / 84: empty band around d)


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


def _wrap_name(txt):
    """Fig 4 c/d (Clément 2026-12-04): the longest dataset name on two lines, so that the matrix and the
    split-half rows can move left: 'Macaque BenHamedAnesth' -> 'Macaque BenHamed' / '(anaesth.)'."""
    return txt.replace("Anesth", "\n(anaesth.)") if txt.endswith("Anesth") else txt


def _letter(fig, letter, x_mm, y_mm, W, H):
    fig.text(x_mm / W, y_mm / H, letter, fontsize=ps.PANEL_LABEL_SIZE, fontweight="bold", va="top", ha="left")


def _radar_all_sel(ax, P, Psel, k):
    """Radar of dataset k (Clément 2026-12-04): all-runs profile dashed, selected-runs profile in the species
    colour; title r(all) / r(sel) = r of each profile with its leave-one-species-out consensus."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    r, v, _ = P["pairs"][k]
    order = P["order"]
    th = ff._spider_axes(ax, P["labels"], P["rlim"], P["excluded"], show_labels=False, regions=P["regions"])
    ax.set_yticklabels([])
    col = ff._color(r.species)
    t, a = ff._close(th, v[order])
    ax.plot(t, a, color="0.25", ls=(0, (2.5, 1.5)), lw=0.6, zorder=3)
    sel = {x[0].label: x for x in Psel["pairs"]} if Psel else {}
    txt = f"r(all) {r.r_consensus:.2f}"
    if r.label in sel:
        rs, vs, _ = sel[r.label]
        _, b = ff._close(th, vs[order])
        ax.fill(t, b, color=col, alpha=0.15, lw=0, zorder=2)
        ax.plot(t, b, color=col, lw=0.9, zorder=4)
        txt += f" \u00b7 r(sel) {rs.r_consensus:.2f}"
    ax.set_title(f"{ff.pretty_label(r.label)}\n{txt}", fontsize=5, color=ff._tcolor(r.species), pad=1.5)


def _a_handles(n_sp):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    return [Line2D([], [], color="black", lw=1.0, label="common profile (b, below)"),
            Line2D([], [], ls="", marker="o", ms=3, color=f4.Q80_COLOR, label="80th percentile values"),
            Line2D([], [], ls="", marker="o", ms=3, color=f4.Q20_COLOR, label="20th percentile values"),
            Patch(facecolor="0.55", alpha=0.35, lw=0, label=f"IQR across species (n = {n_sp})"),
            Line2D([], [], color="0.25", lw=0.6, ls=(0, (2.5, 1.5)), label="dataset, all runs"),
            Line2D([], [], color="0.4", lw=0.9, label="dataset, selected runs (species colour)"),
            Line2D([], [], ls="", label="r: with the leave-one-species-out consensus")]


def panel_ab(ctx, pr, ph, out, width_mm=ROW_W, pr_sel=None):
    """Clément 2026-12-04 (flip): a = K_mult on the left, b = dataset radars by species on the right (4 columns,
    all runs dashed, selected in colour); the legend of b sits under a (the figure fits a portrait page)."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = _fig4a_P(ctx, pr)
    if P is None:
        return None
    Psel = _fig4a_P(ctx, pr_sel) if pr_sel is not None else None
    if Psel is not None:                                   # one radial range for both profiles
        P = dict(P, rlim=(min(P["rlim"][0], Psel["rlim"][0]), max(P["rlim"][1], Psel["rlim"][1])))
    n = len(P["pairs"])
    nrows = int(np.ceil(n / A_COLS))
    side, step, top = A_CELL * 0.92, A_CELL * A_STEP, 4.0
    H = top + nrows * step
    W = width_mm
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        x0 = W - A_COLS * A_CELL                          # radars (b) on the right, K_mult (a) on the left
        for k in range(n):
            i, j = divmod(k, A_COLS)
            ax = fig.add_axes([(x0 + j * A_CELL + (A_CELL - side) / 2) / W, (H - top - (i + 1) * step + 0.8) / H,
                               side / W, side / H], projection="polar")
            _radar_all_sel(ax, P, Psel, k)
        xa = 10.0
        leg_h = 17.0                                      # 7 legend lines of b, one column, under a
        fig.legend(handles=_a_handles(P["n_sp"]), loc="lower right", ncol=1, fontsize=5, frameon=False,
                   bbox_to_anchor=((x0 - 3.0) / W, 0.3 / H), handlelength=1.8, labelspacing=0.35,
                   borderaxespad=0.0)
        yb0 = leg_h + 12.0                                # legend + x tick labels + 2-line x label of a
        hb = H - top - 4.0 - yb0
        axb = fig.add_axes([xa / W, yb0 / H, (x0 - xa - 4.0) / W, hb / H])
        _hist_b(axb, ph, line_step=0.05)
        axb.set_xlabel("Multivariate K\n(null: species permuted on the tree)")
        _letter(fig, "a", 0.0, H, W, H)
        _letter(fig, "b", x0 - 2.0, H, W, H)
        return ff4._save(fig, out)


def panel_cd(ctx, pr, out, width_mm=ROW_W, side=CD_SIDE_MM, height_mm=CD_H_MM):
    """Clément 2026-12-04 (flip): c = residual similarity matrix on the left (names, matrix filling the row
    height, colour bar), the common profile (LOSO radar, spoke names) on the right, under the radars of b, without
    a letter (part of b)."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = _fig4a_P(ctx, pr)
    W, H = width_mm, height_mm
    cbar_w, cbar_gap, cbar_lab, names = 1.4, 1.5, 7.0, 17.5     # names: 'Macaque ZhuGarin' 15.3 mm at 4.8 pt
    xm = names + 1.0
    x_end = xm + side + cbar_gap + cbar_w + cbar_lab + 4.0   # right edge of the colour bar label "r" + margin
    ym = 1.0
    lab = 10.5                                            # room for the spoke names around the radar
    r_mm = min(W - x_end - 2 * lab, H - 2 * lab + 2.0)
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        ax = fig.add_axes([xm / W, ym / H, side / W, side / H])
        cax = fig.add_axes([(xm + side + cbar_gap) / W, ym / H, cbar_w / W, side / H])
        f4._matrix_r(ax, cax, pr["D_res"], ctx.c["species_of_label"], diverging=True, frame=True, top_labels=False)
        old = ax.get_yticklabels()
        cols = [t.get_color() for t in old]
        ax.set_yticklabels([_wrap_name(t.get_text()) for t in old], fontsize=old[0].get_fontsize() if old else 4.8,
                           linespacing=0.9)
        for t, c in zip(ax.get_yticklabels(), cols):
            t.set_color(c)
        if P is not None:
            x_r = x_end + (W - x_end - r_mm) / 2
            bax = fig.add_axes([x_r / W, (H - r_mm) / 2 / H, r_mm / W, r_mm / H], projection="polar")
            f4.fig4a_common_radar(bax, P)
        _letter(fig, "c", 0.0, H, W, H)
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
    titles = ("run-run r\n(held-out regions)",       # Clément 2026-12-04: no panel titles, the x label says it
              "r with the LOSO target\n(held-out regions)")
    for g, (ax, (m, _), title) in enumerate(zip(axes, MEASURES, titles)):
        for yi, lab in zip(y, labels):
            draws = ho["random_draws"][lab][:, g]
            _violin(ax, draws, yi, True, 0.85)
            sel = float(pdt.loc[lab, f"{m}_selected"])
            above = sel > np.nanpercentile(draws, 95)
            ax.plot([sel], [yi], marker="o", ms=3.0, color=fsp._tcol(pdt.loc[lab, "species"]), mec="white",
                    mew=0.3, zorder=3, alpha=1.0 if above else 0.45)
        ax.set_yticks(y)
        ax.set_yticklabels([_wrap_name(ff.pretty_label(lab)) for lab in labels] if g == 0 else [],
                           fontsize=FS - 0.3, linespacing=0.9)
        ax.set_ylim(-0.7, len(labels) - 0.3)
        ax.set_xlabel(title, fontsize=FS - 0.3)
        o = ho[m]
        ax.text(0.98, 0.02, f"{o['n_improved']}/{len(labels)} improved\n{ff4._ptxt(o['p_size'])}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=FS - 0.5, bbox=ff4._BOX)


def _site_axis_both(ax, sib):
    """f: reproducibility across sites, profiles and residuals in one axis. Per group (all runs, selected): gap =
    mean r same species (other site) - mean r different species; violin = null, species labels shuffled over the
    datasets (siblings()); permutation P above the point."""
    vals, xt, xl = [], [], []
    for x0, kind in ((0.0, "raw"), (2.5, "res")):
        for dx, pool, col in ((0.0, "all runs", INK), (1.0, "selected", RED)):
            s = sib[(pool, kind)]
            null = np.asarray(s["null_gap"], float)
            _violin(ax, null, x0 + dx, False, 0.6)
            ax.plot([x0 + dx], [s["gap"]], "o", ms=3.6, color=col, mec="white", mew=0.3, zorder=3)
            vals += [float(np.nanpercentile(null, 0.5)), float(np.nanpercentile(null, 99.5)), s["gap"]]
            xt.append(x0 + dx)
            xl.append("all" if pool == "all runs" else "sel.")
    lo, hi = min(vals), max(vals)
    span = max(hi - lo, 0.05)
    ax.set_ylim(lo - 0.05 * span, hi + 0.30 * span)
    for x0, kind in ((0.0, "raw"), (2.5, "res")):
        for dx, pool, col in ((0.0, "all runs", INK), (1.0, "selected", RED)):
            s = sib[(pool, kind)]
            ax.text(x0 + dx, s["gap"] + 0.05 * span, f"{s['gap']:+.2f}\n{ff4._ptxt(s['p_gap'])}",
                    fontsize=FS - 1.0, ha="center", va="bottom", color=col, linespacing=1.05)
        ax.text(x0 + 0.5, -0.09, "profiles" if kind == "raw" else "residuals", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=FS - 0.3)
    ax.axhline(0, color="0.85", lw=0.5, zorder=0)
    ax.set_xticks(xt)
    ax.set_xticklabels(xl, fontsize=FS - 0.6)
    ax.set_xlim(-0.6, 4.1)
    ax.set_ylabel("r same species (other site)\n\u2212 r different species")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor=GREY, alpha=0.45, lw=0, label="null: species shuffled")], loc="upper left",
              fontsize=FS - 0.9, frameon=False, handlelength=1.2, borderaxespad=0.2)


def _erosion_axis(ax, ss, kind="raw"):
    """g (Clément 2026-12-04, option B): does the selection, which pulls every dataset towards the consensus of
    the other species, erase the species differences? Grouped bars = mean r between dataset profiles of the same
    species (other site, dark) and of different species (grey), all runs and selected; dots under the bars = the
    dataset pairs; bracket = gap. Both bars rise (selection homogenises), the gap stays. Text: gap of random runs
    of the same size (median [5-95 %]) and one-sided erosion P (selected gap lower than random runs)."""
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    rng = np.random.default_rng(0)
    w, cols = 0.38, (INK, GREY)
    tops = []
    for x, pool in ((0, "all runs"), (1, "selected")):
        means = ss[pool][kind]
        pairs = ss["pairs"][pool][kind]
        for k in range(2):
            xc = x + (k - 0.5) * w
            vals = np.asarray(pairs[k], float)
            ax.scatter(xc + rng.uniform(-0.28, 0.28, vals.size) * w, vals, s=2.5, color=cols[k], alpha=0.8,
                       lw=0, zorder=2)
            ax.bar(xc, means[k], w * 0.92, color=cols[k], alpha=0.40, edgecolor=cols[k], lw=0.6, zorder=3)
            tops.append(np.nanmax(np.r_[vals, means[k]]))
    vmax = max(tops)
    allv = np.concatenate([np.asarray(ss["pairs"][p][kind][k], float) for p in ("all runs", "selected")
                           for k in range(2)])
    vmin = min(0.0, float(np.nanmin(allv)))
    span = vmax - vmin
    for x, pool, col in ((0, "all runs", INK), (1, "selected", RED)):
        s_, b_ = ss[pool][kind]
        yb = vmax + 0.05 * span
        ax.plot([x - w / 2, x - w / 2, x + w / 2, x + w / 2], [yb - 0.02 * span, yb, yb, yb - 0.02 * span],
                color="0.3", lw=0.5)
        ax.text(x, yb + 0.01 * span, f"gap {s_ - b_:+.2f}", ha="center", va="bottom", fontsize=FS - 0.8,
                color=col)
    rnd = np.asarray(ss[("random", kind)]["gap"], float)
    gs = ss["selected"][kind][0] - ss["selected"][kind][1]
    p_ero = (1 + int(np.sum(rnd <= gs))) / (len(rnd) + 1)
    ax.set_ylim(vmin - (0.25 * span if vmin < 0 else 0.30 * span), vmax + 0.62 * span)
    ax.axhline(0, color="0.6", lw=0.5, zorder=1)
    ax.text(0.03, 0.02, f"gap, random runs {np.median(rnd):+.2f} "
            f"[{np.percentile(rnd, 5):+.2f}, {np.percentile(rnd, 95):+.2f}]\n"
            f"selected lower than random: {ff4._ptxt(p_ero)}", transform=ax.transAxes, ha="left", va="bottom",
            fontsize=FS - 1.0, color="0.35", linespacing=1.1)
    ax.legend(handles=[Patch(facecolor=INK, alpha=0.4, edgecolor=INK, lw=0.6, label="same species (other site)"),
                       Patch(facecolor=GREY, alpha=0.4, edgecolor=GREY, lw=0.6, label="different species"),
                       Line2D([], [], ls="", marker="o", ms=1.8, color="0.4", label="dataset pairs")],
              loc="upper left", fontsize=FS - 0.9, frameon=False, handlelength=1.2, borderaxespad=0.2,
              labelspacing=0.25)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["all runs", "selected"], fontsize=FS - 0.4)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylabel("r between dataset profiles", fontsize=FS - 0.3, labelpad=1.0)


def panel_efg(ctx, ho, sib, ss, ph, out, width_mm=ROW_W, height_mm=EFG_H_MM):
    """e held-out split-half forest plot; f reproducibility across sites (profiles and residuals vs the
    shuffled-species null); g grouped bars r same / different species, all runs and selected, dots = dataset
    pairs (does the selection erase the species differences?). ph kept in the signature for the caller."""
    W, H = width_mm, height_mm
    yb, top = 13.0, 8.0
    hb = H - yb - top
    xe, we, ge = 19.0, 34.0, 3.0        # xe: longest one-line name ('Macaque BenHamed' 16.5 mm at 5.2 pt) + pad
    xf = xe + 2 * we + ge + 12.0
    gfg = 11.0
    wf = (W - xf - 1.0 - gfg) / 2
    xg = xf + wf + gfg
    with ff4._style():
        fig = plt.figure(figsize=(W * MM, H * MM))
        axes_e = (fig.add_axes([xe / W, yb / H, we / W, hb / H]),
                  fig.add_axes([(xe + we + ge) / W, yb / H, we / W, hb / H]))
        _heldout_forest(axes_e, ho, ctx.c["species_of_label"])
        axf = fig.add_axes([xf / W, yb / H, wf / W, hb / H])
        axg = fig.add_axes([xg / W, yb / H, wf / W, hb / H])
        _site_axis_both(axf, sib)
        _erosion_axis(axg, ss)
        for letter, x in (("d", 0.0), ("e", xf - 12.0), ("f", xg - 10.0)):
            _letter(fig, letter, x, H, W, H)
        return ff4._save(fig, out)


def supp12_matrix(ctx, pr, out):
    """Supp. Fig. 12b: similarity of the raw profiles (common profile kept)."""
    return _matrix(pr["D"], ctx.c["species_of_label"], out)
