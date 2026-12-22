"""Panels of the paper Figure 4 and of its Supp. Fig. 14 (sections figure4 / supp14 of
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
Supp. 14: a proximity of every dataset, row by row; b similarity of the raw profiles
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
from Paper.analysis.fmri_fingerprints import figure4_panels as f4m  # noqa: E402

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


def _matrix(D, sol, out, width_mm=90, height_mm=96, side=62.0, diverging=False, note=None, vlim=None):
    """Dataset x dataset r, as large as the panel allows (names on two sides); same-species
    blocks framed; optional one-line note under the matrix."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    with ff4._style():
        fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
        x0, y0 = 22.0, 9.0
        ax = fig.add_axes([x0 / width_mm, y0 / height_mm, side / width_mm, side / height_mm])
        cax = fig.add_axes([(x0 + side + 1.5) / width_mm, y0 / height_mm, 1.4 / width_mm,
                            side / height_mm])
        f4._matrix_r(ax, cax, D, sol, diverging=diverging, frame=True, vlim=vlim)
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
# Layout of 2026-12-07 (Clément; back to radars left / phylogeny right, former e and f merged):
#   a  dataset radars grouped by species (order of the matrices), 4 columns, all runs dashed / selected in colour;
#      below them, without a letter, the common profile (IQR across species) with the spoke names
#   b  K_mult of the all-runs maps (right of a), legend of a under it
#   c  residual similarity matrix (right of the common profile)
#   d  held-out split-half test, one row per dataset: violin = random draws of as many runs, dot = selected
#   e  grouped bars r same / different species, profiles and residuals, all runs and selected; bracket = gap and
#      its P (species labels shuffled over the datasets, siblings()); random-run gap and erosion P in the stats only
ROW_W = 183.0
EFG_H_MM = 69.0                          # d/e row height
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
    return [Line2D([], [], color="black", lw=1.0, label="common profile (a, below)"),
            Line2D([], [], ls="", marker="o", ms=3, color=f4.Q80_COLOR, label="80th percentile values"),
            Line2D([], [], ls="", marker="o", ms=3, color=f4.Q20_COLOR, label="20th percentile values"),
            Patch(facecolor="0.55", alpha=0.35, lw=0, label=f"IQR across species (n = {n_sp})"),
            Line2D([], [], color="0.25", lw=0.6, ls=(0, (2.5, 1.5)), label="dataset, all runs"),
            Line2D([], [], color="0.4", lw=0.9, label="dataset, selected runs (species colour)"),
            Line2D([], [], ls="", label="r: with the leave-one-species-out consensus")]


def panel_ab(ctx, pr, ph, out, width_mm=ROW_W, pr_sel=None):
    """Clément 2026-12-07 (back to the layout before the flip of 2026-12-04): a = dataset radars by species on the
    left (4 columns, all runs dashed, selected in colour), b = K_mult (phylogenetic test) on the right; the legend of
    a sits under b."""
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
        x0 = 2.0                                          # radars (a) on the left, K_mult (b) on the right
        for k in range(n):
            i, j = divmod(k, A_COLS)
            ax = fig.add_axes([(x0 + j * A_CELL + (A_CELL - side) / 2) / W, (H - top - (i + 1) * step + 0.8) / H,
                               side / W, side / H], projection="polar")
            _radar_all_sel(ax, P, Psel, k)
        xb = x0 + A_COLS * A_CELL + 12.0                  # y tick labels + y label of b
        leg_h = 17.0                                      # 7 legend lines of a, one column, under b
        fig.legend(handles=_a_handles(P["n_sp"]), loc="lower left", ncol=1, fontsize=5, frameon=False,
                   bbox_to_anchor=((xb - 2.0) / W, 0.3 / H), handlelength=1.8, labelspacing=0.35,
                   borderaxespad=0.0)
        yb0 = leg_h + 12.0                                # legend + x tick labels + 2-line x label of b
        hb = H - top - 4.0 - yb0
        axb = fig.add_axes([xb / W, yb0 / H, (W - xb - 2.0) / W, hb / H])
        _hist_b(axb, ph, line_step=0.05)
        axb.set_xlabel("Multivariate K\n(null: species permuted on the tree)")
        _letter(fig, "a", 0.0, H, W, H)
        _letter(fig, "b", xb - 11.0, H, W, H)
        return ff4._save(fig, out)


def panel_cd(ctx, pr, out, width_mm=ROW_W, side=CD_SIDE_MM, height_mm=CD_H_MM):
    """Clément 2026-12-07: the common profile (LOSO radar with the spoke names) on the left, under the radars of a,
    without a letter (part of a); c = residual similarity matrix on the right (names, matrix filling the row height,
    colour bar)."""
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    P = _fig4a_P(ctx, pr)
    W, H = width_mm, height_mm
    cbar_w, cbar_gap, cbar_lab, names = 1.4, 1.5, 7.0, 17.5     # names: 'Macaque ZhuGarin' 15.3 mm at 4.8 pt
    xm = W - (side + cbar_gap + cbar_w + cbar_lab)          # left edge of the matrix (colour bar label at the edge)
    x_c = xm - names - 1.0                                   # left edge of the row names = letter c
    ym = 1.0
    lab = 10.5                                            # room for the spoke names around the radar
    r_mm = min(x_c - 4.0 - 2 * lab, H - 2 * lab + 2.0)
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        ax = fig.add_axes([xm / W, ym / H, side / W, side / H])
        cax = fig.add_axes([(xm + side + cbar_gap) / W, ym / H, cbar_w / W, side / H])
        f4._matrix_r(ax, cax, pr["D_res"], ctx.c["species_of_label"], diverging=True, frame=True, top_labels=False,
                     vlim=f4.MATRIX_VLIM)
        old = ax.get_yticklabels()
        cols = [t.get_color() for t in old]
        ax.set_yticklabels([_wrap_name(t.get_text()) for t in old], fontsize=old[0].get_fontsize() if old else 4.8,
                           linespacing=0.9)
        for t, c in zip(ax.get_yticklabels(), cols):
            t.set_color(c)
        if P is not None:
            x_r = (x_c - 4.0 - r_mm) / 2
            bax = fig.add_axes([x_r / W, (H - r_mm) / 2 / H, r_mm / W, r_mm / H], projection="polar")
            f4.fig4a_common_radar(bax, P)
        _letter(fig, "c", x_c - 3.0, H, W, H)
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


def _gap_bars_axis(ax, ss, sib):
    """e (Clément 2026-12-07: f-like panel with the residuals too, g merged in): grouped bars = mean r between dataset
    profiles of the same species (other site, dark) and of different species (grey), profiles and residuals (after
    regression on the LOSO consensus of the species), all runs and selected; dots = the dataset pairs; bracket = gap
    same - different with its P (species labels shuffled over the datasets, siblings()). No other text in the axis:
    the random-run gaps and the erosion P are in Figure_4_stats.txt (site_gap_lines, sheet e_site_similarity)."""
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    rng = np.random.default_rng(0)
    w, cols = 0.38, (INK, GREY)
    groups = [(0.0, "all runs", "raw"), (1.0, "selected", "raw"), (2.4, "all runs", "res"), (3.4, "selected", "res")]
    vals = []
    for x, pool, kind in groups:
        means = ss[pool][kind]
        pairs = ss["pairs"][pool][kind]
        sp_same = ss["pairs"][pool].get(f"{kind}_species")
        for k in range(2):
            xc = x + (k - 0.5) * w
            v = np.asarray(pairs[k], float)
            # Clément 2026-12-07: same-species pairs in the colour of their species
            c = ([ps.species_color(sp) for sp in sp_same] if k == 0 and sp_same is not None
                 and len(sp_same) == v.size else cols[k])
            ax.scatter(xc + rng.uniform(-0.28, 0.28, v.size) * w, v, s=4.0 if k == 0 else 2.5, color=c,
                       alpha=0.9 if k == 0 else 0.8, lw=0, zorder=4 if k == 0 else 2)
            ax.bar(xc, means[k], w * 0.92, color=cols[k], alpha=0.40, edgecolor=cols[k], lw=0.6, zorder=3)
            vals += list(v[np.isfinite(v)]) + [means[k]]
    vmax, vmin = max(vals), min(0.0, min(vals))
    span = vmax - vmin
    for x, pool, kind in groups:
        s_, b_ = ss[pool][kind]
        p = sib[(pool, kind)]["p_gap"] if (pool, kind) in sib else np.nan
        yb = vmax + 0.05 * span
        ax.plot([x - w / 2, x - w / 2, x + w / 2, x + w / 2], [yb - 0.02 * span, yb, yb, yb - 0.02 * span],
                color="0.3", lw=0.5)
        ax.text(x, yb + 0.01 * span, f"{s_ - b_:+.2f}\n{ff4._ptxt(p) if np.isfinite(p) else ''}", ha="center",
                va="bottom", fontsize=FS - 1.0, color=RED if pool == "selected" else INK, linespacing=1.05)
    ax.set_ylim(vmin - 0.05 * span, vmax + 0.42 * span)
    ax.axhline(0, color="0.6", lw=0.5, zorder=1)
    for x0, kind in ((0.5, "raw"), (2.9, "res")):
        ax.text(x0, -0.13, "profiles" if kind == "raw" else "residuals", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=FS - 0.3)
    ax.axvline(1.7, color="0.85", lw=0.5, zorder=0)
    ax.legend(handles=[Patch(facecolor=INK, alpha=0.4, edgecolor=INK, lw=0.6, label="same species (other site)"),
                       Patch(facecolor=GREY, alpha=0.4, edgecolor=GREY, lw=0.6, label="different species"),
                       Line2D([], [], ls="", marker="o", ms=1.8, color="0.4",
                              label="dataset pairs (same species: species colour)")],
              loc="lower left", fontsize=FS - 0.9, frameon=False, handlelength=1.2, borderaxespad=0.2,
              labelspacing=0.25)
    ax.set_xticks([x for x, _, _ in groups])
    ax.set_xticklabels(["all", "sel.", "all", "sel."], fontsize=FS - 0.4)
    ax.set_xlim(-0.55, 3.95)
    ax.set_ylabel("r between dataset profiles", fontsize=FS - 0.3, labelpad=1.0)


def panel_de(ctx, ho, sib, ss, out, width_mm=ROW_W, height_mm=EFG_H_MM):
    """d held-out split-half forest plot; e grouped bars r same / different species, profiles and residuals, all
    runs and selected, gap P of the species-label permutation on the brackets (Clément 2026-12-07: former e and f
    merged, no text in the axes)."""
    W, H = width_mm, height_mm
    yb, top = 13.0, 8.0
    hb = H - yb - top
    xe, we, ge = 19.0, 38.0, 3.0        # xe: longest one-line name ('Macaque BenHamed' 16.5 mm at 5.2 pt) + pad
    xf = xe + 2 * we + ge + 14.0
    wf = W - xf - 1.0
    with ff4._style():
        fig = plt.figure(figsize=(W * MM, H * MM))
        axes_e = (fig.add_axes([xe / W, yb / H, we / W, hb / H]),
                  fig.add_axes([(xe + we + ge) / W, yb / H, we / W, hb / H]))
        _heldout_forest(axes_e, ho, ctx.c["species_of_label"])
        axf = fig.add_axes([xf / W, yb / H, wf / W, hb / H])
        _gap_bars_axis(axf, ss, sib)
        for letter, x in (("d", 0.0), ("e", xf - 12.0)):
            _letter(fig, letter, x, H, W, H)
        return ff4._save(fig, out)


def site_gap_lines(ss, sib):
    """Numbers of panel e that are not drawn (Clément 2026-12-07: they go in the text): per measure and group, mean r
    same / different species, gap and its species-label permutation P; random runs of the same size (median
    [5-95 %]); erosion P (one-sided, selected gap lower than random runs)."""
    out = ["", "== Panel e (bars): r same species (other site) / different species, gap and its P",
           "   P gap: species labels shuffled over the datasets, residuals recomputed with the shuffled labels "
           "(siblings); random runs: same number of runs per "
           "dataset drawn at random (phylogeny draws); erosion P: one-sided, selected gap lower than random runs"]
    for kind, name in (("raw", "profiles"), ("res", "residuals")):
        rnd = np.asarray(ss[("random", kind)]["gap"], float)
        for pool in ("all runs", "selected"):
            s_, b_ = ss[pool][kind]
            p = sib.get((pool, kind), {}).get("p_gap", np.nan)
            txt = (f"  {name:<9} {pool:<9} same {s_:+.3f}  different {b_:+.3f}  gap {s_ - b_:+.3f}  "
                   f"P(species labels) {p:.4f}")
            if pool == "selected" and rnd.size:
                p_ero = (1 + int(np.sum(rnd <= s_ - b_))) / (rnd.size + 1)
                txt += (f"  | random runs gap {np.median(rnd):+.3f} [{np.percentile(rnd, 5):+.3f}, "
                        f"{np.percentile(rnd, 95):+.3f}] (n = {rnd.size}), erosion P_low {p_ero:.3f}")
            out.append(txt)
    return out


def supp14_matrix(ctx, pr, out):
    """Supp. Fig. 14b: similarity of the raw profiles (common profile kept); same colour bar as Figure 4c
    (RdBu_r, -1..1, figure4_panels.MATRIX_VLIM; Clément 2026-12-07)."""
    return _matrix(pr["D"], ctx.c["species_of_label"], out, diverging=True, vlim=f4m.MATRIX_VLIM)


# ── Supp. Fig. 15 (Clément 2026-12-11): values used / not used by the selection ─────────
S15_HALF = {"A": ("values used by the selection score", INK),
            "B": ("values not used by the selection score", "#7B3294")}
S15_MEASURES = (("K_raw", "K_mult, profiles"), ("K_resLOSO", "K_mult, residuals"),
                ("gap_raw", "r same - different\nspecies, profiles"),
                ("gap_res", "r same - different\nspecies, residuals"),
                ("r_common", "r with the LOSO\ncommon profile"))
S15_W, S15_ROW_H, S15_C_H = 183.0, 58.0, 42.0
S15_CELL, S15_COLS = 23.0, 4


def _s15_order(ctx, H):
    """Values of half H in the spoke order of Fig. 4a (lobes of Figure 1, P80 block then P20 block)."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    order = ff._region_order(None, ctx.c["common"])
    pos = {int(i): k for k, i in enumerate(order)}
    return np.argsort([pos[int(i)] for i in H], kind="stable")


def _s15_radars(fig, ctx, half, x0, y0, W, H, rlim):
    """Common profile (black, IQR across species grey) + one radar per species: species mean (species colour)
    over the LOSO common profile of the species (dashed), r between the two in the title."""
    from Paper.analysis.fig4_maps import stats as fs
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    ex, idx = half["ex"], half["idx"]
    o = _s15_order(ctx, idx)
    names = [half["names"][k] for k in o]
    regions = names
    labels = [""] * len(names)
    excl = [False] * len(names)
    Y = ex["M"]["raw"]
    q25, q75 = np.nanpercentile(Y, [25, 75], axis=0)
    side = S15_CELL * 0.86
    cells = [("common", None)] + [(s, i) for i, s in enumerate(ctx.sps)]
    for k, (name, i) in enumerate(cells):
        r_, j = divmod(k, S15_COLS)
        ax = fig.add_axes([(x0 + j * S15_CELL + (S15_CELL - side) / 2) / W,
                           (y0 - (r_ + 1) * S15_CELL * 1.08 + 0.5) / H, side / W, side / H], projection="polar")
        th = ff._spider_axes(ax, labels, rlim, excl, show_labels=False, regions=regions)
        ax.set_yticklabels([])
        if i is None:
            t, a = ff._close(th, q25[o])
            _, b = ff._close(th, q75[o])
            ax.fill_between(t, a, b, color="0.55", alpha=0.35, lw=0, zorder=2)
            t, c = ff._close(th, ex["Cg"][o])
            ax.plot(t, c, color="black", lw=0.9, zorder=3)
            chan = [str(n).rpartition("|")[2].lower() for n in names]
            ax.scatter(th, ex["Cg"][o], s=4, zorder=4, edgecolors="white", linewidths=0.2,
                       c=[f4.Q80_COLOR if ch == "q80" else f4.Q20_COLOR if ch == "q20" else "black" for ch in chan])
            ax.set_title("Common profile", fontsize=5, pad=1.5)
            continue
        col = ff._color(name)
        t, a = ff._close(th, Y[i][o])
        _, b = ff._close(th, ex["Cs"][name][o])
        ax.plot(t, b, color="black", ls=(0, (2.5, 1.5)), lw=0.5, zorder=3)
        ax.fill(t, a, color=col, alpha=0.15, lw=0, zorder=2)
        ax.plot(t, a, color=col, lw=0.8, zorder=4)
        r = fs.corr(Y[i], ex["Cs"][name])
        ax.set_title(f"{name}\nr = {r:.2f}", fontsize=5, color=ff._tcolor(name), pad=1.5)


def _s15_compare(axes, v):
    """c: per measure, random halves of |A| and |B| values (grey violins), A and B observed (markers);
    P of A - B against the random differences above the pair."""
    for ax, (k, lab) in zip(axes, S15_MEASURES):
        for x, tag in ((0, "A"), (1, "B")):
            null = v["null"][tag][k]
            _violin(ax, null[np.isfinite(null)], x, False, 0.7)
            ax.plot([x - 0.32, x + 0.32], [v[tag]["all"][k]] * 2, color=S15_HALF[tag][1], lw=1.4, zorder=5)
        t = v["table"]
        p = t[(t.half == "A - B") & (t.measure == k)]["p_vs_random_half"]
        p = float(p.iloc[0]) if len(p) else np.nan
        lo, hi = ax.get_ylim()
        top = max(hi, v["A"]["all"][k], v["B"]["all"][k])
        y = top + 0.06 * (top - lo)
        ax.plot([0, 0, 1, 1], [y - 0.02 * (top - lo), y, y, y - 0.02 * (top - lo)], color=INK, lw=0.5)
        ax.text(0.5, y, ff4._ptxt(p), ha="center", va="bottom", fontsize=FS - 0.5)
        ax.set_ylim(lo, y + 0.16 * (top - lo))
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["A", "B"])
        for tl, tag in zip(ax.get_xticklabels(), ("A", "B")):
            tl.set_color(S15_HALF[tag][1])
        ax.set_xlim(-0.6, 1.6)
        ax.set_title(lab, fontsize=FS, pad=2)


def supp15_legend(ctx, v):
    """Legend of Supp. Fig. 15 with the numbers of this run."""
    t = v["table"].set_index(["half", "pool", "measure"])
    cfg = ctx.c.get("cfg", {})

    def g(h, m, col="value"):
        return t.loc[(h, "all runs", m), col]
    nA, nB = len(v["A"]["idx"]), len(v["B"]["idx"])
    return (
        f"Supplementary Figure 15 | Species signature in the profile values used and not used by the run selection. "
        f"The selection scores every run on the {nA} of {nA + nB} profile values (P80 / P20 of the homologous "
        f"regions) that are the most invariant across species ({cfg.get('INVARIANCE_MODE', 'top_fraction')} = "
        f"{cfg.get('INVARIANCE_VALUE', '?')}; invariance = 1 - median absolute deviation of the species medians). "
        f"a, values used by the selection (A, n = {nA}); b, values not used (B, n = {nB}). Left: common profile "
        f"(median of the species, grey: interquartile range across species) and the mean profile of every species "
        f"(species colour) over its leave-one-species-out (LOSO) common profile (dashed), r between the two; "
        f"profiles of the all-runs group maps (as Fig. 4), z-scored within the half; spokes in the order of Fig. 4a. "
        f"Right: dataset x dataset r of the residuals after regression on the LOSO common profile (scale as Fig. 4c). "
        f"c, multivariate K (Adams 2014) of the species means (profiles, residuals), r same species - r different "
        f"species and mean r with the LOSO common profile, for A and B (bars) and for 1000 random partitions of the "
        f"same values into halves of {nA} and {nB} values (grey violins); P above the pair: A - B against the random "
        f"differences (two-sided). K: A {g('A', 'K_raw'):.2f} (exact P over the 7! species permutations "
        f"{g('A', 'K_raw', 'p_species'):.3f}), B {g('B', 'K_raw'):.2f} (P {g('B', 'K_raw', 'p_species'):.3f}); "
        f"residual gap A {g('A', 'gap_res'):.2f}, B {g('B', 'gap_res'):.2f} (A - B P "
        f"{g('A - B', 'gap_res', 'p_vs_random_half'):.3f}). The invariance is computed across species on the same "
        f"runs, so A is by construction the half on which the species agree most; the test is whether the species "
        f"signature removed from the score is kept in B, not whether A carries less of it.")


def supp15_figure(ctx, v, out, width_mm=S15_W):
    """Supp. Fig. 15 (one figure, 183 mm): a values used by the selection score (A), b values not used (B): species
    fingerprints + common profile (left, radars on the values of the half, spokes in the order of Fig. 4a) and
    dataset x dataset similarity of the residuals (right, scale -1..1 as Fig. 4c / Supp. 14b); c K_mult, same /
    different species gap and r with the common profile of A and B vs random halves of the same sizes."""
    from Paper.analysis.fmri_fingerprints import fingerprints as ff
    from Paper.analysis.fmri_fingerprints import figure4_panels as f4
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    W = width_mm
    H = 2 * S15_ROW_H + S15_C_H + 4.0
    allv = np.concatenate([np.r_[v[t]["ex"]["M"]["raw"].ravel(), v[t]["ex"]["Cg"]] for t in ("A", "B")]
                          + [np.concatenate(list(v[t]["ex"]["Cs"].values())) for t in ("A", "B")])
    allv = allv[np.isfinite(allv)]
    rlim = (min(allv.min(), 0) - 0.3, allv.max() + 0.3)
    side = 46.0
    xm = W - 8.5 - side                                        # matrix left edge (colour bar + label on the right)
    with ff._print_size():
        fig = plt.figure(figsize=(W * MM, H * MM))
        for b, (tag, letter) in enumerate((("A", "a"), ("B", "b"))):
            half = v[tag]
            ytop = H - 2.0 - b * S15_ROW_H
            name, col = S15_HALF[tag]
            fig.text(5.0 / W, ytop / H, f"{tag}: {name} (n = {len(half['idx'])} of "
                     f"{len(half['idx']) + len(v['B' if tag == 'A' else 'A']['idx'])}; mean invariance "
                     f"{np.nanmean(v['inv'][half['idx']]):.2f})", fontsize=FS + 0.3, color=col, va="top",
                     fontweight="bold")
            _s15_radars(fig, ctx, half, 2.0, ytop - 3.0, W, H, rlim)
            ax = fig.add_axes([xm / W, (ytop - 4.0 - side) / H, side / W, side / H])
            cax = fig.add_axes([(xm + side + 1.5) / W, (ytop - 4.0 - side) / H, 1.4 / W, side / H])
            f4._matrix_r(ax, cax, half["D_res"], ctx.c["species_of_label"], diverging=True, frame=True,
                         top_labels=False, vlim=f4m.MATRIX_VLIM)
            _letter(fig, letter, 0.0, ytop + 1.5, W, H)
        hdl = [Line2D([], [], color="black", lw=0.9, label="common profile (median of the species)"),
               Patch(facecolor="0.55", alpha=0.35, lw=0, label="IQR across species"),
               Line2D([], [], color="black", lw=0.5, ls=(0, (2.5, 1.5)), label="LOSO common profile"),
               Line2D([], [], color="0.4", lw=0.8, label="species mean (species colour)")]
        fig.legend(handles=hdl, loc="center", ncol=4, fontsize=FS - 0.3, frameon=False,
                   bbox_to_anchor=(0.5, (S15_C_H + 2.5) / H), handlelength=1.8, columnspacing=1.5,
                   borderaxespad=0.0)
        n = len(S15_MEASURES)
        x0, gap, y0 = 12.0, 9.0, 7.0
        w = (W - x0 - 2.0 - (n - 1) * gap) / n
        axes = [fig.add_axes([(x0 + i * (w + gap)) / W, y0 / H, w / W, (S15_C_H - 15.0) / H]) for i in range(n)]
        _s15_compare(axes, v)
        axes[0].set_ylabel("Value (bar) vs random halves")
        _letter(fig, "c", 0.0, S15_C_H, W, H)
        return ff4._save(fig, out)
