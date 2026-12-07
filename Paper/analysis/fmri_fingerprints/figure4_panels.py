"""
Figure 4 of the paper, drawn at print size (183 mm wide). Clément, 2026-10-27:

  a  the common profile: left, one large radar of the cross-species consensus (median
     across species of the species medians, every dataset; grey band = interquartile range
     across species) with the region names on its spokes, no title; right, one small radar per dataset, its group fingerprint (species colour)
     over the consensus it was compared with (black dashed: leave-one-species-out
     consensus, the median of the OTHER species, so that a dataset is never compared
     with a profile it contributed to), ranked by that r. Same spokes, same radial range
     everywhere.
  b  run-to-run profile correlation, same species / other dataset vs different species,
     all runs and selected runs (as before; the legend is above the panels, it used to
     sit on the n.s. bracket)
  c  dataset x dataset similarity, r (no longer 1 - r) of the group fingerprints, dataset
     names above the matrix, so that its lower edge is level with the x axis of b.

2026-10-30: b is replaced by b-d (fig4_validation_and_similarity, selection_validation.py:
held-out test, per dataset, pair classes) and the matrix becomes e; fig4bc is kept for the
former layout.
b and c are one figure (fig4bc) so that their axes are aligned exactly. The numbers are
those of paper_stats.figure4 (same vectors, same r).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import Paper.analysis.fmri_fingerprints.profile_stats as fa
import Paper.analysis.fmri_fingerprints.fingerprints as ff
from Paper.analysis.fmri_fingerprints import supp_panels as fsp
from Paper.analysis import paper_style as ps

MM = 1.0 / 25.4
LETTER_PT = ps.PANEL_LABEL_SIZE
Q80_COLOR, Q20_COLOR = "#D7301F", "#2B6CB0"      # 80th / 20th percentile of the regional values


def _radar_curve(ax, theta, v, order, **kw):
    t, a = ff._close(theta, v[order])
    return ax.plot(t, a, **kw)


def _common_with_band(vecs, species_of_label):
    """Common profile (median across species of the species medians), z-scored, and the
    interquartile range across species of the species medians, in the same units (the
    affine z-transform of the common profile applied to the quartiles)."""
    spm = ff.species_medians(vecs, species_of_label)
    mat = np.vstack(list(spm.values()))
    with np.errstate(invalid="ignore"):
        c = np.nanmedian(mat, axis=0)
        q25, q75 = np.nanpercentile(mat, [25, 75], axis=0)
    ok = np.isfinite(c)
    mu, sd = np.nanmean(c[ok]), np.nanstd(c[ok])
    sd = sd if sd > 0 else 1.0
    return (c - mu) / sd, (q25 - mu) / sd, (q75 - mu) / sd, len(spm)


def _grid(n, width_mm, big_mm, gap_mm=3.0, aspect=1.12):
    """Columns of the small-radar grid whose height is closest to the large radar's."""
    best = None
    for nc in (3, 4, 5, 6):
        cell = (width_mm - big_mm - gap_mm) / nc
        nr = int(np.ceil(n / nc))
        d = abs(nr * cell * aspect - big_mm)
        if best is None or d < best[0]:
            best = (d, nc, nr, cell)
    return best[1:]


def _wrap_cells(n, ncols, block=2):
    """Cells (row, col) of the small radars when the large radar fills the top-left block x block cells: reading
    order, n radars + 1 cell for the legend. Returns (cells, nrows)."""
    nrows = block
    while nrows * ncols - block * block < n + 1:
        nrows += 1
    cells = [(i, j) for i in range(nrows) for j in range(ncols) if not (i < block and j < block)]
    return cells[:n + 1], nrows


def _auto_wrap_cols(n, candidates=(5, 6, 4), block=2):
    """Number of columns for the wrapped grid (Clément 2026-12-03: no dataset radar alone on its row). First
    candidate whose last row holds >= 2 radars or is the only row below the large radar block; else the first
    candidate (5 columns = the larger radars)."""
    for c in candidates:
        cells, _ = _wrap_cells(n, c, block)
        last = cells[n - 1][0]
        if last < block or sum(1 for i, _ in cells[:n] if i == last) >= 2:
            return c
    return candidates[0]


def fig4a_prepare(vecs, dist_df, species_of_label, common, order, region_mask, by_species=False):
    """What the radars of panel a share: datasets (ranked by r with their LOSO consensus, or grouped by species in
    the order of the matrices when by_species), z-scored dataset / consensus profiles, spoke labels and the common
    radial range. None when no dataset has an r."""
    rows = dist_df.dropna(subset=["r_consensus"]).sort_values("r_consensus", ascending=False)
    if rows.empty:
        return None
    if by_species:
        rank = {lab: k for k, lab in enumerate(fsp._labels_sorted(list(rows.label), species_of_label))}
        rows = rows.assign(_k=rows.label.map(rank)).sort_values("_k").drop(columns="_k")
    order = np.asarray(order)
    mask = np.ones(len(common), bool) if region_mask is None else np.asarray(region_mask, bool)
    glob_c, lo, hi, n_sp = _common_with_band(vecs, species_of_label)
    pairs = []
    for r in rows.itertuples():
        ref, _ = ff._reference_for(vecs, species_of_label, "consensus", r.label, r.species, None)
        pairs.append((r, fa._zscore_values(vecs[r.label]), fa._zscore_values(ref)))
    allv = np.concatenate([x[np.isfinite(x)] for x in (glob_c, lo, hi)] +
                          [np.r_[v[np.isfinite(v)], c[np.isfinite(c)]] for _, v, c in pairs])
    return dict(pairs=pairs, order=order, common=common, glob_c=glob_c, lo=lo, hi=hi, n_sp=n_sp,
                labels=[ff.short_region(common[i]) for i in order], regions=[common[i] for i in order],
                excluded=[not mask[i] for i in order], rlim=(min(allv.min(), 0) - 0.3, allv.max() + 0.3))


def fig4a_common_radar(bax, P):
    """Large radar: common profile (black, points P80 red / P20 blue) over the IQR across species, spoke names."""
    order, common = P["order"], P["common"]
    theta = ff._spider_axes(bax, P["labels"], P["rlim"], P["excluded"], show_labels=True, regions=P["regions"])
    t, a = ff._close(theta, P["lo"][order])
    _, b = ff._close(theta, P["hi"][order])
    bax.fill_between(t, a, b, color="0.55", alpha=0.35, lw=0, zorder=2)
    _radar_curve(bax, theta, P["glob_c"], order, color="black", lw=1.0, zorder=3)
    # Clément 2026-11-02: 80th percentile values red, 20th percentile values blue
    chan = [str(common[i]).rpartition("|")[2].lower() for i in order]
    for t_ in bax.texts:
        lab = t_.get_text().rstrip("*")
        if lab.endswith("P80"):
            t_.set_color(Q80_COLOR)
        elif lab.endswith("P20"):
            t_.set_color(Q20_COLOR)
    pc = [Q80_COLOR if c == "q80" else Q20_COLOR if c == "q20" else "black" for c in chan]
    bax.scatter(theta, P["glob_c"][order], s=6, c=pc, edgecolors="white", linewidths=0.3, zorder=5)
    bax.tick_params(axis="y", labelsize=4)


def fig4a_dataset_radar(ax, P, k):
    """Small radar of dataset k of P['pairs']: its profile (species colour) over its LOSO consensus (dashed)."""
    r, v, c = P["pairs"][k]
    order = P["order"]
    th = ff._spider_axes(ax, P["labels"], P["rlim"], P["excluded"], show_labels=False, regions=P["regions"])
    ax.set_yticklabels([])
    t, a = ff._close(th, v[order])
    _, b = ff._close(th, c[order])
    col = ff._color(r.species)
    ax.fill_between(t, a, b, where=a > b, interpolate=True, color=col, alpha=0.25, lw=0)
    ax.plot(t, b, color="black", ls=(0, (2.5, 1.5)), lw=0.6)
    ax.plot(t, a, color=col, lw=0.8)
    ax.set_title(f"{ff.pretty_label(r.label)}\nr = {r.r_consensus:.2f}", fontsize=5,
                 color=ff._tcolor(r.species), pad=1.5)


def fig4a_handles(n_sp):
    return [Line2D([], [], color="black", lw=1.0, label="common profile"),
            Line2D([], [], ls="", marker="o", ms=3, color=Q80_COLOR, label="80th percentile values"),
            Line2D([], [], ls="", marker="o", ms=3, color=Q20_COLOR, label="20th percentile values"),
            Patch(facecolor="0.55", alpha=0.35, lw=0, label=f"IQR across species (n = {n_sp})"),
            Line2D([], [], color="black", lw=0.6, ls=(0, (2.5, 1.5)), label="leave-one-species-out consensus"),
            Line2D([], [], color="0.4", lw=0.8, label="dataset (species colour)")]


def fig4a_common_profile(vecs, dist_df, species_of_label, common, order, region_mask, out,
                         width_mm=183, big_mm=80, wrap_cols=None):
    """Panel a. vecs: {label: group fingerprint}; dist_df: ff.dataset_distances (column
    r_consensus = r with the leave-one-species-out consensus).
    Left: common profile (black) with the interquartile range across species (grey band),
    region names on the spokes. Right: one small radar per dataset, ranked by r; the
    number of columns is the one whose grid height matches the large radar; the legend
    fills the empty cells of the last row (or goes under the grid).
    wrap_cols (Clément 2026-12-02, larger dataset radars): a grid of wrap_cols equal cells over the full width; the
    large radar fills the top-left 2 x 2 cells and the dataset radars wrap around it (side 0.78 cell: 28.5 mm with 5
    columns at 183 mm, was 20 mm), legend in the cell after the last dataset. wrap_cols='auto': 5 columns, or 6
    (radars 23.8 mm) / 4 when 5 would leave one radar alone on the last row (_auto_wrap_cols).
    2026-12-04: the paper figure draws a, b, c with fig4_maps.paper_panels.panel_ab / panel_cd (helpers
    fig4a_prepare / fig4a_common_radar / fig4a_dataset_radar); this layout is kept for the other callers."""
    P = fig4a_prepare(vecs, dist_df, species_of_label, common, order, region_mask)
    if P is None:
        return None
    n = len(P["pairs"])
    if wrap_cols == "auto":
        wrap_cols = _auto_wrap_cols(n)
    if wrap_cols:
        ncols = int(wrap_cols)
        cell = width_mm / ncols
        step_y = cell
        cells, nrows = _wrap_cells(n, ncols)
        H_mm = nrows * step_y
        lab_mm = 14.0
        r_mm = 2 * cell - 2 * lab_mm
        x_big, y0 = lab_mm, H_mm - 2 * step_y + (2 * step_y - r_mm) / 2
    else:
        ncols, nrows, cell = _grid(n, width_mm, big_mm)
        step_y = cell * 1.12
        H_mm = max(big_mm, nrows * step_y)
        lab_mm = 15.0
        r_mm = big_mm - 2 * lab_mm
        x_big, y0 = lab_mm, (H_mm - big_mm) / 2 + lab_mm
    W, H = width_mm * MM, H_mm * MM
    with ff._print_size():
        fig = plt.figure(figsize=(W, H))
        # large radar, square, with room for the spoke names
        bax = fig.add_axes([x_big / width_mm, y0 / H_mm, r_mm / width_mm, r_mm / H_mm],
                           projection="polar")
        fig4a_common_radar(bax, P)
        # small radars, best r first
        x0 = 0.0 if wrap_cols else big_mm + 3.0
        top = 0.0 if wrap_cols else (H_mm - nrows * step_y) / 2
        for k in range(n):
            i, j = cells[k] if wrap_cols else divmod(k, ncols)
            side = cell * (0.78 if wrap_cols else 0.80)
            ax = fig.add_axes([(x0 + j * cell + (cell - side) / 2) / width_mm,
                               1 - (top + (i + 1) * step_y - 0.8) / H_mm,
                               side / width_mm, side / H_mm], projection="polar")
            fig4a_dataset_radar(ax, P, k)
        handles = fig4a_handles(P["n_sp"])
        free = nrows * ncols - n
        if wrap_cols:
            i, j = cells[n]
            fig.legend(handles=handles, loc="center left", ncol=1, fontsize=5, frameon=False,
                       bbox_to_anchor=((j * cell + 1.0) / width_mm, 1 - (i + 0.5) * step_y / H_mm))
        elif free >= 1:
            # in the empty cells of the last row
            j0 = n - (nrows - 1) * ncols
            fig.legend(handles=handles, loc="center left", ncol=1, fontsize=5, frameon=False,
                       bbox_to_anchor=((x0 + j0 * cell + 1.0) / width_mm,
                                       1 - (top + (nrows - 0.5) * step_y) / H_mm))
        else:
            fig.legend(handles=handles, loc="upper center", ncol=4, fontsize=5, frameon=False,
                       bbox_to_anchor=((x0 + ncols * cell / 2) / width_mm, 0.0))
        fa.save_paper(fig, out)
    return out


# Colour scale of every dataset x dataset r matrix drawn diverging (Fig. 4c residuals, Supp. Fig. 14b raw profiles):
# one fixed range, so that the two colour bars are the same (Clément 2026-12-07). None = +/- max |r| of the matrix.
MATRIX_VLIM = 1.0


def _matrix_r(ax, cax, D, species_of_label, annotate=True, diverging=False, frame=False, top_labels=True, vlim=None):
    """Dataset x dataset r = 1 - D, names above the matrix and on the left.
    diverging: colour scale centred on 0 (RdBu_r, +/- max |r|) -- for residuals, whose
    sign is meaningful; otherwise viridis over [min, max] (raw profiles, all r > 0).
    frame: black outline around every same-species block (2+ datasets).
    top_labels=False (Clément 2026-12-02): names on the left only (the matrix is symmetric, columns in the order of
    the rows), a thin strip in the species colour above every column instead, so that the lower edge of the matrix
    can sit level with the x axis of the panel beside it."""
    labels = fsp._labels_sorted(list(D.index), species_of_label)
    M = 1.0 - D.loc[labels, labels].to_numpy(float)
    np.fill_diagonal(M, np.nan)
    n = len(labels)
    if diverging:
        hi = float(vlim) if vlim else float(np.nanmax(np.abs(M)))
        lo, cmap = -hi, plt.get_cmap("RdBu_r").with_extremes(bad="white")
    else:
        lo, hi = np.nanmin(M), np.nanmax(M)
        cmap = plt.get_cmap("viridis").with_extremes(bad="white")
    im = ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=lo, vmax=hi, interpolation="none")
    if annotate:
        for i in range(n):
            for j in range(n):
                if i != j and np.isfinite(M[i, j]):
                    dark = (abs(M[i, j]) > 0.6 * hi) if diverging else (M[i, j] < lo + 0.45 * (hi - lo))
                    txt = f"{M[i, j]:.2f}".replace("0.", ".", 1)
                    ax.text(j, i, txt, ha="center", va="center", fontsize=3.6,
                            color="white" if dark else "black")
    sp = [fsp._sp(l, species_of_label) for l in labels]
    for i in range(1, n):
        if sp[i] != sp[i - 1]:
            ax.axhline(i - 0.5, color="white", lw=0.8)
            ax.axvline(i - 0.5, color="white", lw=0.8)
    if frame:
        from matplotlib.patches import Rectangle
        i = 0
        while i < n:
            j = i
            while j + 1 < n and sp[j + 1] == sp[i]:
                j += 1
            if j > i:
                ax.add_patch(Rectangle((i - 0.5, i - 0.5), j - i + 1, j - i + 1, fill=False,
                                       ec="black", lw=0.9, zorder=5))
            i = j + 1
    ax.set_yticks(range(n))
    if top_labels:
        ax.set_xticks(range(n))
        ax.xaxis.tick_top()
        ax.set_xticklabels([fsp._lab(l) for l in labels], rotation=55, ha="left",
                           rotation_mode="anchor", fontsize=4.8)
    else:
        from matplotlib.patches import Rectangle
        ax.set_xticks([])
        for j_, s in enumerate(sp):
            ax.add_patch(Rectangle((j_ - 0.5, -0.5 - 0.42), 1.0, 0.3, color=ps.species_color(s), lw=0,
                                   clip_on=False))
    ax.set_yticklabels([fsp._lab(l) for l in labels], fontsize=4.8)
    for t, s in zip(list(ax.get_xticklabels()) + list(ax.get_yticklabels()),
                    (sp if top_labels else []) + sp):
        t.set_color(fsp._tcol(s))
    ax.tick_params(length=0, pad=1)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    cb = ax.figure.colorbar(im, cax=cax)
    cb.set_label("r", fontsize=5.5)
    cb.ax.tick_params(labelsize=5, length=1.5)
    cb.outline.set_linewidth(0.3)
    return labels


# fig4bc / fig4_validation_and_similarity (selection vs random runs) archived 2026-11-29:
# Paper/analysis/archive/fig4_exploration (git history of this file holds the code).
