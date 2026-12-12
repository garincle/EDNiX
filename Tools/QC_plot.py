"""
QC images of EDNiX (<BIDS>/QC/<check>/*.png and the PET / CT QC folders).

One layout for every check: three rows (sagittal, coronal, axial) of seven slices taken inside the brain (bounding
box of the image), so that a mouse brain fills the panels as a human brain does; voxel sizes respected (anisotropic
rodent EPI), intensity window 1-99.5 percentiles of the brain, contour of the second image drawn on top:
  - a mask or a label image: its outer boundary (yellow) and, for labels, the inner boundaries (thin, cyan),
  - an intensity image (registration check): its brain edge (yellow) and one inner iso-intensity line (cyan),
    instead of the default matplotlib levels of nilearn's add_contours, which drew many thin red lines.
The title gives the check (folder), the file, what is in grey and what is in yellow. When the contour image cannot be
drawn, the title says so in red (it used to be dropped silently).

mosaic(img1, img2, fig) / mosaicB(img1, img2, fig): img1 in grey, contour of img2, written to fig (same calls as
before). modalities/fMRI/plot_QC_func.plot_qc(brain, mask, out) uses the same function.
"""
import os

import numpy as np
import nibabel as nib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                                    # noqa: E402

opj = os.path.join
opd = os.path.dirname
opb = os.path.basename

N_CUTS = 7
DPI = 150
EDGE = '#ffd400'          # outer boundary
INNER = '#00d0ff'         # inner boundaries / iso-line
VIEWS = (('sagittal', 0), ('coronal', 1), ('axial', 2))


def _name(path):
    return opb(str(path)).replace('.nii.gz', '').replace('.nii', '')


def _load(path):
    """canonical (RAS) image; 4D -> temporal mean"""
    img = nib.as_closest_canonical(nib.load(str(path)))
    data = np.asarray(img.dataobj, dtype=np.float32)
    if data.ndim > 3:
        data = data.reshape(data.shape[:3] + (-1,)).mean(axis=-1)
    return nib.Nifti1Image(data, img.affine)


def _on_grid(img, ref):
    """img resampled on the grid of ref (nearest neighbour: masks / labels stay exact; enough for a contour)"""
    if img.shape == ref.shape and np.allclose(img.affine, ref.affine, atol=1e-4):
        return np.asarray(img.dataobj)
    from nilearn.image import resample_to_img
    return np.asarray(resample_to_img(img, ref, interpolation='nearest', force_resample=True,
                                      copy_header=True).dataobj)


def _otsu(values, nbins=256):
    """Otsu threshold (between-class variance maximum) of a 1-D array, numpy only"""
    values = values[np.isfinite(values)]
    lo, hi = np.percentile(values, [0.5, 99.5])
    if hi <= lo:                                # constant (binary mask): everything non-zero is foreground
        return float(lo) - 1e-6 * max(abs(float(lo)), 1.0)
    hist, edges = np.histogram(np.clip(values, lo, hi), bins=nbins, range=(lo, hi))
    centres = 0.5 * (edges[:-1] + edges[1:])
    w0 = np.cumsum(hist)
    w1 = w0[-1] - w0
    m0 = np.cumsum(hist * centres) / np.maximum(w0, 1)
    m1 = (np.sum(hist * centres) - np.cumsum(hist * centres)) / np.maximum(w1, 1)
    return float(centres[np.argmax(w0 * w1 * (m0 - m1) ** 2)])


def _bbox(data, frac=1.0):
    """bounding box (per axis: lo, hi) of the foreground (Otsu threshold: noise and air excluded)"""
    nz = data[np.isfinite(data) & (data != 0)]
    if nz.size == 0:
        return [(0, s - 1) for s in data.shape]
    thr = frac * _otsu(nz)                      # frac < 1: looser box (whole head for the crop)
    fg = data > thr
    if not fg.any():
        return [(0, s - 1) for s in data.shape]
    box = []
    for ax in range(3):                         # per-slice counts: isolated noise voxels do not stretch the box
        cnt = fg.sum(axis=tuple(a for a in range(3) if a != ax))
        keep = np.flatnonzero(cnt >= 0.02 * cnt.max())
        box.append((keep.min(), keep.max()))
    return box


def _cuts(lo, hi, n=N_CUTS):
    """n slices evenly spread inside [lo, hi] (the extreme 10 % left out)"""
    span = hi - lo
    return np.unique(np.round(np.linspace(lo + 0.1 * span, hi - 0.1 * span, n)).astype(int))


def _slice(data, axis, k):
    return np.take(data, k, axis=axis)


def _levels(cdata):
    """('mask' | 'labels' | 'intensity', outer level, inner levels)"""
    vals = np.unique(cdata[np.isfinite(cdata)])
    if vals.size <= 2:
        return 'mask', 0.5, []
    if vals.size <= 512 and np.allclose(vals, np.round(vals)):
        return 'labels', 0.5, []
    nz = cdata[np.isfinite(cdata) & (cdata != 0)]
    if nz.size == 0:
        return 'intensity', 0.5, []
    outer = _otsu(nz)                          # head / background edge
    fg = nz[nz > outer]
    inner = [_otsu(fg)] if fg.size > 100 else []  # main tissue-contrast edge inside the head
    return 'intensity', outer, inner


def _draw_contours(ax, c2d, kind, outer, inner, aspect_extent):
    if kind == 'labels':
        lab = c2d.astype(int)
        edges = np.zeros(lab.shape, bool)
        edges[:-1, :] |= lab[:-1, :] != lab[1:, :]
        edges[:, :-1] |= lab[:, :-1] != lab[:, 1:]
        edges &= lab > 0
        ax.imshow(np.ma.masked_where(~edges.T, edges.T), cmap=matplotlib.colors.ListedColormap([INNER]),
                  origin='lower', extent=aspect_extent, interpolation='nearest', alpha=0.8)
        ax.contour((lab > 0).T.astype(float), levels=[0.5], colors=EDGE, linewidths=1.0, origin='lower',
                   extent=aspect_extent)
        return
    ax.contour(c2d.T, levels=[outer], colors=EDGE, linewidths=1.0, origin='lower', extent=aspect_extent)
    if inner:
        ax.contour(c2d.T, levels=inner, colors=INNER, linewidths=0.6, origin='lower', extent=aspect_extent)


def _contour_data(img1, img2, bg):
    """(cdata, kind, outer, inner, err): contour image on the grid of bg, or None with the reason"""
    if img2 is None or os.path.abspath(str(img2)) == os.path.abspath(str(img1)):
        return None, None, None, [], ''
    try:
        cdata = _on_grid(_load(img2), bg)
        kind, outer, inner = _levels(cdata)
        if kind == 'intensity':                                     # smooth lines, no noise squiggles
            from scipy.ndimage import gaussian_filter
            cdata = gaussian_filter(cdata.astype(float), sigma=1.0)
        return cdata, kind, outer, inner, ''
    except Exception as e:                                        # the image is still written, the footer says why
        return None, None, None, [], f'contour image not drawn: {type(e).__name__}: {e}'


def _boxes(data, cdata, kind):
    """(crop box = whole head, slice box = brain extent)"""
    if cdata is None or kind == 'intensity':
        return _bbox(data, frac=1 / 3), _bbox(data)
    # the crop must also show a mask that spills outside the head
    return (_bbox(np.maximum(data, (cdata > 0) * np.nanmax(data)), frac=1 / 3),
            _bbox((cdata > 0).astype(float)))


def _crops(box, shape, zooms):
    """per view: (l0, h0, l1, h1, extent in mm) with an 8 % margin"""
    crops = []
    for _, axis in VIEWS:
        other = [a for a in range(3) if a != axis]
        (l0, h0), (l1, h1) = box[other[0]], box[other[1]]
        m0, m1 = max(2, int(0.08 * (h0 - l0))), max(2, int(0.08 * (h1 - l1)))
        l0, h0 = max(0, l0 - m0), min(shape[other[0]] - 1, h0 + m0)
        l1, h1 = max(0, l1 - m1), min(shape[other[1]] - 1, h1 + m1)
        crops.append((l0, h0, l1, h1, (0, (h0 - l0 + 1) * zooms[other[0]], 0, (h1 - l1 + 1) * zooms[other[1]])))
    return crops


def _blank(ax):
    ax.set_facecolor('black')
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def _draw_row(axes_row, axis, k_list, crop, data, contour, window, affine):
    """one view: grey slices, contours, mm coordinate, L/R on the first panel"""
    l0, h0, l1, h1, extent = crop
    for c, ax in enumerate(axes_row):
        _blank(ax)
        if c >= len(k_list):
            continue
        k = k_list[c]
        ax.imshow(_slice(data, axis, k)[l0:h0 + 1, l1:h1 + 1].T, cmap='gray', vmin=window[0], vmax=window[1],
                  origin='lower', extent=extent, interpolation='nearest')
        if contour[0] is not None:
            cdata, kind, outer, inner = contour
            _draw_contours(ax, _slice(cdata, axis, k)[l0:h0 + 1, l1:h1 + 1], kind, outer, inner, extent)
        mm = (affine @ np.r_[[k if a == axis else 0 for a in range(3)], 1])[axis]
        ax.text(0.02, 0.98, f"{'xyz'[axis]}={mm:.1f}", color='white', fontsize=7, va='top', transform=ax.transAxes)
        if axis != 0 and c == 0:
            ax.text(0.02, 0.02, 'L', color='white', fontsize=8, transform=ax.transAxes)
            ax.text(0.95, 0.02, 'R', color='white', fontsize=8, transform=ax.transAxes)


def _legend(fig, img1, img2, title, kind, inner, drawn):
    head = title or f'{opb(opd(os.path.abspath(fig)))}  |  {_name(fig)}'
    sub = f'grey: {_name(img1)}'
    if drawn:
        sub += f'   yellow{" + cyan" if (inner or kind == "labels") else ""}: {_name(img2)} ({kind})'
    return head + '\n' + sub


def overlay(img1, img2, fig, title=None):
    """img1 in grey (three views x N_CUTS slices inside the brain), contour of img2; img2=None or the same file:
    image alone. Returns fig."""
    os.makedirs(opd(fig) or '.', exist_ok=True)
    bg = _load(img1)
    data = np.asarray(bg.dataobj)
    cdata, kind, outer, inner, err = _contour_data(img1, img2, bg)
    box, cut_box = _boxes(data, cdata, kind)
    nz = data[(data != 0) & np.isfinite(data)]
    window = (np.percentile(nz, 1), np.percentile(nz, 99.5)) if nz.size else (0, 1)
    crops = _crops(box, data.shape, bg.header.get_zooms()[:3])
    # row heights follow each view's aspect ratio (no empty bands between rows)
    ratios = [min(2.5, max(0.3, (e[3] - e[2]) / max(e[1] - e[0], 1e-6))) for *_, e in crops]
    panel_w = 2.1
    f, axes = plt.subplots(len(VIEWS), N_CUTS, figsize=(panel_w * N_CUTS, panel_w * sum(ratios) + 1.0),
                           facecolor='black', gridspec_kw={'height_ratios': ratios}, squeeze=False)
    for r, (vname, axis) in enumerate(VIEWS):
        _draw_row(axes[r], axis, _cuts(*cut_box[axis]), crops[r], data, (cdata, kind, outer, inner), window,
                  bg.affine)
        axes[r, 0].set_ylabel(vname, color='white')
    f.suptitle(_legend(fig, img1, img2, title, kind, inner, cdata is not None), color='white', fontsize=10,
               y=0.995)
    if err:
        f.text(0.5, 0.005, err, color='red', ha='center', fontsize=9)
    f.subplots_adjust(left=0.03, right=0.995, bottom=0.03, top=1 - 0.75 / f.get_figheight(), wspace=0.03,
                      hspace=0.04)
    f.savefig(fig, dpi=DPI, facecolor='black')
    plt.close(f)
    return fig


def mosaic(img1, img2, fig):
    """img1 in grey, contour of img2 (see overlay). Never fatal: a QC image that cannot be written is reported."""
    try:
        return overlay(img1, img2, fig)
    except Exception as e:
        print(f'WARNING: QC image {fig} not written: {type(e).__name__}: {e}')
        return None


def mosaicB(img1, img2, fig):
    return mosaic(img1, img2, fig)


def bids_key(name, default=''):
    """'sub-<ID>[_ses-<S>]' of a BIDS file name (the QC image of a session must not overwrite the other sessions)."""
    import re
    m = re.search(r'(sub-[A-Za-z0-9]+(?:_ses-[A-Za-z0-9]+)?)', os.path.basename(str(name)))
    return m.group(1) if m else default


def id_session(ID, path):
    """'<ID>_<S>' when path is inside a ses-<S> folder, else '<ID>' (name prefix of the anat QC images)."""
    import re
    m = re.search(r'[/\\]ses-([^/\\]+)', str(path))
    return f'{ID}_{m.group(1)}' if m else str(ID)
