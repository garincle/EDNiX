from Tools import QC_plot


def plot_qc(brain_image, mask_image, output_path):
    """QC image of the functional pipeline: brain_image in grey, contour of mask_image (Tools/QC_plot.overlay).
    Never fatal: a QC image that cannot be written is reported and the pipeline goes on."""
    try:
        QC_plot.overlay(brain_image, mask_image, output_path)
    except Exception as e:
        print(f'WARNING: QC image {output_path} not written: {type(e).__name__}: {e}')
