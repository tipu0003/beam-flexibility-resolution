# Spatial dependence in stationary measurements

Peshave, A., Pierron, F., Lava, P., Moens, D., and Vandepitte, D. (2024). [Experimental dataset: stationary images for digital image correlation uncertainty quantification](https://doi.org/10.5281/zenodo.13375616). Zenodo, version 1. [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The same license applies to the derived observations here. The companion study on reference-frame bias and uncertainty is [Peshave et al. (2025)](https://doi.org/10.1007/s40799-024-00758-1).

## Data and scope

The source describes Set 1 as a stationary, clamped specimen with cross-polarization. From the first camera, frames 0 through 23 give 12 disjoint neighboring pairs. These records came from a single sequence. Each pair gives five parallel traces, all from the same two images. They do not represent 60 independent experiments. The data quantify apparent transverse movement on a nominally stationary specimen in image pixels. They supply neither the physical displacement precision of a beam survey nor any observation of beam damage.

This reanalysis uses a small-motion, local optical-flow estimate. It does not require the original stereo software or calibration. The ZIP reader checks each TIFF against its ZIP CRC and records a SHA-256 digest. No original image is redistributed. Set 1 images are 2,448 by 2,048 pixels. The analysis uses camera 0, native grayscale intensity, a Gaussian prefilter of one pixel standard deviation and the centered fourth-order derivatives of the mean image. Local least squares in 29 by 29 pixel windows fits the first image minus the second to the horizontal and vertical derivatives, the mean intensity and a constant. The first coefficient measures horizontal image motion. The procedure includes every window. A check on the first frame uses an imposed shift of +0.03 horizontal and −0.02 vertical pixels via cubic spline interpolation. This tests the estimator on known motion of the original texture, independently of the noise test.

The five image columns are 1,120, 1,184, 1,248, 1,312 and 1,376. Each column runs from row 124 to 1,924 in steps of three pixels, using zero-based indexing. All five lie inside the patterned central strip. The horizontal displacement component is transverse to the trace. The raw arrays retain any rigid drift. To estimate dependence, the summary removes a separate intercept and linear trend on each of the 60 traces and computes Pearson correlations of all pairs at the specified pixel separations. At a 3-pixel lag, two neighboring windows share 26 of 29 rows. At a 30-pixel lag the windows have no rows in common, although the image prefilter and gradients still use neighboring pixels. The spacing study examines lags of an existing trace and does not recompute the images at different camera resolutions.

## Reproduction

Run from this directory with Python 3.12, NumPy, SciPy and Pillow. The supplied stationary.npz is sufficient to regenerate the summary. The source extraction only needs selected TIFF byte ranges from the public ZIP.

```sh
python -m pip install numpy scipy pillow
python summarize.py
```

To process the original images again, run the following in a separate working copy. Pass the downloaded Repository.zip as a command-line argument to stationary.py if the server does not accept HTTP range requests.

```sh
python stationary.py
python summarize.py
```

The archive stores dx in pixels with dimensions 12 pairs by 5 lines by 601 samples. x and y identify the sampling coordinates. names and sha256 identify the TIFFs. control gives the horizontal estimates for the prescribed shift. max_cond stores the largest condition number of the centered three-column normal matrix in each pair. The summary files report unscaled pixel values, with the median and interquartile range taken over the 60 trace statistics. The last two columns in summary.csv bound the 12 within-pair medians. The raw source data carry no mapping from pixels on this specimen to displacement or position on a beam. Any use of the traces as errors added to a simulated beam requires a separately stated amplitude assumption.

The extension also uses 12 additional frame pairs (frames 24 through 47, camera 0) with nine columns at 32-pixel spacing from 1120 to 1376 pixels. Run python capture_extra.py in this directory, optionally passing the path of the original ZIP. The derived displacements in confirm.npz use the same estimator as stationary.npz. The controls use the first frame of each batch. See confirm_frames.csv for the frame names and digests. Three-line averaging uses columns 1120, 1248, 1376. Five-line averages use steps of 64 pixels. A single line uses 1248. Every line in each average comes from the same two frames. All derived arrays credit Peshave et al. (2024), https://doi.org/10.5281/zenodo.13375616 under CC BY 4.0. The archive contains derived pixel estimates, not source images.
