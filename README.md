# BeadQC3D

**3D bead-based PSF and resolution quality control for fluorescence microscopy in Fiji/ImageJ.**

BeadQC3D detects fluorescent sub-resolution beads in 3D stacks and measures the experimental point-spread function (PSF) as **FWHM in X, Y and Z**. It is intended for routine microscope QC and performance monitoring.

[![BeadQC3D GUI](GUI.png)](GUI.png)

[Open the GUI screenshot at full size](GUI.png)

## Features

- Automated 3D bead detection and localization
- Independent Gaussian fits in X, Y and Z
- FWHM and R² quality measurements
- Peak and background-corrected integrated bead intensities
- Batch processing with reproducibility logs and reusable settings

## Requirements

- Fiji/ImageJ
- Bio-Formats (included with standard Fiji installations)

## Use

Open `BeadQC3D.py` in **Fiji**, and run it.

Choose batch mode if required.

| Parameter | Purpose |
|---|---|
| Threshold multiplier | Controls bead-detection sensitivity |
| Z patch / Refine XY/Z | Controls initial 3D localization and local peak refinement |
| Profile XY/Z | Defines the half-width of the X/Y/Z profiles used for Gaussian fitting |
| Averaging thickness XY/Z | Total number of pixels/slices averaged perpendicular to the fitted profile axis; `3` means center ±1 |
| Minimum R² | Minimum accepted Gaussian-fit quality in X, Y and Z |
| Min bead distance | Optional exclusion of nearby beads; `0` disables it |
| Saturation | Saturation cutoff; `0` selects the image bit-depth maximum |
| ROI XY/Z | Half-width of the 3D cuboidal region used for bead-intensity measurement |

## Measurement

Candidate beads are detected in an XY maximum-intensity projection using a cubic B-spline wavelet approach. The detection threshold is estimated from the central 90% of the image to reduce sensitivity to image border artifacts. Each candidate is localized in Z and refined in the original 3D stack to the brightest nearby voxel.

X, Y and Z intensity profiles are then extracted around the refined bead position and fitted independently with ImageJ's Gaussian fitter. The fitted centers provide subpixel/subslice PSF positions, while the Gaussian widths are converted to FWHM.

The resulting X/Y/Z FWHM values are practical experimental PSF-width / resolution-QC metrics. They are **not equivalent to theoretical Abbe or Rayleigh resolution limits**.

Bead intensity is measured separately in a 3D cuboidal ROI centered on the refined bead position. With the default ROI values (`XY = 6`, `Z = 10`), the nominal ROI is **13 × 13 × 21 voxels**. The script records the raw integrated intensity and a background-corrected value using the third-darkest voxel in the ROI as the local background estimate:

`corrected intensity = raw sum - background × number of voxels`

## Output

Results are written to a `results` folder next to the source data.

### `*_bead_measurements.csv`

Contains one row for every **accepted bead**, including:

- refined peak position in X, Y and Z
- fitted Gaussian center in X, Y and Z
- FWHM in X, Y and Z
- R² of each Gaussian fit
- fitted baseline for each axis
- refined peak intensity
- maximum intensity within the 3D intensity ROI
- third-darkest ROI voxel used as background estimate
- number of voxels in the intensity ROI
- raw integrated bead intensity
- background-corrected integrated bead intensity
- nearest accepted-bead distance
- XY and Z wavelet responses and the applied detection threshold

### `*_bead_exclusions.csv`

Contains rejected candidates and the corresponding QC reason, such as:

- image edge
- saturation
- invalid Gaussian fit
- R² below the required threshold
- bead too close to a better valid candidate

Relevant diagnostic values are included where applicable.

### `*_beads_MAX_labeled.tif`

Labeled XY maximum-intensity projection for visual QC:

- accepted beads: circle plus bead ID and X/Y/Z FWHM
- excluded candidates: red circle without label

### `*_fit_QC.tif`

One QC image per accepted bead showing the measured X, Y and Z intensity profiles together with their Gaussian fits and the resulting FWHM and R² values.

### Reproducibility files

- `*_settings.txt` — reusable analysis and output settings
- `*_run.log` — image calibration, threshold calculation, candidate counts, accepted/excluded counts, exclusion reasons, parameters and output paths
- `batch_summary.csv` — overview of all images/series/channels processed in batch mode, including candidate and QC counts

## Validation example

BeadQC3D was validated using simulated 3D Gaussian bead stacks with defined ground-truth PSF widths. The example below shows beads simulated with **200 nm XY / 600 nm Z FWHM**.

<a href="ground_truth_data/results/preview/Beads_trueFWHM_XY_200nm_Z_600nm_beads_MAX_labeled.png">
  <img src="ground_truth_data/results/preview/Beads_trueFWHM_XY_200nm_Z_600nm_beads_MAX_labeled.png"
       alt="Synthetic bead validation"
       width="350">
</a>

<br><br>

Corresponding Gaussian profile fits and measured FWHM values for an individual bead:

<img src="ground_truth_data/results/preview/Plot.PNG"
     alt="BeadQC3D Gaussian fit QC"
     width="600">
     
## References

The XY candidate detector adapts the undecimated cubic B-spline wavelet detection concept described in:

Ovesný M, Křížek P, Borkovec J, Švindrych Z, Hagen GM. **ThunderSTORM: a comprehensive ImageJ plug-in for PALM and STORM data analysis and super-resolution imaging.** *Bioinformatics.* 2014;30:2389–2390. https://doi.org/10.1093/bioinformatics/btu202

Related bead-based PSF-QC concepts are described in:

Faklaris O, Bancel-Vallée L, Dauphin A, et al. **Quality assessment in light microscopy for routine use through simple tools and robust metrics.** *Journal of Cell Biology.* 2022;221(11):e202107093. https://doi.org/10.1083/jcb.202107093

Fiji/ImageJ:

Schindelin J, et al. **Fiji: an open-source platform for biological-image analysis.** *Nature Methods.* 2012;9:676–682. https://doi.org/10.1038/nmeth.2019

Bio-Formats:

Linkert M, et al. **Metadata matters: access to image data in the real world.** *Journal of Cell Biology.* 2010;189:777–782. https://doi.org/10.1083/jcb.201004104
