# BeadQC3D

**3D bead-based PSF and resolution quality control for fluorescence microscopy in Fiji/ImageJ.**

BeadQC3D detects fluorescent sub-resolution beads in 3D stacks and measures the experimental point-spread function (PSF) as **FWHM in X, Y and Z**. It is intended for routine microscope QC and performance monitoring.

[![BeadQC3D GUI](GUI.png)](GUI.png)

[Open the GUI screenshot at full size](GUI.png)

## Features

- Automated 3D bead detection and localization
- Independent Gaussian fits in X, Y and Z
- FWHM, R² and bead-intensity measurements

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
| Profile XY/Z / Average XY/Z | Defines the profiles used for Gaussian fitting |
| Minimum R² | Minimum accepted Gaussian-fit quality in X, Y and Z |
| Min bead distance | Optional exclusion of nearby beads; `0` disables it |
| Saturation | Saturation cutoff; `0` selects the image bit-depth maximum |
| ROI XY/Z | 3D region used for bead-intensity measurement |

## Measurement

Candidate beads are detected in an XY maximum-intensity projection using a cubic B-spline wavelet approach. The detection threshold is estimated from the central 90% of the image to reduce sensitivity to image borders artifacts. Each candidate is localized in Z and refined in the original 3D stack.

X, Y and Z profiles are fitted independently with ImageJ's Gaussian fitter. 

The resulting X/Y/Z FWHM values are practical experimental PSF-width / resolution-QC metrics. They are **not equivalent to theoretical Abbe or Rayleigh resolution limits**.

## Output

Results are written to a `results` folder next to the source data:

- `*_bead_measurements.csv` — accepted beads and measurements
- `*_bead_exclusions.csv` — rejected candidates and QC reason
- `*_beads_MAX_labeled.tif` — accepted and excluded detections colorcoded
- `*_fit_QC.tif` — X/Y/Z profiles and Gaussian fits
- `*_settings.txt` — reusable analysis settings
- `*_run.log` — run parameters, threshold, bead counts and QC summary
- `batch_summary.csv` — overview of batch analyses

## References

The XY candidate detector adapts the undecimated cubic B-spline wavelet detection concept described in:

Ovesný M, Křížek P, Borkovec J, Švindrych Z, Hagen GM. **ThunderSTORM: a comprehensive ImageJ plug-in for PALM and STORM data analysis and super-resolution imaging.** *Bioinformatics.* 2014;30:2389–2390. https://doi.org/10.1093/bioinformatics/btu202

Fiji/ImageJ:

Schindelin J, et al. **Fiji: an open-source platform for biological-image analysis.** *Nature Methods.* 2012;9:676–682. https://doi.org/10.1038/nmeth.2019

Bio-Formats:

Linkert M, et al. **Metadata matters: access to image data in the real world.** *Journal of Cell Biology.* 2010;189:777–782. https://doi.org/10.1083/jcb.201004104
