# BeadQC3D

**3D bead-based PSF and resolution quality control for fluorescence microscopy in Fiji/ImageJ.**

BeadQC3D is a Fiji/ImageJ Jython tool for automated detection of fluorescent sub-resolution beads in 3D image stacks, measurement of the point-spread function (PSF) in X, Y and Z, Gaussian-fit quality control, bead intensity measurements, batch analysis, and reproducible export of settings and run summaries.

> **What BeadQC3D measures:** the experimental width of the imaged bead PSF (FWHM) in X, Y and Z. These values are useful as practical resolution/QC metrics, but they are not the same as theoretical Abbe or Rayleigh resolution limits.

---

## Features

- 3D fluorescent bead detection from an XY maximum-intensity projection
- Undecimated cubic B-spline wavelet detection inspired by ThunderSTORM
- Automatic XYZ localization and local 3D peak refinement
- Independent Gaussian fitting of X, Y and Z intensity profiles
- FWHM-based PSF/resolution measurements in all three dimensions
- R²-based fit quality control
- Saturation detection
- Optional minimum-distance filtering between fitted beads
- Edge exclusion only when the immediate 8-neighbour XY region touches the image border
- Integrated 3D bead intensity with local background correction
- High-resolution labeled MAX projection showing accepted and excluded detections
- One QC plot per accepted bead showing X/Y/Z profiles and Gaussian fits
- Current-image and batch-folder modes
- Bio-Formats input, including multi-series microscopy files
- Optional channel-by-channel analysis of multichannel stacks
- Human-readable settings files that can be loaded again
- Run logs with detection thresholds, bead counts, QC summary and output paths
- Batch summary CSV
- Context-sensitive `?` help beside analysis/output parameters

---

## Requirements

- [Fiji](https://fiji.sc/)
- Fiji's Jython/Python scripting support
- Bio-Formats (normally included with Fiji)

No ThunderSTORM or MetroloJ_QC installation is required. BeadQC3D is an independent implementation and does not call either package directly.

---

## Installation and running

1. Download `BeadQC3D.py`.
2. Open Fiji.
3. Open the Fiji Script Editor (`File > New > Script`).
4. Select **Python** as the script language.
5. Open or paste `BeadQC3D.py` and press **Run**.

For routine use, the script can also be placed in a Fiji scripts/plugins directory so that it appears in the Fiji menu after restarting or refreshing the menus.

---

## Input

BeadQC3D can analyze either the currently open image or a folder of microscopy files.

Supported batch selections currently include:

- TIFF / OME-TIFF
- ND2
- CZI
- LIF
- LSM
- OIR
- VSI
- IMS
- custom file extensions

Batch mode processes every matching file directly inside the selected folder. **Include subfolders recursively** additionally searches nested folders; it does not control whether multiple files in the selected folder are processed.

### Multi-position and multi-series files

Bio-Formats is configured to open all series in a file. Each returned series is processed independently. This is suitable, for example, for multi-position ND2 or CZI files when positions are represented as separate Bio-Formats series.

If **Split multicolor stacks** is enabled, multichannel data are analyzed channel by channel.

### Time series

Timepoints are not batch-split. In batch mode, BeadQC3D analyzes the first timepoint of each series. In current-image mode, it analyzes the currently selected timepoint.

### Large CZI files

Large tiled or multi-position CZI files may take a long time to open because Bio-Formats must construct all requested series and CZI reader options such as stitching can add substantial overhead. If opening, rather than bead analysis, is the bottleneck, test the file manually with the Bio-Formats Importer and inspect the CZI-specific import options.

---

## Analysis workflow

### 1. XY projection

The XYZ volume is reduced to an XY maximum-intensity projection.

### 2. B-spline wavelet bead detection

Candidate beads are detected using an undecimated cubic B-spline wavelet:

```text
V1 = B-spline smoothing, step 1
V2 = B-spline smoothing of V1, step 2
F1 = image - V1
F  = V1 - V2
```

The cubic B-spline kernel is:

```text
[1, 4, 6, 4, 1] / 16
```

The detection criterion is:

```text
F >= threshold_multiplier * std(F1)
```

Only the **threshold noise estimate** `std(F1)` is calculated from the central 90% of the image width and height, excluding 5% on every border. This prevents artificial black borders from dominating the noise estimate. Filtering and candidate detection still use the full image.

Candidates must also be local maxima in the 8-connected XY neighbourhood.

### 3. Z localization

For each XY candidate, an intensity profile is calculated through Z from a small XY patch in the original stack. The same B-spline wavelet approach is applied in one dimension, and the strongest internal local maximum provides the initial Z estimate.

### 4. 3D peak refinement

The initial XYZ coordinate is refined in the raw image stack by searching a configurable local 3D neighbourhood for the brightest voxel.

Candidates converging to the same refined `(X, Y, Z)` voxel are merged; the candidate with the stronger XY wavelet response is retained.

### 5. Edge and saturation QC

A candidate is rejected as an edge bead only when its immediate 8-neighbour XY region touches the image border. There is no physical-distance edge margin and no Z-edge exclusion.

The bead intensity ROI is also checked for saturation. With `Saturation = 0`, BeadQC3D uses:

- 255 for 8-bit data
- 65535 for 16-bit data

For lower effective detector ranges stored in 16-bit images, set the actual saturation level manually, for example `4095` for 12-bit data.

### 6. X/Y/Z profile fitting

X, Y and Z profiles are fitted independently using ImageJ's built-in Gaussian curve fitter.

The ImageJ Gaussian model is:

```text
y = baseline + (peak - baseline) * exp(-(x-center)^2 / (2*sigma^2))
```

Profiles are averaged only perpendicular to the fitted axis to reduce sensitivity to the exact center voxel.

A fit is rejected if:

- any fitted parameter is non-finite
- peak <= 0
- peak <= baseline (inverted/non-positive Gaussian amplitude)
- sigma <= 0
- R² is below the configured minimum on any of X, Y or Z

A negative fitted baseline alone is allowed.

### 7. FWHM / PSF width

For a Gaussian with standard deviation `sigma`, the standard full width at half maximum is:

```text
FWHM = 2 * sqrt(2 * ln(2)) * sigma
     ≈ 2.35482 * sigma
```

BeadQC3D uses this standard conversion directly in the code:

```python
FWHM_FACTOR = 2.0 * sqrt(2.0 * log(2.0))
```

The Gaussian fit itself returns `sigma`; the factor only converts that fitted width to FWHM for reporting in X, Y and Z.

### 8. Post-fit neighbour QC

Neighbour filtering occurs after Gaussian/R² QC. Valid fitted candidates are ranked by their worst-axis R² (`min(R2_X, R2_Y, R2_Z)`), with XY wavelet strength used as a tie-breaker.

If two candidates are closer than the configured minimum bead distance, the better candidate is retained. Set the minimum distance to `0` to disable this filter.

### 9. Intensity measurement

Integrated bead intensity is measured in a configurable cuboidal 3D ROI centered on the refined peak voxel.

Background is estimated as the **third-darkest voxel** in that ROI:

```text
corrected_sum = raw_sum - background * number_of_voxels
```

---

## Default parameters

| Parameter | Default | Meaning |
|---|---:|---|
| Threshold multiplier | 1.5 | Multiplier applied to `std(F1)` for XY bead detection |
| Z patch radius | 1 px | Radius of XY patch used to build the Z profile |
| Refine XY | 2 px | XY search radius for brightest-voxel refinement |
| Refine Z | 3 slices | Z search radius for brightest-voxel refinement |
| Profile XY | 6 px | Half-width of X/Y profiles for Gaussian fitting |
| Profile Z | 10 slices | Half-width of Z profile for Gaussian fitting |
| Average XY | 1 px | Perpendicular lateral profile averaging radius |
| Average Z | 1 slice | Z averaging radius for X/Y profiles |
| Minimum R² | 0.90 | Required independently in X, Y and Z |
| Minimum bead distance | 2.0 µm | Post-fit minimum 3D distance; `0` disables |
| Saturation | 0 = auto | 255 for 8-bit, 65535 for 16-bit |
| Intensity ROI XY | 6 px | Intensity ROI half-width in XY |
| Intensity ROI Z | 10 slices | Intensity ROI half-width in Z |
| QC plot X range | -0.5 to +0.5 µm | Display only |
| QC Y max factor | 1.2 | Display scaling only |
| QC export scale | 2.0 | Plot export resolution only |
| MAX export scale | 4.0 | Labeled MAX export resolution only |
| MAX marker radius | 5 px | Display only |

Use the `?` buttons in the GUI for a short explanation of each parameter.

---

## Output

A `results` folder is created next to the source data. Depending on the input, series and channel identifiers are added to the filename.

### `<image>_bead_measurements.csv`

One row per accepted bead, including:

- refined peak XYZ coordinates
- fitted center XYZ coordinates
- FWHM X, Y and Z
- R² X, Y and Z
- fitted baselines
- peak intensity
- third-darkest background estimate
- ROI maximum and voxel count
- raw and background-corrected integrated intensity
- nearest accepted-bead distance
- XY and Z wavelet responses
- detection threshold

### `<image>_bead_exclusions.csv`

Records rejected candidates and the applicable QC reason, including edge, saturation, invalid Gaussian, insufficient R² and close-neighbour rejection.

### `<image>_beads_MAX_labeled.tif`

High-resolution maximum-intensity projection with:

- accepted beads: circle plus bead ID and X/Y/Z FWHM label
- excluded localized candidates: red circle without label

### `<image>_fit_QC.tif`

One slice per accepted bead showing measured X/Y/Z profiles and their fitted Gaussian curves. Curves are centered on their fitted Gaussian center. The display X range is fixed to -0.5 to +0.5 µm.

### `<image>_settings.txt`

Human-readable `key=value` settings file containing reusable analysis/output parameters and a concise summary of the run. It can be selected in **Load settings file** during a later analysis.

Loading a settings file does not overwrite the current input image/folder or batch file selection.

### `<image>_run.log`

Human-readable audit log containing:

- source, series and channel
- XYZ dimensions and voxel calibration
- `std(F1)` and calculated detection threshold
- number of XY candidates
- number of unique localized 3D candidates
- number of valid fitted candidates before neighbour QC
- accepted and excluded bead counts
- exclusion-reason counts
- parameters used
- output file paths

### `batch_summary.csv`

Batch-level overview across processed files/series/channels.

---

## Interpreting the result

BeadQC3D reports the experimental PSF width measured from fluorescent beads. The X/Y/Z FWHM values are useful for monitoring microscope performance and changes in effective resolution over time.

For optical resolution QC, use fluorescent beads sufficiently smaller than the expected PSF, acquire well-sampled 3D stacks, avoid saturation, and aim for good signal-to-background ratio. The MetroloJ_QC study emphasizes that bead PSF measurements depend on acquisition quality and recommends routine PSF monitoring as part of microscope QC.

Measured FWHM should not automatically be interpreted as a theoretical diffraction limit. Comparison with expected theoretical values depends on imaging modality, wavelength, numerical aperture, refractive index, sampling, bead size and acquisition conditions.

---

## Reproducibility and intended use

BeadQC3D is intended for practical microscope QC and longitudinal monitoring rather than as a replacement for a complete microscope qualification procedure. The settings and run-log outputs are designed so that each analysis can be reconstructed and audited.

For longitudinal QC, keep acquisition conditions as constant as possible and compare measurements acquired with the same bead preparation, objective, wavelength/channel, sampling and imaging settings.

---

## References

### PSF and microscope quality control

Faklaris O, et al. **Quality assessment in light microscopy for routine use through simple tools and robust metrics.** *Journal of Cell Biology.* 2022;221(11):e202107093.  
https://doi.org/10.1083/jcb.202107093

This work describes the MetroloJ_QC framework and bead-based PSF/FWHM measurements for routine microscope quality control. BeadQC3D adopts related QC concepts but is an independent implementation.

### Wavelet-based spot detection inspiration

Ovesný M, Křížek P, Borkovec J, Švindrych Z, Hagen GM. **ThunderSTORM: a comprehensive ImageJ plug-in for PALM and STORM data analysis and super-resolution imaging.** *Bioinformatics.* 2014;30(16):2389-2390.  
https://doi.org/10.1093/bioinformatics/btu202

BeadQC3D uses an independent cubic B-spline wavelet implementation inspired by the detection strategy used in ThunderSTORM. It does not call ThunderSTORM directly.

### Fiji

Schindelin J, et al. **Fiji: an open-source platform for biological-image analysis.** *Nature Methods.* 2012;9:676-682.  
https://doi.org/10.1038/nmeth.2019

### Bio-Formats

Linkert M, et al. **Metadata matters: access to image data in the real world.** *Journal of Cell Biology.* 2010;189(5):777-782.  
https://doi.org/10.1083/jcb.201004104

### ImageJ Gaussian fitting

BeadQC3D uses ImageJ's `ij.measure.CurveFitter.GAUSSIAN`, whose model is:

```text
y = a + (b-a) * exp(-(x-c)^2 / (2*d^2))
```

with `d` representing the Gaussian width/standard deviation used for FWHM conversion.  
ImageJ CurveFitter source: https://imagej.net/ij/developer/source/ij/measure/CurveFitter.java.html

---

## Independence from referenced tools

BeadQC3D does **not** embed, invoke or depend on ThunderSTORM or MetroloJ_QC code. The references above document scientific and algorithmic concepts that informed the workflow.

---

## Name

**BeadQC3D** = bead-based 3D point-spread-function and resolution quality control.
