# BeadQC3D Validation

Synthetic validation of BeadQC3D using 3D Gaussian bead stacks with known FWHM values.

- `simulate_beads.py` — generates synthetic bead stacks with defined XY and Z FWHM, randomized bead positions, background and noise.
- `synthetic_stacks/` — generated TIFF stacks used as ground truth.
- `measurements/` — BeadQC3D CSV output obtained from the synthetic stacks.

The measured X/Y/Z FWHM values can be compared directly with the ground-truth values encoded in the stack filenames.
![Synthetic bead validation – 200 nm XY / 600 nm Z](results/preview/Beads_trueFWHM_XY_200nm_Z_600nm_beads_MAX_labeled.png)

### Example fit

Synthetic beads with **200 nm XY / 600 nm Z FWHM**:

<a href="ground_truth_data/results/preview/Plot.PNG">
  <img src="ground_truth_data/results/preview/Plot.PNG" alt="Example Gaussian fit QC" width="600">
</a>
