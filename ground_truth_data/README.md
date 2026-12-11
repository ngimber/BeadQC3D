# BeadQC3D Validation

Simple synthetic validation of BeadQC3D using 3D Gaussian bead stacks with known FWHM values.

- `simulate_beads.py` — generates synthetic bead stacks with defined XY and Z FWHM, randomized bead positions, background and noise.
- `synthetic_stacks/` — generated TIFF stacks used as ground truth.
- `measurements/` — BeadQC3D CSV output obtained from the synthetic stacks.

The measured X/Y/Z FWHM values can be compared directly with the ground-truth values encoded in the stack filenames.
