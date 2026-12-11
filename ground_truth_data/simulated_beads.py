import os
import numpy as np
import tifffile

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

OUT = r"Y:\LLS\StaffOnly\01Exp_Beads\BeadsNoDye\Analysis_new\FiJiBased\Simulations"
os.makedirs(OUT, exist_ok=True)

# Stack calibration
PX_XY = 0.10   # um / pixel
PX_Z  = 0.30   # um / slice

# Stack size Z, Y, X
SHAPE = (31, 256, 256)

N_BEADS = 15

BACKGROUND = 100
PEAK = 5000
NOISE_SD = 15

# Four test stacks: (XY FWHM, Z FWHM) in um
TESTS = [
    (0.20, 0.60),
    (0.25, 0.70),
    (0.30, 0.80),
    (0.40, 1.00),
]

rng = np.random.default_rng(42)

FWHM_TO_SIGMA = 1.0 / 2.354820045


# ------------------------------------------------------------
# Generate one stack
# ------------------------------------------------------------

def make_stack(fwhm_xy, fwhm_z):

    nz, ny, nx = SHAPE

    sigma_x_px = fwhm_xy * FWHM_TO_SIGMA / PX_XY
    sigma_y_px = sigma_x_px
    sigma_z_px = fwhm_z * FWHM_TO_SIGMA / PX_Z

    stack = np.full(SHAPE, BACKGROUND, dtype=np.float32)
#
    z_grid, y_grid, x_grid = np.indices(SHAPE)

    # Keep beads away from borders
    xs = rng.uniform(20, nx - 20, N_BEADS)
    ys = rng.uniform(20, ny - 20, N_BEADS)
    zs = rng.uniform(6, nz - 6, N_BEADS)

    for x0, y0, z0 in zip(xs, ys, zs):

        # Slight intensity variation between beads
        amplitude = PEAK * rng.uniform(0.8, 1.2)

        bead = amplitude * np.exp(
            -(
                ((x_grid - x0) ** 2) / (2 * sigma_x_px ** 2)
                + ((y_grid - y0) ** 2) / (2 * sigma_y_px ** 2)
                + ((z_grid - z0) ** 2) / (2 * sigma_z_px ** 2)
            )
        )

        stack += bead

    # Simple camera/read noise
    stack += rng.normal(0, NOISE_SD, SHAPE)

    stack = np.clip(stack, 0, 65535)
    return stack.astype(np.uint16)


# ------------------------------------------------------------
# Make the four files
# ------------------------------------------------------------

for fwhm_xy, fwhm_z in TESTS:

    stack = make_stack(fwhm_xy, fwhm_z)

    filename = (
        "Beads_trueFWHM_XY_%03dnm_Z_%03dnm.tif"
        % (round(fwhm_xy * 1000), round(fwhm_z * 1000))
    )

    path = os.path.join(OUT, filename)

    tifffile.imwrite(
        path,
        stack,
        imagej=True,
        metadata={
            "axes": "ZYX",
            "spacing": PX_Z,
            "unit": "um",
        },
        resolution=(
            1.0 / PX_XY,
            1.0 / PX_XY,
        ),
    )

    print("Saved:", path)

# print("Done.")