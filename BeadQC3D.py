"""3D bead detection, PSF measurement and QC for Fiji / ImageJ (Jython)

niclas.gimber@charite.de

METHOD
------

Input and batch handling
~~~~~~~~~~~~~~~~~~~~~~~~
1. Current-image mode analyses only the open image.

2. Batch-folder mode analyses every matching microscopy file directly in
   the selected folder. The "Include subfolders recursively" checkbox only
   controls whether matching files in nested folders are added as well.
   Existing "results" folders are skipped during recursive searches.

3. Bio-Formats opens all series in each file. Multichannel images can be
   split and analysed channel by channel.


Bead detection and XYZ localization
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
4. Each XYZ volume is reduced to an XY maximum-intensity projection.

5. Candidate beads are detected in that projection with the same
   undecimated cubic B-spline wavelet used throughout this script:

       V1 = B-spline smoothing, step 1
       V2 = B-spline smoothing of V1, step 2
       F1 = image - V1
       F  = V1 - V2

   Cubic B-spline kernel:

       [1, 4, 6, 4, 1] / 16

   The detection threshold is:

       F >= threshold_multiplier * std(F1)

   For threshold estimation only, std(F1) is measured in the central
   90% of the image width and height (5% ignored on each border).
   Filtering and candidate detection still use the full image.

   Candidates must be local maxima in the 8-connected XY neighbourhood.

6. For every XY candidate, a Z intensity profile is calculated from a
   small XY patch in the original stack. The same 1D B-spline wavelet is
   applied along Z and the strongest internal local maximum gives the
   initial Z estimate.

7. The XYZ position is then refined in the original stack by searching a
   small 3D neighbourhood for the brightest voxel.

8. Candidates that converge to the exact same refined (X, Y, Z) voxel are
   merged; the candidate with the stronger XY wavelet response is kept.


PSF fitting and quality control
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
9. Only a bead whose immediate 8-neighbour XY region touches the actual
   image border is excluded as an edge bead. There is no physical-distance
   edge margin and no Z-edge exclusion.

10. Integrated intensity is measured in a 3D cuboidal ROI. Background is
    the third-darkest voxel in that ROI:

        corrected_sum = raw_sum - background * number_of_voxels

    Saturated candidates are rejected before fitting.

11. X, Y and Z profiles are fitted independently with ImageJ's Gaussian
    curve fitter. Profiles are averaged only perpendicular to the fitted
    axis. The GUI specifies the total averaging thickness. A thickness of
    3 spans the center plus one neighbouring pixel/slice on each side.

    ImageJ Gaussian model:

        y = baseline
            + (peak - baseline)
            * exp(-(x-center)^2 / (2*sigma^2))

    Negative fitted baselines are allowed. A fit is invalid if parameters
    are non-finite, peak <= 0, peak <= baseline, or sigma <= 0.

12. All three axes must satisfy the configured minimum R2. FWHM is
    calculated from sigma with the FWHM_FACTOR constant defined below.

13. Neighbour filtering is applied only after Gaussian and R2 QC. Valid
    fitted candidates are sorted by their minimum X/Y/Z R2; ties are broken
    by XY wavelet response. When two valid candidates are closer than the
    configured minimum bead distance, only the better candidate is kept.


Output
~~~~~~
14. A "results" folder is created next to each source image.

    Files:
        <image>_bead_measurements.csv
        <image>_bead_exclusions.csv
        <image>_beads_MAX_labeled.tif
        <image>_fit_QC.tif
        <image>_settings.txt
        <image>_run.log

    The settings TXT stores all reusable analysis/output parameters. It can
    be selected in the GUI on a later run to restore those parameters. The
    input source/folder is deliberately not overwritten when settings are
    reloaded.

    The run log stores the important reproducibility summary: image size and
    calibration, calculated detection threshold, XY/3D candidate counts,
    accepted/excluded counts, exclusion reasons, parameters and output paths.

    The measurement CSV contains accepted beads only.

    The labeled MAX projection contains:
        - accepted beads: circle + ID/FWHM label
        - excluded initial 3D candidates: red circle without label

    The QC TIFF contains one X/Y/Z Gaussian-fit plot per accepted bead.


REFERENCES
----------

ThunderSTORM detection strategy:
Ovesny M, Krizek P, Borkovec J, Svindrych Z, Hagen GM.
Bioinformatics. 2014;30:2389-2390.
doi:10.1093/bioinformatics/btu202

MetroloJ_QC-inspired PSF/QC concepts:
Quality assessment in light microscopy for routine use through simple
tools and robust metrics.
Journal of Cell Biology. 2022;221:e202107093.
doi:10.1083/jcb.202107093

This is an independent implementation. It does not call ThunderSTORM or
MetroloJ_QC classes directly.
"""
from ij import IJ, ImagePlus, ImageStack, WindowManager
from ij.plugin import ZProjector, Duplicator, ChannelSplitter
from ij.plugin.filter import Convolver
from ij.gui import Overlay, OvalRoi, TextRoi, Plot
from ij.measure import ResultsTable, CurveFitter
from ij.process import Blitter, ImageProcessor
from ij.io import FileSaver, DirectoryChooser
from fiji.util.gui import GenericDialogPlus
from loci.plugins import BF
# Jython-safe import: package name 'in' cannot be written in a normal import.
ImporterOptions = __import__('loci.plugins.in', globals(), locals(), ['ImporterOptions']).ImporterOptions
from jarray import array
from java.lang import Double
from java.awt import Font, Color, Panel, GridLayout, Label, TextField, Checkbox, Button, FlowLayout
from java.awt.event import ActionListener
from math import sqrt, log, exp
from datetime import datetime
import codecs
import os
FWHM_FACTOR = 2.0 * sqrt(2.0 * log(2.0))
QC_X_RANGE_UM = 1.0
CFG = None
FILE_TYPES = [
    'TIFF (.tif, .tiff)',
    'OME-TIFF (.ome.tif, .ome.tiff)',
    'ND2 (.nd2)',
    'CZI (.czi)',
    'LIF (.lif)',
    'LSM (.lsm)',
    'OIR (.oir)',
    'VSI (.vsi)',
    'IMS (.ims)',
    'All common microscopy files',
    'Custom extension',
]
FILE_EXTENSIONS = {
    'TIFF (.tif, .tiff)': ['.tif', '.tiff'],
    'OME-TIFF (.ome.tif, .ome.tiff)': ['.ome.tif', '.ome.tiff'],
    'ND2 (.nd2)': ['.nd2'],
    'CZI (.czi)': ['.czi'],
    'LIF (.lif)': ['.lif'],
    'LSM (.lsm)': ['.lsm'],
    'OIR (.oir)': ['.oir'],
    'VSI (.vsi)': ['.vsi'],
    'IMS (.ims)': ['.ims'],
    'All common microscopy files': [
        '.ome.tiff', '.ome.tif', '.tiff', '.tif', '.nd2', '.czi',
        '.lif', '.lsm', '.oir', '.vsi', '.ims'
    ],
}

# =============================================================================
# GUI AND SETTINGS
# =============================================================================
# The first controls are native GenericDialogPlus widgets. The parameter area
# uses compact AWT panels so the dialog stays reasonably small.

def get_settings():
    gd = GenericDialogPlus('3D Bead PSF Analysis')
    gd.addMessage('INPUT')
    gd.addChoice('Input_mode', ['Current image', 'Batch folder'], 'Current image')
    gd.addDirectoryField('Batch_folder', '')
    gd.addChoice('Batch_file_type', FILE_TYPES, 'TIFF (.tif, .tiff)')
    gd.addStringField('Custom_extension', '.tif', 10)
    gd.addCheckbox('Include_subfolders_recursively', False)
    gd.addCheckbox('Split_multicolor_stacks', True)
    gd.addFileField('Load_settings_file_optional', '')
    gd.addMessage('Optional settings file overrides analysis/output parameters below.')
    gd.addMessage('PARAMETERS')
    main_panel = Panel(GridLayout(1, 3, 18, 0))
    detection_panel = Panel(GridLayout(0, 2, 6, 3))
    qc_panel = Panel(GridLayout(0, 2, 6, 3))
    output_panel = Panel(GridLayout(0, 2, 6, 3))

    # Short help text shown by the ? buttons. These buttons are informational
    # only; they do not modify any setting.
    help_text = {
        'threshold': (
            'Detection threshold = multiplier x std(F1).\n\n'
            'std(F1) is estimated from the central 90% in X and Y so black '
            'image borders do not dominate the noise estimate. Detection itself '
            'still runs over the full image.\n\n'
            'Higher value: fewer detections.\nLower value: more detections.'
        ),
        'z_patch': (
            'Half-width of the XY patch averaged at every Z slice to build the '
            'initial Z profile.\n\nRadius 1 = a 3 x 3 pixel patch.'
        ),
        'refine_xy': (
            'After an initial XYZ position is found, the raw stack is searched '
            'within +/- this many XY pixels for the brightest voxel.'
        ),
        'refine_z': (
            'After initial Z localization, the raw stack is searched within +/- '
            'this many Z slices for the brightest voxel.'
        ),
        'profile_xy': (
            'Half-width of the X and Y intensity profiles used for Gaussian PSF '
            'fitting. Radius 6 gives up to 13 samples along X or Y.'
        ),
        'profile_z': (
            'Half-width of the Z intensity profile used for Gaussian PSF fitting. '
            'Radius 10 gives up to 21 Z samples.'
        ),
        'avg_xy': (
            'Total averaging thickness in XY, perpendicular to the fitted profile axis. '
            'It reduces sensitivity to the exact center voxel.\n\n'
            'Use an odd value: 1 = center only, 3 = center +/-1, 5 = center +/-2.'
        ),
        'avg_z': (
            'Total averaging thickness in Z used when building the X and Y profiles.\n\n'
            'Use an odd value: 1 = center only, 3 = center +/-1, 5 = center +/-2.'
        ),
        'min_r2': (
            'Minimum Gaussian fit R-squared required independently for X, Y and Z. '
            'The bead is accepted only if all three fits pass.\n\n'
            'Higher value = stricter fit QC.'
        ),
        'min_distance': (
            'Minimum 3D distance between valid fitted beads. Close candidates are '
            'resolved after fitting: the candidate with the better minimum X/Y/Z '
            'R-squared is kept; XY wavelet strength breaks a tie.\n\n'
            'Set to 0 to disable this filter.'
        ),
        'saturation': (
            'Maximum allowed pixel value in the bead intensity ROI.\n\n'
            '0 = automatic: 255 for 8-bit and 65535 for 16-bit images. '
            'For lower effective camera ranges stored in 16-bit data, enter the '
            'true saturation value manually (for example 4095 for 12-bit data).'
        ),
        'intensity_xy': (
            'XY half-width of the cuboidal ROI used for integrated bead intensity. '
            'The ROI is centered on the refined peak voxel.'
        ),
        'intensity_z': (
            'Z half-width, in slices, of the cuboidal ROI used for integrated bead '
            'intensity. Background is the third-darkest voxel in this ROI.'
        ),
        'edge_rule': (
            'A candidate is excluded for the image edge only when its immediate '
            '8-neighbour XY region touches the image border. There is no physical '
            'distance margin and no Z-edge exclusion.'
        ),
        'baseline': (
            'A negative fitted Gaussian baseline is allowed. A fit is rejected only '
            'when the Gaussian is invalid, the peak is non-positive, the peak is not '
            'above baseline, sigma is non-positive, or R-squared fails QC.'
        ),
        'x_range': (
            'Display range of the Gaussian-fit QC plots only. It is fixed to '
            '-0.5 to +0.5 um and does not affect fitting or measurements.'
        ),
        'qc_y': (
            'QC-plot display scaling only. The Y-axis maximum is this factor times '
            'the largest measured/fitted intensity shown in the plot.'
        ),
        'qc_font': 'Font size used in the exported Gaussian-fit QC plots.',
        'qc_scale': (
            'Resolution scale factor for exported Gaussian-fit QC plots. Higher '
            'values make larger output images but do not change the analysis.'
        ),
        'max_font': 'Font size of accepted-bead labels in the MAX projection.',
        'max_scale': (
            'Resolution scale factor for the saved labeled MAX projection. It only '
            'changes export resolution, not detection or measurements.'
        ),
        'marker_radius': (
            'Radius of the circles drawn around detected candidates in the saved MAX '
            'projection. This is display-only and does not define an analysis ROI.'
        ),
        'roi_width': 'Line width of the circles in the saved MAX projection.',
        'show_max': (
            'Show the labeled MAX projection in Fiji after saving it. The file is '
            'saved regardless of this checkbox.'
        ),
        'show_qc': (
            'Show the Gaussian-fit QC stack in Fiji after saving it. The file is '
            'saved regardless of this checkbox.'
        ),
        'show_tables': (
            'Show measurement/exclusion tables in Fiji. CSV output is saved '
            'regardless of this checkbox.'
        ),
    }

    help_listeners = []

    class HelpListener(ActionListener):
        def __init__(self, title, message):
            self.title = title
            self.message = message

        def actionPerformed(self, event):
            IJ.showMessage(self.title, self.message)

    def help_button(title, message):
        button = Button('?')
        button.setFont(Font('SansSerif', Font.BOLD, 11))
        listener = HelpListener(title, message)
        help_listeners.append(listener)
        button.addActionListener(listener)
        return button

    def add_header(panel, text):
        header = Label(text)
        header.setFont(Font('SansSerif', Font.BOLD, 12))
        panel.add(header)
        panel.add(Label(''))

    def add_field(panel, label_text, default_value, message):
        panel.add(Label(label_text))
        row = Panel(FlowLayout(FlowLayout.LEFT, 2, 0))
        control = TextField(str(default_value), 7)
        row.add(control)
        row.add(help_button(label_text, message))
        panel.add(row)
        return control

    def add_check(panel, text, default_value, message):
        panel.add(Label(''))
        row = Panel(FlowLayout(FlowLayout.LEFT, 2, 0))
        control = Checkbox(text, default_value)
        row.add(control)
        row.add(help_button(text, message))
        panel.add(row)
        return control

    def add_info(panel, label_text, value_text, message):
        panel.add(Label(label_text))
        row = Panel(FlowLayout(FlowLayout.LEFT, 2, 0))
        row.add(Label(value_text))
        row.add(help_button(label_text, message))
        panel.add(row)

    add_header(detection_panel, 'DETECTION')
    threshold_field = add_field(detection_panel, 'Threshold multiplier', 1.5, help_text['threshold'])
    z_patch_field = add_field(detection_panel, 'Z patch radius [px]', 1, help_text['z_patch'])
    refine_xy_field = add_field(detection_panel, 'Refine XY [px]', 2, help_text['refine_xy'])
    refine_z_field = add_field(detection_panel, 'Refine Z [slices]', 3, help_text['refine_z'])
    add_header(detection_panel, 'PROFILE FITTING')
    profile_xy_field = add_field(detection_panel, 'Profile XY [px]', 6, help_text['profile_xy'])
    profile_z_field = add_field(detection_panel, 'Profile Z [slices]', 10, help_text['profile_z'])
    avg_xy_field = add_field(detection_panel, 'Averaging thickness XY [px]', 3, help_text['avg_xy'])
    avg_z_field = add_field(detection_panel, 'Averaging thickness Z [slices]', 3, help_text['avg_z'])
    min_r2_field = add_field(detection_panel, 'Minimum R2', 0.9, help_text['min_r2'])

    add_header(qc_panel, 'BEAD QC')
    min_distance_field = add_field(qc_panel, 'Min bead distance [um]', 2.0, help_text['min_distance'])
    saturation_field = add_field(qc_panel, 'Saturation (0=auto)', 0, help_text['saturation'])
    add_header(qc_panel, 'INTENSITY')
    intensity_xy_field = add_field(qc_panel, 'ROI XY [px]', 6, help_text['intensity_xy'])
    intensity_z_field = add_field(qc_panel, 'ROI Z [slices]', 10, help_text['intensity_z'])
    add_info(qc_panel, 'Edge rule', '8-neighbour XY border only', help_text['edge_rule'])
    add_info(qc_panel, 'Fit baseline', 'negative allowed', help_text['baseline'])

    add_header(output_panel, 'QC PLOTS')
    add_info(output_panel, 'X range', '-0.5 to +0.5 um', help_text['x_range'])
    qc_y_field = add_field(output_panel, 'Y max factor', 1.2, help_text['qc_y'])
    qc_font_field = add_field(output_panel, 'Font size', 6, help_text['qc_font'])
    qc_scale_field = add_field(output_panel, 'Export scale', 2.0, help_text['qc_scale'])
    add_header(output_panel, 'MAX EXPORT')
    max_font_field = add_field(output_panel, 'Label font', 10, help_text['max_font'])
    max_scale_field = add_field(output_panel, 'Export scale', 4.0, help_text['max_scale'])
    marker_radius_field = add_field(output_panel, 'ROI radius [px]', 5, help_text['marker_radius'])
    roi_width_field = add_field(output_panel, 'ROI line width', 0.5, help_text['roi_width'])
    add_header(output_panel, 'DISPLAY')
    show_projection_check = add_check(output_panel, 'Show MAX', False, help_text['show_max'])
    show_qc_check = add_check(output_panel, 'Show QC', False, help_text['show_qc'])
    show_tables_check = add_check(output_panel, 'Show tables', False, help_text['show_tables'])
    main_panel.add(detection_panel)
    main_panel.add(qc_panel)
    main_panel.add(output_panel)
    gd.addPanel(main_panel)
    gd.addMessage(
    "niclas.gimber@charite.de"
	)
    gd.showDialog()
    if gd.wasCanceled():
        return None

    def read_float(control, name):
        text = control.getText().strip().replace(',', '.')
        try:
            return float(text)
        except:
            IJ.error('3D Bead PSF', 'Invalid value for ' + name + ':\n' + text)
            raise ValueError(name)

    def read_int(control, name):
        return int(round(read_float(control, name)))

    def read_averaging_radius(control, name):
        thickness = read_int(control, name)
        if thickness < 1 or thickness % 2 == 0:
            IJ.error(
                '3D Bead PSF',
                name + ' must be a positive odd number (1, 3, 5, ...).'
            )
            raise ValueError(name)
        return (thickness - 1) // 2

    settings = {}
    settings['input_mode'] = gd.getNextChoice()
    settings['batch_folder'] = gd.getNextString()
    settings['file_type'] = gd.getNextChoice()
    settings['custom_extension'] = gd.getNextString()
    settings['recursive'] = gd.getNextBoolean()
    settings['split_channels'] = gd.getNextBoolean()
    load_settings_path = gd.getNextString().strip()
    settings['threshold_multiplier'] = read_float(threshold_field, 'Threshold multiplier')
    settings['z_patch_radius'] = max(0, read_int(z_patch_field, 'Z patch radius'))
    settings['refine_radius_xy'] = max(0, read_int(refine_xy_field, 'Refinement radius XY'))
    settings['refine_radius_z'] = max(0, read_int(refine_z_field, 'Refinement radius Z'))
    settings['profile_radius_xy'] = max(1, read_int(profile_xy_field, 'Profile radius XY'))
    settings['profile_radius_z'] = max(1, read_int(profile_z_field, 'Profile radius Z'))
    settings['profile_avg_radius_xy'] = read_averaging_radius(avg_xy_field, 'Averaging thickness XY')
    settings['profile_avg_radius_z'] = read_averaging_radius(avg_z_field, 'Averaging thickness Z')
    settings['min_r2'] = read_float(min_r2_field, 'Minimum R2')
    settings['min_bead_distance_um'] = max(0.0, read_float(min_distance_field, 'Minimum bead distance'))
    saturation = read_float(saturation_field, 'Saturation')
    if saturation <= 0:
        settings['saturation_value'] = None
    else:
        settings['saturation_value'] = saturation
    settings['intensity_radius_xy'] = max(1, read_int(intensity_xy_field, 'Intensity ROI radius XY'))
    settings['intensity_radius_z'] = max(1, read_int(intensity_z_field, 'Intensity ROI radius Z'))
    settings['qc_y_factor'] = max(1.0, read_float(qc_y_field, 'QC Y maximum factor'))
    settings['qc_font_size'] = max(3, read_int(qc_font_field, 'QC font size'))
    settings['qc_export_scale'] = max(1.0, read_float(qc_scale_field, 'QC export scale'))
    settings['max_label_font_size'] = max(6, read_int(max_font_field, 'MAX label font size'))
    settings['max_export_scale'] = max(1.0, read_float(max_scale_field, 'MAX export scale'))
    settings['marker_radius'] = max(1.0, read_float(marker_radius_field, 'Marker radius'))
    settings['roi_line_width'] = max(0.25, read_float(roi_width_field, 'ROI line width'))
    settings['show_projection'] = show_projection_check.getState()
    settings['show_qc'] = show_qc_check.getState()
    settings['show_tables'] = show_tables_check.getState()
    settings['qc_plot_width'] = 650
    settings['qc_plot_height'] = 420
    settings['loaded_settings_file'] = load_settings_path
    if len(load_settings_path) > 0:
        apply_saved_settings(settings, load_settings_path)
    return settings

# =============================================================================
# GENERAL UTILITIES
# =============================================================================

def valid_number(value):
    try:
        return not Double.isNaN(value) and (not Double.isInfinite(value))
    except:
        return False

def clean_filename(name):
    lower = name.lower()
    extensions = ['.ome.tiff', '.ome.tif', '.tiff', '.tif', '.nd2', '.czi', '.lif', '.lsm', '.oir', '.vsi', '.ims']
    for extension in extensions:
        if lower.endswith(extension):
            name = name[:-len(extension)]
            break
    for char in ('\\', '/', ':', '*', '?', '"', '<', '>', '|'):
        name = name.replace(char, '_')
    return name

def safe_unit(unit):
    if unit is None:
        return 'unit'
    unit = unit.replace(u"\u00b5", 'u')
    unit = unit.replace(u"\u03bc", 'u')
    return unit.replace(' ', '_').replace('/', '_')

def normalized_unit(unit):
    if unit is None:
        return ''
    value = unit.lower()
    value = value.replace(u"\u00b5", 'u')
    value = value.replace(u"\u03bc", 'u')
    return value.strip()

def um_to_current_unit(unit):
    name = normalized_unit(unit)
    if name in ('um', 'micron', 'microns', 'micrometer', 'micrometers', 'micrometre', 'micrometres'):
        return 1.0
    if name in ('nm', 'nanometer', 'nanometers', 'nanometre', 'nanometres'):
        return 1000.0
    if name in ('mm', 'millimeter', 'millimeters', 'millimetre', 'millimetres'):
        return 0.001
    if name in ('m', 'meter', 'meters', 'metre', 'metres'):
        return 1e-06
    print("WARNING: unknown spatial unit '%s'." % unit)
    print('um settings will be interpreted directly in the current image unit.')
    return 1.0

def count_reason(reason_counts, reason):
    if reason not in reason_counts:
        reason_counts[reason] = 0
    reason_counts[reason] += 1

# =============================================================================
# REPRODUCIBILITY: SETTINGS + RUN LOG
# =============================================================================
# Settings files use simple key=value lines so they remain human-readable and
# independent of Python/Java serialization. Only the reusable analysis/output
# parameters below are restored. Input mode, folders and batch file selection
# always remain under the user's control for the current run.

RELOADABLE_SETTINGS = [
    'split_channels',
    'threshold_multiplier',
    'z_patch_radius',
    'refine_radius_xy',
    'refine_radius_z',
    'profile_radius_xy',
    'profile_radius_z',
    'profile_avg_radius_xy',
    'profile_avg_radius_z',
    'min_r2',
    'min_bead_distance_um',
    'saturation_value',
    'intensity_radius_xy',
    'intensity_radius_z',
    'qc_y_factor',
    'qc_font_size',
    'qc_export_scale',
    'max_label_font_size',
    'max_export_scale',
    'marker_radius',
    'roi_line_width',
    'show_projection',
    'show_qc',
    'show_tables',
    'qc_plot_width',
    'qc_plot_height',
]

def write_text_file(path, lines):
    handle = codecs.open(path, 'w', 'utf-8')
    try:
        for line in lines:
            handle.write(u'%s\n' % line)
    finally:
        handle.close()

def setting_to_text(value):
    if value is None:
        return 'None'
    if isinstance(value, bool):
        return 'true' if value else 'false'
    return str(value)

def parse_saved_setting(key, text, current_value):
    value = text.strip()
    if key == 'saturation_value':
        if value.lower() in ('none', 'auto', ''):
            return None
        return float(value)
    if isinstance(current_value, bool):
        return value.lower() in ('1', 'true', 'yes', 'on')
    if isinstance(current_value, int):
        return int(round(float(value)))
    if isinstance(current_value, float):
        return float(value)
    return value

def apply_saved_settings(settings, path):
    if not os.path.isfile(path):
        IJ.error('3D Bead PSF', 'Settings file not found:\n' + path)
        return
    loaded = 0
    handle = codecs.open(path, 'r', 'utf-8')
    try:
        for raw_line in handle:
            line = raw_line.strip()
            if len(line) == 0 or line.startswith('#') or '=' not in line:
                continue
            key, value = line.split('=', 1)
            key = key.strip()
            if key not in RELOADABLE_SETTINGS or key not in settings:
                continue
            try:
                settings[key] = parse_saved_setting(key, value, settings[key])
                loaded += 1
            except Exception as error:
                print("WARNING: could not load setting '%s': %s" % (key, error))
    finally:
        handle.close()
    print('Loaded %d settings from: %s' % (loaded, path))

def save_settings_file(path, result=None):
    lines = [
        '# 3D Bead PSF Analysis settings',
        '# Saved: ' + datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
        '# Select this file in Load_settings_file_optional to restore parameters.',
        '# Input source/folder/file selection is intentionally not restored.',
        '# Detection threshold noise estimate: central 90% width x 90% height.',
        '# QC X display range [um]: ' + str(QC_X_RANGE_UM),
        '# FWHM_FACTOR: ' + str(FWHM_FACTOR),
        '',
    ]
    for key in RELOADABLE_SETTINGS:
        if key in CFG:
            lines.append('%s=%s' % (key, setting_to_text(CFG[key])))
    lines.extend([
        '',
        '# Run input/provenance (not reloaded)',
        '# input_mode=' + str(CFG.get('input_mode', '')),
        '# batch_folder=' + str(CFG.get('batch_folder', '')),
        '# file_type=' + str(CFG.get('file_type', '')),
        '# custom_extension=' + str(CFG.get('custom_extension', '')),
        '# recursive=' + str(CFG.get('recursive', '')),
        '# loaded_settings_file=' + str(CFG.get('loaded_settings_file', '')),
    ])
    if result is not None:
        lines.extend([
            '',
            '# Most important summary from this run',
            '# source=' + str(result.get('source', '')),
            '# series=' + str(result.get('series', '')),
            '# channel=' + str(result.get('channel', '')),
            '# xy_candidates=' + str(result.get('xy_candidates', 0)),
            '# unique_3d_candidates=' + str(result.get('unique_3d_candidates', 0)),
            '# valid_fitted_before_neighbour=' + str(result.get('valid_fitted', 0)),
            '# accepted=' + str(result.get('accepted', 0)),
            '# excluded=' + str(result.get('excluded', 0)),
            '# threshold=' + str(result.get('threshold', '')),
            '# status=' + str(result.get('status', '')),
        ])
    write_text_file(path, lines)

def save_run_log(path, result):
    reasons = result.get('reason_counts', {})
    unique_count = result.get('unique_3d_candidates', 0)
    accepted = result.get('accepted', 0)
    accepted_percent = 0.0
    if unique_count > 0:
        accepted_percent = 100.0 * accepted / float(unique_count)
    lines = [
        '3D Bead PSF Analysis - run log',
        'Date: ' + datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
        '',
        'INPUT',
        'Source: ' + str(result.get('source', '')),
        'Series: ' + str(result.get('series', '')),
        'Channel: ' + str(result.get('channel', '')),
        'Dimensions XYZ: %s x %s x %s' % (
            result.get('width', ''), result.get('height', ''), result.get('depth', '')
        ),
        'Voxel size XYZ: %.6f x %.6f x %.6f %s' % (
            result.get('pixel_width', 0.0), result.get('pixel_height', 0.0),
            result.get('pixel_depth', 0.0), result.get('unit', '')
        ),
        '',
        'DETECTION',
        'Threshold std region: central 90% width x 90% height',
        'std(F1): %.8g' % result.get('std_f1', 0.0),
        'Threshold multiplier: %s' % CFG.get('threshold_multiplier', ''),
        'Calculated XY threshold: %.8g' % result.get('threshold', 0.0),
        'XY candidates: %d' % result.get('xy_candidates', 0),
        'Unique 3D candidates: %d' % unique_count,
        '',
        'QC SUMMARY',
        'Valid fitted before neighbour QC: %d' % result.get('valid_fitted', 0),
        'Accepted: %d' % accepted,
        'Excluded: %d' % result.get('excluded', 0),
        'Accepted / unique 3D candidates: %.2f %%' % accepted_percent,
        'Edge: %d' % reasons.get('edge', 0),
        'Close neighbour: %d' % reasons.get('close_neighbour', 0),
        'Saturated: %d' % reasons.get('saturated', 0),
        'Invalid Gaussian: %d' % reasons.get('invalid_gaussian', 0),
        'R2: %d' % reasons.get('R2', 0),
        '',
        'PARAMETERS',
    ]
    for key in RELOADABLE_SETTINGS:
        if key in CFG:
            lines.append('%s = %s' % (key, setting_to_text(CFG[key])))
    lines.extend([
        '',
        'OUTPUTS',
        'Measurements: ' + str(result.get('results_path', '')),
        'Exclusions: ' + str(result.get('exclusions_path', '')),
        'MAX projection: ' + str(result.get('projection_path', '')),
        'Fit QC: ' + str(result.get('qc_path', '')),
        'Settings: ' + str(result.get('settings_path', '')),
        'Status: ' + str(result.get('status', '')),
    ])
    write_text_file(path, lines)

# =============================================================================
# BATCH FILE SELECTION
# =============================================================================
# Batch mode always includes matching files directly in the selected folder.
# CFG['recursive'] only decides whether nested folders are searched as well.

def get_extensions():
    choice = CFG['file_type']
    if choice != 'Custom extension':
        return FILE_EXTENSIONS[choice]
    extension = CFG['custom_extension'].strip().lower()
    if len(extension) == 0:
        return []
    if not extension.startswith('.'):
        extension = '.' + extension
    return [extension]

def file_matches(filename, extensions):
    filename = filename.lower()
    for extension in extensions:
        if filename.endswith(extension.lower()):
            return True
    return False

def find_batch_files(folder):
    # Unchecked: selected folder only. Checked: selected folder + subfolders.
    extensions = get_extensions()
    files_found = []
    if CFG['recursive']:
        for root, dirs, files in os.walk(folder):
            dirs[:] = [directory for directory in dirs if directory.lower() != 'results']
            for filename in files:
                if file_matches(filename, extensions):
                    files_found.append(os.path.join(root, filename))
    else:
        for filename in os.listdir(folder):
            path = os.path.join(folder, filename)
            if os.path.isfile(path) and file_matches(filename, extensions):
                files_found.append(path)
    files_found.sort()
    return files_found

# =============================================================================
# B-SPLINE WAVELET
# =============================================================================
# Cubic B-spline kernel [1, 4, 6, 4, 1] / 16. 'step' inserts the holes needed
# for the undecimated wavelet scales used for XY and Z detection.

def bspline_kernel(step):
    kernel = [0.0] * (4 * step + 1)
    kernel[0] = 1.0 / 16.0
    kernel[step] = 4.0 / 16.0
    kernel[2 * step] = 6.0 / 16.0
    kernel[3 * step] = 4.0 / 16.0
    kernel[4 * step] = 1.0 / 16.0
    return array(kernel, 'f')

def smooth_2d(ip, step):
    out = ip.duplicate()
    kernel = bspline_kernel(step)
    n = len(kernel)
    conv = Convolver()
    conv.setNormalize(False)
    conv.convolve(out, kernel, n, 1)
    conv.convolve(out, kernel, 1, n)
    return out

def smooth_1d(values, step):
    n = len(values)
    out = [0.0] * n
    for i in range(n):
        im2 = max(0, i - 2 * step)
        im1 = max(0, i - step)
        ip1 = min(n - 1, i + step)
        ip2 = min(n - 1, i + 2 * step)
        out[i] = (values[im2] + 4.0 * values[im1] + 6.0 * values[i] + 4.0 * values[ip1] + values[ip2]) / 16.0
    return out

# =============================================================================
# Z LOCALIZATION AND 3D PEAK REFINEMENT
# =============================================================================

def find_initial_z(z_slices, x, y, depth):
    radius = CFG['z_patch_radius']
    profile = []
    for z in range(depth):
        ip = z_slices[z]
        total = 0.0
        n_pixels = 0
        for dy in range(-radius, radius + 1):
            for dx in range(-radius, radius + 1):
                total += ip.getf(x + dx, y + dy)
                n_pixels += 1
        profile.append(total / float(n_pixels))
    v1 = smooth_1d(profile, 1)
    v2 = smooth_1d(v1, 2)
    wave = [v1[z] - v2[z] for z in range(depth)]
    best_z = None
    best_value = None
    for z in range(1, depth - 1):
        value = wave[z]
        if value >= wave[z - 1] and value >= wave[z + 1]:
            if best_z is None or value > best_value:
                best_z = z
                best_value = value
    if best_z is None:
        if depth <= 2:
            return (None, None)
        best_z = max(range(1, depth - 1), key=lambda zz: wave[zz])
        best_value = wave[best_z]
    return (best_z, best_value)

def refine_peak(z_slices, x0, y0, z0, width, height, depth):
    radius_xy = CFG['refine_radius_xy']
    radius_z = CFG['refine_radius_z']
    xmin = max(0, x0 - radius_xy)
    xmax = min(width - 1, x0 + radius_xy)
    ymin = max(0, y0 - radius_xy)
    ymax = min(height - 1, y0 + radius_xy)
    zmin = max(0, z0 - radius_z)
    zmax = min(depth - 1, z0 + radius_z)
    best_x = x0
    best_y = y0
    best_z = z0
    best_value = -1e+300
    for z in range(zmin, zmax + 1):
        ip = z_slices[z]
        for y in range(ymin, ymax + 1):
            for x in range(xmin, xmax + 1):
                value = ip.getf(x, y)
                if value > best_value:
                    best_value = value
                    best_x = x
                    best_y = y
                    best_z = z
    return (best_x, best_y, best_z, best_value)

# =============================================================================
# X / Y / Z PROFILE EXTRACTION
# =============================================================================
# Each profile varies along one axis and averages only perpendicular to it.
# The GUI uses total averaging thickness; it is converted to the existing
# internal radius before profile extraction (3 -> radius 1, 5 -> radius 2).

def x_profile(z_slices, x, y, z, width, height, depth):
    radius = CFG['profile_radius_xy']
    avg_xy = CFG['profile_avg_radius_xy']
    avg_z = CFG['profile_avg_radius_z']
    xmin = max(0, x - radius)
    xmax = min(width - 1, x + radius)
    ymin = max(0, y - avg_xy)
    ymax = min(height - 1, y + avg_xy)
    zmin = max(0, z - avg_z)
    zmax = min(depth - 1, z + avg_z)
    values = []
    for xx in range(xmin, xmax + 1):
        total = 0.0
        n = 0
        for zz in range(zmin, zmax + 1):
            ip = z_slices[zz]
            for yy in range(ymin, ymax + 1):
                total += ip.getf(xx, yy)
                n += 1
        values.append(total / float(n))
    return (values, xmin)

def y_profile(z_slices, x, y, z, width, height, depth):
    radius = CFG['profile_radius_xy']
    avg_xy = CFG['profile_avg_radius_xy']
    avg_z = CFG['profile_avg_radius_z']
    ymin = max(0, y - radius)
    ymax = min(height - 1, y + radius)
    xmin = max(0, x - avg_xy)
    xmax = min(width - 1, x + avg_xy)
    zmin = max(0, z - avg_z)
    zmax = min(depth - 1, z + avg_z)
    values = []
    for yy in range(ymin, ymax + 1):
        total = 0.0
        n = 0
        for zz in range(zmin, zmax + 1):
            ip = z_slices[zz]
            for xx in range(xmin, xmax + 1):
                total += ip.getf(xx, yy)
                n += 1
        values.append(total / float(n))
    return (values, ymin)

def z_profile(z_slices, x, y, z, width, height, depth):
    radius = CFG['profile_radius_z']
    avg_xy = CFG['profile_avg_radius_xy']
    zmin = max(0, z - radius)
    zmax = min(depth - 1, z + radius)
    xmin = max(0, x - avg_xy)
    xmax = min(width - 1, x + avg_xy)
    ymin = max(0, y - avg_xy)
    ymax = min(height - 1, y + avg_xy)
    values = []
    for zz in range(zmin, zmax + 1):
        ip = z_slices[zz]
        total = 0.0
        n = 0
        for yy in range(ymin, ymax + 1):
            for xx in range(xmin, xmax + 1):
                total += ip.getf(xx, yy)
                n += 1
        values.append(total / float(n))
    return (values, zmin)

# =============================================================================
# INTEGRATED INTENSITY
# =============================================================================
# Background is the third-darkest voxel in the clipped 3D ROI.

def measure_bead_intensity(z_slices, x, y, z, width, height, depth):
    radius_xy = CFG['intensity_radius_xy']
    radius_z = CFG['intensity_radius_z']
    xmin = max(0, x - radius_xy)
    xmax = min(width - 1, x + radius_xy)
    ymin = max(0, y - radius_xy)
    ymax = min(height - 1, y + radius_xy)
    zmin = max(0, z - radius_z)
    zmax = min(depth - 1, z + radius_z)
    values = []
    for zz in range(zmin, zmax + 1):
        ip = z_slices[zz]
        for yy in range(ymin, ymax + 1):
            for xx in range(xmin, xmax + 1):
                values.append(float(ip.getf(xx, yy)))
    n_voxels = len(values)
    if n_voxels == 0:
        return (float('nan'), float('nan'), float('nan'), 0, float('nan'))
    roi_max = max(values)
    values.sort()
    if n_voxels >= 3:
        background = values[2]
    else:
        background = values[0]
    raw_sum = sum(values)
    corrected_sum = raw_sum - background * n_voxels
    return (background, raw_sum, corrected_sum, n_voxels, roi_max)

# =============================================================================
# GAUSSIAN FITTING
# =============================================================================
# Negative baselines are allowed. The fitted peak must still be positive and
# above baseline, and sigma must be positive.

def fit_gaussian_positive(values, spacing):
    nan = float('nan')
    if len(values) < 5:
        return (nan, nan, nan, nan, None, 'too_few_points')
    x_values = [i * spacing for i in range(len(values))]
    try:
        fitter = CurveFitter(array(x_values, 'd'), array([float(v) for v in values], 'd'))
        fitter.doFit(CurveFitter.GAUSSIAN)
        params = fitter.getParams()
        baseline = float(params[0])
        peak = float(params[1])
        center = float(params[2])
        sigma = float(params[3])
        if not valid_number(baseline):
            return (nan, nan, nan, nan, None, 'invalid_baseline')
        if not valid_number(peak):
            return (nan, nan, nan, nan, None, 'invalid_peak')
        if not valid_number(center):
            return (nan, nan, nan, nan, None, 'invalid_center')
        if not valid_number(sigma):
            return (nan, nan, nan, nan, None, 'invalid_sigma')
        if peak <= 0:
            return (nan, nan, nan, nan, None, 'nonpositive_peak')
        if peak <= baseline:
            return (nan, nan, nan, nan, None, 'inverted_gaussian')
        if sigma <= 0:
            return (nan, nan, nan, nan, None, 'nonpositive_sigma')
        r2 = fitter.getRSquared()
        if not valid_number(r2):
            return (nan, nan, nan, nan, None, 'invalid_R2')
        fwhm = FWHM_FACTOR * sigma
        if baseline < 0:
            status = 'OK_negative_baseline'
        else:
            status = 'OK'
        return (fwhm, r2, center, sigma, params, status)
    except Exception as error:
        print('Gaussian fit error: ' + str(error))
        return (nan, nan, nan, nan, None, 'fit_exception')

def gaussian_value(x, params):
    baseline = params[0]
    peak = params[1]
    center = params[2]
    sigma = params[3]
    return baseline + (peak - baseline) * exp(-((x - center) * (x - center)) / (2.0 * sigma * sigma))

# =============================================================================
# QC-PLOT HELPERS
# =============================================================================

def centered_profile(values, spacing, params):
    x_values = [i * spacing for i in range(len(values))]
    center = params[2]
    centered = [value - center for value in x_values]
    return (centered, center)

def gaussian_curve(center, params, x_range):
    x_values = []
    y_values = []
    half_range = x_range / 2.0
    for i in range(300):
        x_relative = -half_range + x_range * i / 299.0
        x_absolute = x_relative + center
        value = gaussian_value(x_absolute, params)
        if value < 0:
            value = 0.0
        x_values.append(x_relative)
        y_values.append(value)
    return (x_values, y_values)

# =============================================================================
# QC PLOT
# =============================================================================
# One plot slice per accepted bead: measured X/Y/Z profiles plus Gaussian fits.

def add_qc_plot(qc_stack, bead_id, profile_x, profile_y, profile_z, spacing_x, spacing_y, spacing_z, unit, fwhm_x, fwhm_y, fwhm_z, r2_x, r2_y, r2_z, params_x, params_y, params_z, qc_x_range):
    x_x, center_x = centered_profile(profile_x, spacing_x, params_x)
    x_y, center_y = centered_profile(profile_y, spacing_y, params_y)
    x_z, center_z = centered_profile(profile_z, spacing_z, params_z)
    fit_x_x, fit_y_x = gaussian_curve(center_x, params_x, qc_x_range)
    fit_x_y, fit_y_y = gaussian_curve(center_y, params_y, qc_x_range)
    fit_x_z, fit_y_z = gaussian_curve(center_z, params_z, qc_x_range)
    scale = CFG['qc_export_scale']
    render_width = int(round(CFG['qc_plot_width'] * scale))
    render_height = int(round(CFG['qc_plot_height'] * scale))
    render_font_size = max(8, int(round(CFG['qc_font_size'] * scale)))
    plot_font = Font('SansSerif', Font.PLAIN, render_font_size)
    plot = Plot('Bead %03d - X/Y/Z Gaussian fits' % bead_id, 'Position relative to fitted center (' + unit + ')', 'Intensity')
    plot.setSize(render_width, render_height)
    plot.setAntialiasedText(True)
    plot.setFont(plot_font)
    try:
        plot.setFont('f', plot_font)
        plot.setXLabelFont(plot_font)
        plot.setYLabelFont(plot_font)
    except:
        pass
    plot.setLineWidth(1.0)
    plot.setColor(Color.red)
    plot.addPoints(array(x_x, 'd'), array([float(v) for v in profile_x], 'd'), Plot.CIRCLE)
    plot.addPoints(array(fit_x_x, 'd'), array(fit_y_x, 'd'), Plot.LINE)
    plot.setColor(Color.green)
    plot.addPoints(array(x_y, 'd'), array([float(v) for v in profile_y], 'd'), Plot.CROSS)
    plot.addPoints(array(fit_x_y, 'd'), array(fit_y_y, 'd'), Plot.LINE)
    plot.setColor(Color.blue)
    plot.addPoints(array(x_z, 'd'), array([float(v) for v in profile_z], 'd'), Plot.BOX)
    plot.addPoints(array(fit_x_z, 'd'), array(fit_y_z, 'd'), Plot.LINE)
    all_y = list(profile_x) + list(profile_y) + list(profile_z) + list(fit_y_x) + list(fit_y_y) + list(fit_y_z)
    max_y = max(all_y)
    if max_y <= 0:
        max_y = 1.0
    y_upper = CFG['qc_y_factor'] * max_y
    half_range = qc_x_range / 2.0
    plot.setLimits(-half_range, half_range, 0.0, y_upper)
    plot.setColor(Color.black)
    plot.setFont(plot_font)
    plot.addLabel(0.03, 0.055, 'X  FWHM %.4f %s   R2 %.4f' % (fwhm_x, unit, r2_x))
    plot.addLabel(0.03, 0.105, 'Y  FWHM %.4f %s   R2 %.4f' % (fwhm_y, unit, r2_y))
    plot.addLabel(0.03, 0.155, 'Z  FWHM %.4f %s   R2 %.4f' % (fwhm_z, unit, r2_z))
    plot.addLabel(0.82, 0.055, 'Bead %03d' % bead_id)
    processor = plot.getProcessor().duplicate()
    qc_stack.addSlice('Bead_%03d' % bead_id, processor)

# =============================================================================
# EDGE AND SATURATION QC
# =============================================================================
# Edge exclusion is intentionally minimal: reject only if the immediate
# 8-neighbour XY region around the refined peak touches the image border.
# There is no physical-distance margin and no Z-edge exclusion.

def get_edge_reason(candidate, width, height):
    x = candidate['peak_x']
    y = candidate['peak_y']
    if x <= 1:
        return 'edge_X_low'
    if x >= width - 2:
        return 'edge_X_high'
    if y <= 1:
        return 'edge_Y_low'
    if y >= height - 2:
        return 'edge_Y_high'
    return None

def get_saturation_value(imp):
    if CFG['saturation_value'] is not None:
        return float(CFG['saturation_value'])
    bit_depth = imp.getBitDepth()
    if bit_depth == 8:
        return 255.0
    if bit_depth == 16:
        return 65535.0
    return None

# =============================================================================
# MAX-PROJECTION EXPORT
# =============================================================================

def make_width_label(bead_id, fwhm_x, fwhm_y, fwhm_z, unit):
    return '#%d  X %.3f  Y %.3f  Z %.3f %s' % (bead_id, fwhm_x, fwhm_y, fwhm_z, unit)

def create_highres_max_export(projection, overlay_items, excluded_overlay_items, output_prefix):
    scale = CFG['max_export_scale']
    source_width = projection.getWidth()
    source_height = projection.getHeight()
    export_width = int(round(source_width * scale))
    export_height = int(round(source_height * scale))
    base = projection.flatten()
    source_ip = base.getProcessor().duplicate()
    source_ip.setInterpolationMethod(ImageProcessor.BICUBIC)
    high_ip = source_ip.resize(export_width, export_height)
    high_imp = ImagePlus(output_prefix + '_beads_MAX_labeled', high_ip)
    base.close()
    try:
        high_cal = projection.getCalibration().copy()
        high_cal.pixelWidth = high_cal.pixelWidth / scale
        high_cal.pixelHeight = high_cal.pixelHeight / scale
        high_imp.setCalibration(high_cal)
    except:
        pass
    overlay = Overlay()
    marker_radius = CFG['marker_radius'] * scale
    font_size = max(8, int(round(CFG['max_label_font_size'] * scale)))
    label_font = Font('SansSerif', Font.PLAIN, font_size)
    stroke_width = max(1.0, CFG['roi_line_width'] * scale)
    for item in excluded_overlay_items:
        x = item['x'] * scale
        y = item['y'] * scale
        circle = OvalRoi(x - marker_radius, y - marker_radius, 2.0 * marker_radius, 2.0 * marker_radius)
        try:
            circle.setStrokeWidth(stroke_width)
        except:
            pass
        try:
            circle.setStrokeColor(Color.red)
        except:
            pass
        overlay.add(circle)
    for item in overlay_items:
        x = item['x'] * scale
        y = item['y'] * scale
        circle = OvalRoi(x - marker_radius, y - marker_radius, 2.0 * marker_radius, 2.0 * marker_radius)
        try:
            circle.setStrokeWidth(stroke_width)
        except:
            pass
        overlay.add(circle)
        text_roi = TextRoi(x + marker_radius + 2.0 * scale, y - marker_radius, item['label'], label_font)
        try:
            text_roi.setAntialiased(True)
        except:
            pass
        overlay.add(text_roi)
    high_imp.setOverlay(overlay)
    flattened = high_imp.flatten()
    flattened.setTitle(output_prefix + '_beads_MAX_labeled')
    high_imp.close()
    return flattened

# =============================================================================
# PROCESSING SUMMARY
# =============================================================================

def add_summary_row(table, source, series, channel, result):
    reasons = result.get('reason_counts', {})
    table.incrementCounter()
    table.addValue('Source', source)
    table.addValue('Series', series)
    table.addValue('Channel', channel)
    table.addValue('XY_candidates', result.get('xy_candidates', 0))
    table.addValue('Unique_3D_candidates', result.get('unique_3d_candidates', 0))
    table.addValue('Valid_fitted', result.get('valid_fitted', 0))
    table.addValue('Accepted', result.get('accepted', 0))
    table.addValue('Excluded', result.get('excluded', 0))
    table.addValue('Edge', reasons.get('edge', 0))
    table.addValue('Close_neighbour', reasons.get('close_neighbour', 0))
    table.addValue('Saturated', reasons.get('saturated', 0))
    table.addValue('Invalid_gaussian', reasons.get('invalid_gaussian', 0))
    table.addValue('R2', reasons.get('R2', 0))
    if 'threshold' in result:
        table.addValue('XY_threshold', result['threshold'])
    table.addValue('Status', result.get('status', ''))

# =============================================================================
# PROCESS ONE XYZ VOLUME
# =============================================================================

def process_volume(volume, output_directory, output_prefix, source_name, series_number, channel_number):
    width = volume.getWidth()
    height = volume.getHeight()
    depth = volume.getNSlices()
    if depth < 3:
        return {'accepted': 0, 'excluded': 0, 'status': 'fewer_than_3_Z_slices'}
    cal = volume.getCalibration()
    pixel_width = cal.pixelWidth
    pixel_height = cal.pixelHeight
    pixel_depth = cal.pixelDepth
    if pixel_width <= 0:
        pixel_width = 1.0
    if pixel_height <= 0:
        pixel_height = 1.0
    if pixel_depth <= 0:
        pixel_depth = 1.0
    unit = cal.getUnit()
    if unit is None or len(unit) == 0:
        unit = 'pixel'
    unit_key = safe_unit(unit)
    unit_per_um = um_to_current_unit(unit)
    qc_x_range = QC_X_RANGE_UM * unit_per_um
    minimum_bead_distance = CFG['min_bead_distance_um'] * unit_per_um
    saturation_value = get_saturation_value(volume)
    if not os.path.exists(output_directory):
        os.makedirs(output_directory)
    results_path = os.path.join(output_directory, output_prefix + '_bead_measurements.csv')
    exclusions_path = os.path.join(output_directory, output_prefix + '_bead_exclusions.csv')
    projection_path = os.path.join(output_directory, output_prefix + '_beads_MAX_labeled.tif')
    qc_path = os.path.join(output_directory, output_prefix + '_fit_QC.tif')
    settings_path = os.path.join(output_directory, output_prefix + '_settings.txt')
    log_path = os.path.join(output_directory, output_prefix + '_run.log')
    print('')
    print('Processing: ' + output_prefix)
    print('Size: %d x %d x %d' % (width, height, depth))
    print('Voxel size: %.6f x %.6f x %.6f %s' % (pixel_width, pixel_height, pixel_depth, unit))
    # -------------------------------------------------------------------------
    # 1) XY MAX projection and B-spline candidate detection
    # -------------------------------------------------------------------------
    projector = ZProjector(volume)
    projector.setMethod(ZProjector.MAX_METHOD)
    projector.doProjection()
    projection = projector.getProjection()
    xy_image = projection.getProcessor().convertToFloatProcessor()
    v1 = smooth_2d(xy_image, 1)
    v2 = smooth_2d(v1, 2)
    f1 = xy_image.duplicate()
    f1.copyBits(v1, 0, 0, Blitter.SUBTRACT)
    wave = v1.duplicate()
    wave.copyBits(v2, 0, 0, Blitter.SUBTRACT)
    # Estimate detection noise from the central 90% only. This prevents
    # artificial black borders from inflating std(F1). Filtering and
    # candidate detection below still use the complete image.
    margin_x = int(round(width * 0.05))
    margin_y = int(round(height * 0.05))
    f1.setRoi(margin_x, margin_y, width - 2 * margin_x, height - 2 * margin_y)
    std_f1 = f1.getStatistics().stdDev
    f1.resetRoi()
    threshold = CFG['threshold_multiplier'] * std_f1
    pixels = wave.getPixels()
    xy_candidates = []
    for y in range(1, height - 1):
        row = y * width
        for x in range(1, width - 1):
            idx = row + x
            value = pixels[idx]
            if value < threshold:
                continue
            neighbours = (pixels[idx - width - 1], pixels[idx - width], pixels[idx - width + 1], pixels[idx - 1], pixels[idx + 1], pixels[idx + width - 1], pixels[idx + width], pixels[idx + width + 1])
            if value >= max(neighbours):
                xy_candidates.append((x, y, value))
    print('XY candidates: %d' % len(xy_candidates))
    stack = volume.getStack()
    z_slices = [stack.getProcessor(z + 1) for z in range(depth)]
    # -------------------------------------------------------------------------
    # 2) Estimate Z for every XY candidate, then refine XYZ to the brightest
    #    voxel in the configured local 3D search window.
    # -------------------------------------------------------------------------
    localized = []
    patch_radius = CFG['z_patch_radius']
    for candidate_data in xy_candidates:
        x = candidate_data[0]
        y = candidate_data[1]
        xy_wave_value = candidate_data[2]
        if x < patch_radius or x >= width - patch_radius or y < patch_radius or (y >= height - patch_radius):
            continue
        initial_z, z_wave_value = find_initial_z(z_slices, x, y, depth)
        peak_x, peak_y, peak_z, peak_intensity = refine_peak(z_slices, x, y, initial_z, width, height, depth)
        localized.append({'detect_x': x, 'detect_y': y, 'initial_z': initial_z, 'xy_wave': xy_wave_value, 'z_wave': z_wave_value, 'peak_x': peak_x, 'peak_y': peak_y, 'peak_z': peak_z, 'peak_intensity': peak_intensity})
    # -------------------------------------------------------------------------
    # 3) Merge detections that converge to the exact same refined XYZ voxel.
    #    Keep the stronger XY wavelet response.
    # -------------------------------------------------------------------------
    candidates = []
    peak_lookup = {}
    for candidate in localized:
        key = (candidate['peak_x'], candidate['peak_y'], candidate['peak_z'])
        if key not in peak_lookup:
            peak_lookup[key] = len(candidates)
            candidates.append(candidate)
        else:
            old_index = peak_lookup[key]
            if candidate['xy_wave'] > candidates[old_index]['xy_wave']:
                candidates[old_index] = candidate
    print('Unique 3D candidates: %d' % len(candidates))
    results = ResultsTable()
    exclusions = ResultsTable()
    max_overlay_items = []
    qc_width = int(round(CFG['qc_plot_width'] * CFG['qc_export_scale']))
    qc_height = int(round(CFG['qc_plot_height'] * CFG['qc_export_scale']))
    qc_stack = ImageStack(qc_width, qc_height)
    accepted_count = 0
    excluded_count = 0
    reason_counts = {}
    # -------------------------------------------------------------------------
    # 4) First QC pass: edge -> saturation -> Gaussian validity -> R2.
    #    Neighbour filtering is deliberately postponed until fitting is valid.
    # -------------------------------------------------------------------------
    valid_fitted = []
    for candidate_index in range(len(candidates)):
        candidate = candidates[candidate_index]
        peak_x = candidate['peak_x']
        peak_y = candidate['peak_y']
        peak_z = candidate['peak_z']
        IJ.showProgress(candidate_index + 1, len(candidates))
        edge_reason = get_edge_reason(candidate, width, height)
        if edge_reason is not None:
            excluded_count += 1
            count_reason(reason_counts, 'edge')
            count_reason(reason_counts, edge_reason)
            exclusions.incrementCounter()
            exclusions.addValue('Candidate', candidate_index + 1)
            exclusions.addValue('Reason', edge_reason)
            exclusions.addValue('Peak_X_px', peak_x)
            exclusions.addValue('Peak_Y_px', peak_y)
            exclusions.addValue('Peak_Z_slice', peak_z + 1)
            continue
        background, raw_sum, corrected_sum, n_voxels, roi_max = measure_bead_intensity(z_slices, peak_x, peak_y, peak_z, width, height, depth)
        if saturation_value is not None and roi_max >= saturation_value:
            excluded_count += 1
            count_reason(reason_counts, 'saturated')
            exclusions.incrementCounter()
            exclusions.addValue('Candidate', candidate_index + 1)
            exclusions.addValue('Reason', 'saturated')
            exclusions.addValue('ROI_max', roi_max)
            continue
        profile_x, x_start = x_profile(z_slices, peak_x, peak_y, peak_z, width, height, depth)
        profile_y, y_start = y_profile(z_slices, peak_x, peak_y, peak_z, width, height, depth)
        profile_z, z_start = z_profile(z_slices, peak_x, peak_y, peak_z, width, height, depth)
        fwhm_x, r2_x, center_x, sigma_x, params_x, reason_x = fit_gaussian_positive(profile_x, pixel_width)
        fwhm_y, r2_y, center_y, sigma_y, params_y, reason_y = fit_gaussian_positive(profile_y, pixel_height)
        fwhm_z, r2_z, center_z, sigma_z, params_z, reason_z = fit_gaussian_positive(profile_z, pixel_depth)
        if params_x is None or params_y is None or params_z is None:
            excluded_count += 1
            count_reason(reason_counts, 'invalid_gaussian')
            exclusions.incrementCounter()
            exclusions.addValue('Candidate', candidate_index + 1)
            exclusions.addValue('Reason', 'invalid_gaussian')
            exclusions.addValue('X_fit', reason_x)
            exclusions.addValue('Y_fit', reason_y)
            exclusions.addValue('Z_fit', reason_z)
            continue
        if r2_x < CFG['min_r2'] or r2_y < CFG['min_r2'] or r2_z < CFG['min_r2']:
            excluded_count += 1
            count_reason(reason_counts, 'R2')
            exclusions.incrementCounter()
            exclusions.addValue('Candidate', candidate_index + 1)
            exclusions.addValue('Reason', 'R2')
            exclusions.addValue('R2_X', r2_x)
            exclusions.addValue('R2_Y', r2_y)
            exclusions.addValue('R2_Z', r2_z)
            continue
        valid_fitted.append({'candidate_index': candidate_index, 'candidate': candidate, 'background': background, 'raw_sum': raw_sum, 'corrected_sum': corrected_sum, 'n_voxels': n_voxels, 'roi_max': roi_max, 'profile_x': profile_x, 'profile_y': profile_y, 'profile_z': profile_z, 'x_start': x_start, 'y_start': y_start, 'z_start': z_start, 'fwhm_x': fwhm_x, 'fwhm_y': fwhm_y, 'fwhm_z': fwhm_z, 'r2_x': r2_x, 'r2_y': r2_y, 'r2_z': r2_z, 'center_x': center_x, 'center_y': center_y, 'center_z': center_z, 'params_x': params_x, 'params_y': params_y, 'params_z': params_z, 'min_r2': min(r2_x, r2_y, r2_z)})

    def fitted_distance(item_a, item_b):
        candidate_a = item_a['candidate']
        candidate_b = item_b['candidate']
        dx = (candidate_a['peak_x'] - candidate_b['peak_x']) * pixel_width
        dy = (candidate_a['peak_y'] - candidate_b['peak_y']) * pixel_height
        dz = (candidate_a['peak_z'] - candidate_b['peak_z']) * pixel_depth
        return sqrt(dx * dx + dy * dy + dz * dz)
    # -------------------------------------------------------------------------
    # 5) Post-fit neighbour de-duplication.
    #    Best minimum X/Y/Z R2 wins; XY wavelet response breaks ties.
    # -------------------------------------------------------------------------
    ordered_valid = sorted(valid_fitted, key=lambda item: (item['min_r2'], item['candidate']['xy_wave']), reverse=True)
    kept = []
    for item in ordered_valid:
        nearest_kept = None
        nearest_kept_distance = None
        for kept_item in kept:
            distance = fitted_distance(item, kept_item)
            if nearest_kept_distance is None or distance < nearest_kept_distance:
                nearest_kept_distance = distance
                nearest_kept = kept_item
        if nearest_kept_distance is not None and nearest_kept_distance < minimum_bead_distance:
            excluded_count += 1
            count_reason(reason_counts, 'close_neighbour')
            exclusions.incrementCounter()
            exclusions.addValue('Candidate', item['candidate_index'] + 1)
            exclusions.addValue('Reason', 'close_neighbour')
            exclusions.addValue('Nearest_distance_' + unit_key, nearest_kept_distance)
            exclusions.addValue('Kept_candidate', nearest_kept['candidate_index'] + 1)
            exclusions.addValue('Min_R2', item['min_r2'])
            exclusions.addValue('Kept_Min_R2', nearest_kept['min_r2'])
            continue
        kept.append(item)
    kept.sort(key=lambda item: item['candidate_index'])
    accepted_count = len(kept)
    kept_candidate_indices = set([item['candidate_index'] for item in kept])
    # -------------------------------------------------------------------------
    # 6) Collect every initially localized candidate that did not survive QC.
    #    These are drawn as red, unlabeled circles in the same MAX TIFF.
    # -------------------------------------------------------------------------
    excluded_overlay_items = []
    for candidate_index in range(len(candidates)):
        if candidate_index in kept_candidate_indices:
            continue
        candidate = candidates[candidate_index]
        excluded_overlay_items.append({'x': candidate['peak_x'] + 0.5, 'y': candidate['peak_y'] + 0.5})
    # -------------------------------------------------------------------------
    # 7) Write accepted measurements, fit-QC plots and labeled MAX markers.
    # -------------------------------------------------------------------------
    for accepted_index in range(len(kept)):
        item = kept[accepted_index]
        candidate = item['candidate']
        peak_x = candidate['peak_x']
        peak_y = candidate['peak_y']
        peak_z = candidate['peak_z']
        background = item['background']
        raw_sum = item['raw_sum']
        corrected_sum = item['corrected_sum']
        n_voxels = item['n_voxels']
        roi_max = item['roi_max']
        profile_x = item['profile_x']
        profile_y = item['profile_y']
        profile_z = item['profile_z']
        x_start = item['x_start']
        y_start = item['y_start']
        z_start = item['z_start']
        fwhm_x = item['fwhm_x']
        fwhm_y = item['fwhm_y']
        fwhm_z = item['fwhm_z']
        r2_x = item['r2_x']
        r2_y = item['r2_y']
        r2_z = item['r2_z']
        center_x = item['center_x']
        center_y = item['center_y']
        center_z = item['center_z']
        params_x = item['params_x']
        params_y = item['params_y']
        params_z = item['params_z']
        bead_id = accepted_index + 1
        fit_x_index = x_start + center_x / pixel_width
        fit_y_index = y_start + center_y / pixel_height
        fit_z_index = z_start + center_z / pixel_depth
        nearest_distance = None
        for other_index in range(len(kept)):
            if other_index == accepted_index:
                continue
            distance = fitted_distance(item, kept[other_index])
            if nearest_distance is None or distance < nearest_distance:
                nearest_distance = distance
        results.incrementCounter()
        results.addValue('ID', bead_id)
        results.addValue('Source', source_name)
        results.addValue('Series', series_number)
        results.addValue('Channel', channel_number)
        results.addValue('Peak_X_' + unit_key, cal.getX(peak_x + 0.5))
        results.addValue('Peak_Y_' + unit_key, cal.getY(peak_y + 0.5))
        results.addValue('Peak_Z_' + unit_key, cal.getZ(peak_z + 0.5))
        results.addValue('FitCenter_X_' + unit_key, cal.getX(fit_x_index))
        results.addValue('FitCenter_Y_' + unit_key, cal.getY(fit_y_index))
        results.addValue('FitCenter_Z_' + unit_key, cal.getZ(fit_z_index))
        results.addValue('FWHM_X_' + unit_key, fwhm_x)
        results.addValue('FWHM_Y_' + unit_key, fwhm_y)
        results.addValue('FWHM_Z_' + unit_key, fwhm_z)
        results.addValue('R2_X', r2_x)
        results.addValue('R2_Y', r2_y)
        results.addValue('R2_Z', r2_z)
        results.addValue('Baseline_X', params_x[0])
        results.addValue('Baseline_Y', params_y[0])
        results.addValue('Baseline_Z', params_z[0])
        results.addValue('Peak_intensity', candidate['peak_intensity'])
        results.addValue('Background_3rd_darkest', background)
        results.addValue('ROI_max', roi_max)
        results.addValue('ROI_voxels', n_voxels)
        results.addValue('Bead_sum_raw', raw_sum)
        results.addValue('Bead_sum_bg_corrected', corrected_sum)
        if nearest_distance is not None:
            results.addValue('Nearest_bead_' + unit_key, nearest_distance)
        results.addValue('XY_Wave.F', candidate['xy_wave'])
        results.addValue('Z_Wave.F', candidate['z_wave'])
        results.addValue('XY_threshold', threshold)
        add_qc_plot(qc_stack, bead_id, profile_x, profile_y, profile_z, pixel_width, pixel_height, pixel_depth, unit, fwhm_x, fwhm_y, fwhm_z, r2_x, r2_y, r2_z, params_x, params_y, params_z, qc_x_range)
        label = make_width_label(bead_id, fwhm_x, fwhm_y, fwhm_z, unit)
        max_overlay_items.append({'x': peak_x + 0.5, 'y': peak_y + 0.5, 'label': label})
    if accepted_count > 0:
        results.saveAs(results_path)
        if CFG['show_tables']:
            results.show(output_prefix + ' measurements')
    if exclusions.getCounter() > 0:
        exclusions.saveAs(exclusions_path)
        if CFG['show_tables']:
            exclusions.show(output_prefix + ' exclusions')
    labeled_projection = create_highres_max_export(projection, max_overlay_items, excluded_overlay_items, output_prefix)
    IJ.saveAsTiff(labeled_projection, projection_path)
    if CFG['show_projection']:
        labeled_projection.show()
    else:
        labeled_projection.close()
    if qc_stack.getSize() > 0:
        qc_imp = ImagePlus(output_prefix + ' - Gaussian fit QC', qc_stack)
        saver = FileSaver(qc_imp)
        if qc_stack.getSize() > 1:
            saver.saveAsTiffStack(qc_path)
        else:
            saver.saveAsTiff(qc_path)
        if CFG['show_qc']:
            qc_imp.show()
        else:
            qc_imp.close()
    projection.close()
    print('')
    print('Accepted: %d' % accepted_count)
    print('Excluded: %d' % excluded_count)
    print('Exclusion reasons:')
    for reason in ('edge', 'close_neighbour', 'saturated', 'invalid_gaussian', 'R2'):
        print('  %s: %d' % (reason, reason_counts.get(reason, 0)))
    if reason_counts.get('edge', 0) > 0:
        print('  Edge breakdown:')
        for reason in ('edge_X_low', 'edge_X_high', 'edge_Y_low', 'edge_Y_high'):
            print('    %s: %d' % (reason, reason_counts.get(reason, 0)))

    # Persist all information needed to reproduce and audit this analysis.
    result = {
        'source': source_name,
        'series': series_number,
        'channel': channel_number,
        'width': width,
        'height': height,
        'depth': depth,
        'pixel_width': pixel_width,
        'pixel_height': pixel_height,
        'pixel_depth': pixel_depth,
        'unit': unit,
        'std_f1': std_f1,
        'threshold': threshold,
        'xy_candidates': len(xy_candidates),
        'unique_3d_candidates': len(candidates),
        'valid_fitted': len(valid_fitted),
        'accepted': accepted_count,
        'excluded': excluded_count,
        'reason_counts': reason_counts,
        'results_path': results_path,
        'exclusions_path': exclusions_path,
        'projection_path': projection_path,
        'qc_path': qc_path,
        'settings_path': settings_path,
        'log_path': log_path,
        'status': 'OK',
    }
    save_settings_file(settings_path, result)
    save_run_log(log_path, result)
    print('Settings: ' + settings_path)
    print('Run log: ' + log_path)
    return result

# =============================================================================
# SERIES / CHANNEL HANDLING
# =============================================================================

def extract_xyz(imp, channel, frame):
    depth = imp.getNSlices()
    return Duplicator().run(imp, channel, channel, 1, depth, frame, frame)

def process_series(imp, source_name, source_directory, base_name, series_number, total_series, batch_mode, summary):
    n_channels = imp.getNChannels()
    if batch_mode:
        frame = 1
    else:
        frame = imp.getT()
    frame = max(1, min(frame, imp.getNFrames()))
    result_directory = os.path.join(source_directory, 'results')
    if not os.path.exists(result_directory):
        os.makedirs(result_directory)
    if CFG['split_channels'] and n_channels > 1:
        split_images = ChannelSplitter.split(imp)
        if batch_mode:
    		imp.flush()
        for channel_index in range(len(split_images)):
            channel_number = channel_index + 1
            channel_imp = split_images[channel_index]
            current_frame = min(frame, channel_imp.getNFrames())
            volume = extract_xyz(channel_imp, 1, current_frame)
            prefix = base_name
            if total_series > 1:
                prefix += '_S%02d' % series_number
            prefix += '_C%02d' % channel_number
            try:
                result = process_volume(volume, result_directory, prefix, source_name, series_number, channel_number)
                add_summary_row(summary, source_name, series_number, channel_number, result)
            except Exception as error:
                IJ.log('ERROR processing ' + prefix + ': ' + str(error))
                add_summary_row(summary, source_name, series_number, channel_number, {'accepted': 0, 'excluded': 0, 'status': 'ERROR: ' + str(error)})
            volume.close()
            channel_imp.close()
    else:
        if batch_mode:
            channel_number = 1
        else:
            channel_number = imp.getC()
        channel_number = max(1, min(channel_number, n_channels))
        volume = extract_xyz(imp, channel_number, frame)
        prefix = base_name
        if total_series > 1:
            prefix += '_S%02d' % series_number
        if n_channels > 1:
            prefix += '_C%02d' % channel_number
        try:
            result = process_volume(volume, result_directory, prefix, source_name, series_number, channel_number)
            add_summary_row(summary, source_name, series_number, channel_number, result)
        except Exception as error:
            IJ.log('ERROR processing ' + prefix + ': ' + str(error))
            add_summary_row(summary, source_name, series_number, channel_number, {'accepted': 0, 'excluded': 0, 'status': 'ERROR: ' + str(error)})
        volume.close()

# =============================================================================
# INPUT MODES
# =============================================================================

def run_current_image():
    imp = WindowManager.getCurrentImage()
    if imp is None:
        IJ.error('3D Bead PSF', 'No image is open.')
        return
    file_info = imp.getOriginalFileInfo()
    source_directory = None
    source_name = imp.getTitle()
    if file_info is not None:
        if file_info.directory is not None:
            source_directory = file_info.directory
        if file_info.fileName is not None:
            source_name = file_info.fileName
    if source_directory is None:
        chooser = DirectoryChooser('Select folder for results')
        source_directory = chooser.getDirectory()
    if source_directory is None:
        return
    base_name = clean_filename(source_name)
    summary = ResultsTable()
    process_series(imp, source_name, source_directory, base_name, 1, 1, False, summary)
    if CFG['show_tables']:
        summary.show('Processing summary')

def run_batch():
    folder = CFG['batch_folder']
    if folder is None or len(folder.strip()) == 0:
        IJ.error('3D Bead PSF', 'Please select a batch folder.')
        return
    if not os.path.isdir(folder):
        IJ.error('3D Bead PSF', 'Batch folder does not exist.')
        return
    files = find_batch_files(folder)
    if len(files) == 0:
        IJ.error('3D Bead PSF', 'No matching files found.')
        return
    print('')
    print('Batch files found: %d' % len(files))
    summary = ResultsTable()
    for file_index, path in enumerate(files):
        source_name = os.path.basename(path)
        IJ.showStatus('Opening %d/%d: %s' % (file_index + 1, len(files), source_name))
        print('')
        print('Opening: ' + path)
        try:
            options = ImporterOptions()
            options.setId(path)
            options.setOpenAllSeries(True)
            options.setAutoscale(False)
            options.setSplitChannels(False)
            options.setSplitTimepoints(False)
            options.setSplitFocalPlanes(False)
            series_images = BF.openImagePlus(options)
        except Exception as error:
            IJ.log('Could not open ' + path + ': ' + str(error))
            add_summary_row(summary, source_name, 0, 0, {'accepted': 0, 'excluded': 0, 'status': 'OPEN ERROR: ' + str(error)})
            continue
        if series_images is None or len(series_images) == 0:
            continue
        source_directory = os.path.dirname(path)
        base_name = clean_filename(source_name)
        total_series = len(series_images)
        print('Bio-Formats series found: %d' % total_series)
        for series_index in range(total_series):
            imp = series_images[series_index]
            series_number = series_index + 1
            print('')
            print('Series %d/%d: %s' % (series_number, total_series, imp.getTitle()))
            print('Dimensions: C=%d Z=%d T=%d' % (imp.getNChannels(), imp.getNSlices(), imp.getNFrames()))
            try:
                process_series(imp, source_name, source_directory, base_name, series_number, total_series, True, summary)
            except Exception as error:
                IJ.log('ERROR processing series %d of %s: %s' % (series_number, source_name, str(error)))
            imp.close()
        IJ.showProgress(file_index + 1, len(files))
    root_results = os.path.join(folder, 'results')
    if not os.path.exists(root_results):
        os.makedirs(root_results)
    summary_path = os.path.join(root_results, 'batch_summary.csv')
    if summary.getCounter() > 0:
        summary.saveAs(summary_path)
        if CFG['show_tables']:
            summary.show('Batch summary')
    print('')
    print('Batch complete.')
    print('Summary: ' + summary_path)
# =============================================================================
# MAIN
# =============================================================================

CFG = get_settings()
if CFG is not None:
    print('')
    print('3D Bead PSF Analysis')
    print('QC X range: fixed -0.5 to +0.5 um')
    print('Negative Gaussian baselines: allowed')
    print('Edge QC: immediate 8-neighbour XY border only')
    if CFG['input_mode'] == 'Current image':
        run_current_image()
    else:
        run_batch()
    IJ.showProgress(1.0)
    IJ.showStatus('3D bead PSF analysis finished')