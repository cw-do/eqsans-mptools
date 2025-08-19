"""
    SANS sensitivities preparation script

    # goal
    1. implement a universal mask_beam_center(flood_ws, beam_center_mask=None, beam_center_ws=None)
       for 3 types of mask
    2. add option for wing/main detector for BIOSANS:w


"""
import sys
import warnings
from drtsans.prepare_sensivities_correction import PrepareSensitivityCorrection
warnings.simplefilter(action="ignore", category=FutureWarning)


# INSTRUMENT = 'CG2'  # 'CG2'  # From 'EQSANS', 'CG3'
INSTRUMENT = 'EQSANS'   # Main

# Input Flood Runs
# CG2: FLOOD_RUNS = 7116, 7118, 7120  # Single value integer or a list or tuple

# CG3: Main
#FLOOD_RUNS = 115306 # 2.5m
#DIRECT_BEAM_RUNS = 115332 #2.5m
#SENSITIVITY_FILE = '/SNS/EQSANS/shared//NeXusFiles/EQSANS/2020B_mp/Sensitivity_patched_thinPMMA_2o5m_115306.nxs'

# 2021A, 4m pmma : 120578,  directbeam =120581
# 2021A, 2.5m pmma : 120579, directbeam = 120611
# 2021A, 1.3m pmma : 120580, directbeam = 120631

# 2021B, 4m pmma: 124972, directbeam = 124671
# 2021B, 2.5m pmma: 124973, direct beam = 124701
# 2021B, 1.3m pmma: 124974, direct beam = 124721
# 2021B, 4m 6a pmma: 124975, directbeam = 124762 (flux 4m 6a)
# 2021B, 4m 12a pmma: 124976, directbeam = 124765 (flux 4m 12a)

# 2022A, 4m 2.5a; 129143, 129588 , direct 129146
# 2022A, 2.5m 2.5a; 129144, 129589direct 129188
# 2022A, 1.3m 2.5a; 129145, 129590 direct 129216

# 2022A, 4m 2.5a; 129610 direct 129677
# 2022A, 2.5m 2.5a;  129611 direct 129680
# 2022A, 1.3m 2.5a; 129612 direct 129683


# 2022A2, 4m 2.5a; 134664 direct 134667
# 2022A2, 2.5m 2.5a;  134665 direct 134715
# 2022A2, 1.3m 2.5a; 134666 direct 134731

# new pmma 2022.7.29
# 138727 4m 2.5a
# 138728 2.5m 2.5a
# 138729 1.3m 2.5a

# 2022B2, 4m 2.5a; 139385 direct 139376
# 2022B2, 2.5m 2.5a;  139396 direct 139387
# 2022B2, 1.3m 2.5a; 139407 direct 139398


# 2023A, 4m 2.5a; 144710 direct 144700
# 2023A, 2.5m 2.5a;  144711 direct 144801
# 2023A, 1.3m 2.5a; 144712 direct 144810

# 2024B, 4m 2.5a; 148405 direct 148408
# 2024B, 2.5m 2.5a;  148406 direct 148432
# 2024B, 1.3m 2.5a; 148407 direct 148440

# 2025A, 4m 158598, direct 158601
# 2.5m 158599, direct 158625
# 1.3m 158600, direct 158633


# 2025B
# 4m 167517, 167518 (5mm), direct 167535
# 2.5m 167519, 167520 (5mm), direct 167556
# 1.3m 167521, 167522 (5mm), direct 167577


FLOOD_RUNS = 167522
DIRECT_BEAM_RUNS = 167577
SENSITIVITY_FILE = '/SNS/EQSANS/shared//NeXusFiles/EQSANS/2025B_mp/Sensitivity_patched_5mmPMMA_1o3m_'+str(FLOOD_RUNS) + '.nxs'

# BIO-SANS detector
WING_DETECTOR = False  # this is main detector

# About Masks

# Beam center size
MASK_BEAM_CENTER_RADIUS = 40  # mm
BEAM_CENTER_MASKS = None

# Dark current
DARK_CURRENT_RUNS = None  # No mask, no solid angle

# Transmission run
TRANSMISSION_REFERENCE_RUNS = None  # GG3 main
# Transmission flood run
TRANSMISSION_FLOOD_RUNS = None

# Default mask to detector
UNIVERSAL_MASK = None  # 'Mask.XML'
# CG2: MASKED_PIXELS = '1-8,249-256'
# CG3:
MASKED_PIXELS = '1-11,246-256'  # top bottom 10 pixels
# Mask angle: must 2 values as min and max or None
MAIN_DET_MASK_ANGLE = None
WING_DET_MASK_ANGLE = None

# Adjust pixel heights and widths from bar-scan and tube-width calibrations for the following data:
# - flood runs
# - beam center runs
# - transmission runs
PIXEL_CALIBRATION = False

# Corrections
SOLID_ANGLE_CORRECTION = True
TRANSMISSION_CORRECTION = False
BEAM_TRAP_SIZE_FACTOR = 2   # For BIO-SANS masking angle only.
# Flag to do dependent correction with transmission correction
THETA_DEPENDENT_CORRECTION = True

# If it is GPSANS or BIOSANS there could be 2 options to calculate detector efficiencies
MOVING_DETECTORS = False

# THRESHOLD
MIN_THRESHOLD = 0.1
MAX_THRESHOLD = 3.0

# Output
# FILE_SURFIX = 'm7p0'
# SENSITIVITY_FILE = '/SNS/{}/shared/sens_f{}.nxs'.format(INSTRUMENT, FILE_SURFIX)


# --------------  END OF USER INPUTS --------------

# --------------  DO NOT CHANGE ANY CODE BELOW THIS LINE.  THANKS! --------------------------

# Load data files
if INSTRUMENT not in ['CG2', 'CG3', 'EQSANS']:
    print('Instrument {} is not supported.  Supported are {}'
          ''.format(INSTRUMENT, 'CG2, EQSANS, CG3'))
    sys.exit(-1)

preparer = PrepareSensitivityCorrection(INSTRUMENT) #, 'detector1' ) #WING_DETECTOR)
# Load flood runs
preparer.set_flood_runs(FLOOD_RUNS)

# Process beam center runs
if DIRECT_BEAM_RUNS is not None:
    preparer.set_direct_beam_runs(DIRECT_BEAM_RUNS)

# Set extra masks
preparer.set_masks(UNIVERSAL_MASK, MASKED_PIXELS) #,wing_det_mask_angle=WING_DET_MASK_ANGLE,main_det_mask_angle=MAIN_DET_MASK_ANGLE)

# Set beam center radius
if MASK_BEAM_CENTER_RADIUS is not None:
    preparer.set_beam_center_radius(MASK_BEAM_CENTER_RADIUS)
else:
    raise RuntimeError('MASK BEAM CENTER RADIUS must be set')

# Transmission
if TRANSMISSION_REFERENCE_RUNS is not None:
    preparer.set_transmission_correction(transmission_flood_runs=TRANSMISSION_FLOOD_RUNS,
                                         transmission_reference_run=TRANSMISSION_REFERENCE_RUNS,
                                         beam_trap_factor=BEAM_TRAP_SIZE_FACTOR)
    preparer.set_theta_dependent_correction_flag(THETA_DEPENDENT_CORRECTION)

# Dark runs
if DARK_CURRENT_RUNS is not None:
    preparer.set_dark_current_runs(DARK_CURRENT_RUNS)

# Pixel calibration
preparer.set_pixel_calibration_flag(PIXEL_CALIBRATION)

# Solid angle
preparer.set_solid_angle_correction_flag(SOLID_ANGLE_CORRECTION)

# Run
preparer.execute(MOVING_DETECTORS, MIN_THRESHOLD, MAX_THRESHOLD, SENSITIVITY_FILE)
