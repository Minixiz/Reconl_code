# Zel'dovich example (fd scheme). Paths are relative to this file.
TRACER_FIELD = "dm"
INPUT_PATH = "data/snapshot/zeldovich"       # Gadget-1, 4 files, kpc/h (written by make_zeldovich.py)
OM, OL, H0 = 0.3137721, 0.6862279, 0.6736
G = 256
MASS_ASSIGNMENT = "cic"
SMOOTH = 0.0
SCHEME = "fd"
ECOSMOG_EXE = "../../ecosmog/bin/ramses3d"
NCPU = 64
OUTPUT_DIR = "output_fd"
SAVE_PSI_Q = True
