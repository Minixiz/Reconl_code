# Reconl (light release) configuration. Run with:  python -m reconl config.py
# Real-space, periodic boxes only in this release.

# ---------------------------------------------------------------- input
TRACER_FIELD = None        # REQUIRED: "dm" (dark-matter particles) or "halo" (halo / galaxy catalogue).
                           #   dm:   INPUT_FORMAT defaults to "gadget", BIAS to 1.
                           #   halo: INPUT_FORMAT defaults to "hdf5", BIAS must be given.
INPUT_FORMAT = None        # "gadget" (Gadget-1 snapshot), "hdf5", "npy" ((N,3) or (N,4) with weights), "ascii"
INPUT_PATH = None          # file, or Gadget prefix (reads <prefix>.0, <prefix>.1, ... for multi-file snapshots)
HDF5_COLUMNS = ("X", "Y", "Z")   # hdf5: coordinate datasets (Mpc/h; any origin, wrapped into [0, BOX))
HDF5_WEIGHT = None         # hdf5: optional per-object weight dataset
GADGET_PARTICLE_TYPES = (1,)     # gadget: particle types to use
GADGET_LENGTH_UNIT = None  # gadget: Mpc/h per file length unit (1e-3 for kpc/h); None = 1e-3 if the box > 1e4 units

# ---------------------------------------------------------------- box and cosmology
BOX = None                 # Mpc/h (taken from the header for gadget input; checked if given)
REDSHIFT = None            # redshift of the input (header value for gadget input)
OM = 0.3137721
OL = 0.6862279
H0 = 0.6736                # h (only written into the ECOSMOG input header)

# ---------------------------------------------------------------- density field
G = 256                    # grid cells per side (power of 2; G = 2048 supported)
MASS_ASSIGNMENT = "tsc"    # "tsc" (default: far fewer FV ad hoc fixes than CIC at R = 0, same G(k), r(k)) or "cic"
SMOOTH = 0.0               # Gaussian smoothing length of the input density (Mpc/h); 0 = none
BIAS = None                # linear bias divided out of the overdensity: rho -> 1 + (rho - 1) / BIAS

# ---------------------------------------------------------------- Monge-Ampere solver (ECOSMOG)
SCHEME = "fv"              # "fv": finite-volume, mass-conserving scheme (Psi at the cell vertices)
                           # "fd": finite-difference scheme (Psi at the cell centres)
FV_OMEGA = 0.5             # fv: Gauss-Seidel under-relaxation (1 = plain GS: faster, can diverge if unsmoothed)
FV_MA_COARSE = 1           # fv: coarse multigrid levels (0, 1 = default, 2 = full FV operator)
ECOSMOG_EXE = None         # path to ecosmog/bin/ramses3d
NCPU = None                # MPI tasks for ECOSMOG (= number of grav_ output files)
N_GADGET = None            # fake Gadget input files (default NCPU; must not exceed NCPU)
MPI_LAUNCH = "mpirun -np {ntasks}"   # launcher; e.g. "srun -n {ntasks}"
ECOSMOG_MODULES = None     # optional list of environment modules loaded (in a clean shell) for ECOSMOG,
MODULES_INIT = None        #   and the shell script that defines `module` (e.g. "/etc/profile.d/modules.sh")

# ---------------------------------------------------------------- linear density (mass deposit)
DEPOSIT_ACCUMULATOR = "float64"  # or "float32" (~1/3 less memory; delta_L changes by ~1e-5 of its rms)

# ---------------------------------------------------------------- output
OUTPUT_DIR = None
SAVE_DENSITY = True        # density_input.npy: the field ECOSMOG solved for (after smoothing and bias division)
SAVE_PSI_X = True          # psi_x.npy (+ .grid.json): Psi on the Eulerian lattice (FD: cell centres, FV: vertices)
SAVE_PSI_Q = False         # psi_q.npy: Psi on the Lagrangian q grid (cell centres)
MASS_ERROR = True          # mass_error.json: per-cell mass-conservation error of the reconstructed map
KEEP_GADGET = False        # keep the fake Gadget input after ECOSMOG
KEEP_GRAV = False          # keep ECOSMOG's grav_ output after it has been read
