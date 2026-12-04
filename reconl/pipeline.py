"""
Reconl (light release) driver, real space, periodic box:

  1. paint the input (Gadget snapshot or catalogue) onto a G^3 grid (CIC or TSC), rho = 1 + delta;
  2. optional Gaussian smoothing (SMOOTH) and bias division (BIAS);
  3. write rho as fake Gadget particles (one per cell, mass = rho) and run ECOSMOG, which solves the Monge-Ampere
     equation for the displacement Psi(x) with the finite-difference ("fd") or finite-volume ("fv") scheme;
  4. read Psi(x) (cell centres for fd, vertices for fv);
  5. delta_L(q) = -div_q Psi(q) and Psi(q) on the regular Lagrangian grid by the mass deposit (reconl/deposit.py);
  6. P(k) of delta_L and of the input field, and the per-cell mass-conservation error of the map.

Every step skips its work when its output already exists, so an interrupted run can simply be restarted.
"""
import glob
import importlib.util
import json
import os
import shutil
import sys
import time

import numpy as np

from . import __version__, catalogue, density, diagnostics, ecosmog, gravio
from .deposit import delta_L_deposit
from .massassign import paint
from .utils import grid_to_level, grid_to_ngridtot, grid_to_nparttot, log

DEFAULTS = dict(
    TRACER_FIELD=None, INPUT_FORMAT=None, INPUT_PATH=None, HDF5_COLUMNS=("X", "Y", "Z"), HDF5_WEIGHT=None,
    GADGET_PARTICLE_TYPES=(1,), GADGET_LENGTH_UNIT=None,
    BOX=None, REDSHIFT=None, OM=None, OL=None, H0=None,
    G=None, MASS_ASSIGNMENT="tsc", SMOOTH=0.0, BIAS=None,
    SCHEME="fv", FV_OMEGA=0.5, FV_MA_COARSE=1,
    ECOSMOG_EXE=None, NCPU=None, N_GADGET=None, MPI_LAUNCH="mpirun -np {ntasks}", ECOSMOG_MODULES=None,
    MODULES_INIT=None,
    DEPOSIT_ACCUMULATOR="float64",
    OUTPUT_DIR=None, SAVE_DENSITY=True, SAVE_PSI_X=True, SAVE_PSI_Q=False, MASS_ERROR=True,
    KEEP_GADGET=False, KEEP_GRAV=False,
)


def load_config(path):
    """Read a config file (Python) into a dict, apply defaults by TRACER_FIELD and check it."""
    spec = importlib.util.spec_from_file_location("reconl_config", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    c = dict(DEFAULTS)
    c.update({k: getattr(mod, k) for k in dir(mod) if k.isupper()})
    unknown = sorted(set(k for k in dir(mod) if k.isupper()) - set(DEFAULTS))
    if unknown:
        raise ValueError(f"{path}: unknown settings {unknown}")
    base = os.path.dirname(os.path.abspath(path))                     # relative paths: relative to the config file
    for k in ("INPUT_PATH", "ECOSMOG_EXE", "OUTPUT_DIR"):
        if isinstance(c[k], str) and not os.path.isabs(c[k]):
            c[k] = os.path.normpath(os.path.join(base, c[k]))
    tf = c["TRACER_FIELD"]
    if tf not in ("dm", "halo"):
        raise ValueError("TRACER_FIELD must be set to 'dm' (a dark-matter particle field) or 'halo' (a halo or "
                         "galaxy catalogue).")
    if c["INPUT_FORMAT"] is None:
        c["INPUT_FORMAT"] = "gadget" if tf == "dm" else "hdf5"
    if c["BIAS"] is None:
        if tf == "halo":
            raise ValueError("TRACER_FIELD = 'halo' needs the linear bias BIAS (divided out of the overdensity).")
        c["BIAS"] = 1.0
    c["INPUT_FORMAT"] = c["INPUT_FORMAT"].lower()
    if c["INPUT_FORMAT"] not in ("gadget", "hdf5", "npy", "ascii"):
        raise ValueError(f"INPUT_FORMAT = {c['INPUT_FORMAT']!r}: use gadget, hdf5, npy or ascii.")
    if c["INPUT_FORMAT"] == "gadget":
        box, z, _, unit = catalogue.gadget_info(c["INPUT_PATH"], c["GADGET_PARTICLE_TYPES"], c["GADGET_LENGTH_UNIT"])
        if c["BOX"] is not None and abs(c["BOX"] - box) > 1e-6 * box:
            raise ValueError(f"BOX = {c['BOX']} but the Gadget header gives {box} Mpc/h (length unit {unit} Mpc/h; "
                             "set GADGET_LENGTH_UNIT)")
        c["BOX"] = box
        if c["REDSHIFT"] is None:
            c["REDSHIFT"] = max(z, 0.0)
    for k in ("INPUT_PATH", "BOX", "REDSHIFT", "OM", "OL", "H0", "G", "ECOSMOG_EXE", "NCPU", "OUTPUT_DIR"):
        if c[k] is None:
            raise ValueError(f"{path}: {k} must be set")
    grid_to_level(c["G"])
    if c["G"] < 256:
        log(f"WARNING: G = {c['G']} < 256. ECOSMOG's uniform-grid stopping rule (it accepts 'residual < 0.33 x "
            "truncation error' only after 80 V-cycles at levelmin) lets the solve diverge after converging on small grids "
            "(seen at G = 128 for both schemes); G >= 256 is the tested range.")
    c["SCHEME"] = c["SCHEME"].lower()
    if c["SCHEME"] not in ("fd", "fv"):
        raise ValueError("SCHEME must be 'fd' (finite difference) or 'fv' (finite volume, mass conserving).")
    c["N_GADGET"] = c["N_GADGET"] or c["NCPU"]
    if c["N_GADGET"] > c["NCPU"]:
        raise ValueError("N_GADGET must not exceed NCPU (each ECOSMOG task reads at most one Gadget file).")
    return c


def _chunks(c):
    f = c["INPUT_FORMAT"]
    if f == "gadget":
        return catalogue.iter_gadget(c["INPUT_PATH"], c["GADGET_PARTICLE_TYPES"], c["GADGET_LENGTH_UNIT"])
    if f == "hdf5":
        return catalogue.iter_hdf5(c["INPUT_PATH"], c["BOX"], c["HDF5_COLUMNS"], c["HDF5_WEIGHT"])
    if f == "npy":
        return catalogue.iter_npy(c["INPUT_PATH"], c["BOX"])
    return catalogue.iter_ascii(c["INPUT_PATH"], c["BOX"])


def _save_pk(path, k, p, n, header):
    np.savetxt(path, np.column_stack([k, p, n]), header=header + "\nk [h/Mpc]   P(k) [(Mpc/h)^3]   n_modes")


def run(c):
    t0 = time.time()
    out = os.path.abspath(c["OUTPUT_DIR"])
    os.makedirs(out, exist_ok=True)
    G, box = c["G"], c["BOX"]
    level = grid_to_level(G)
    info = dict(version=__version__, config={k: (list(v) if isinstance(v, tuple) else v) for k, v in c.items()})
    log(f"Reconl {__version__}: {c['TRACER_FIELD']} field, {c['INPUT_FORMAT']} input {c['INPUT_PATH']}, "
        f"L = {box} Mpc/h, z = {c['REDSHIFT']}, G = {G}, scheme {c['SCHEME']}, SMOOTH = {c['SMOOTH']}, "
        f"BIAS = {c['BIAS']}; output in {out}")

    # 1-2. density fed to ECOSMOG
    rho_path = os.path.join(out, "density_input.npy")
    gdir = os.path.join(out, "ECOSMOG_input")
    gpre = os.path.join(gdir, "Gadget")
    edir = os.path.join(out, "ECOSMOG_out")
    grav = os.path.join(edir, "output_00001") + "/"
    have_grav = len(glob.glob(grav + "grav_00001.out*")) == c["NCPU"]
    rho = None
    if os.path.isfile(rho_path):
        rho = np.load(rho_path)
        log("Steps 1-2: density_input.npy exists, read back.")
    elif not have_grav:
        log("Step 1: mass assignment.")
        raw, n, w = paint(_chunks(c), box, G, c["MASS_ASSIGNMENT"])
        info["n_particles"], info["total_weight"] = n, w
        log(f"Step 1: {n} particles ({c['MASS_ASSIGNMENT']}), shot noise 1/nbar = {box ** 3 / n:.4g} (Mpc/h)^3 "
            "(unweighted)")
        k, p, nm = diagnostics.power_spectrum(raw - 1.0, box, window=c["MASS_ASSIGNMENT"])
        _save_pk(os.path.join(out, "pk_input.txt"), k, p, nm, "P(k) of the painted input (window divided out, "
                 "shot noise not subtracted)")
        log("Step 2: smoothing and bias division.")
        rho = density.smooth_and_debias(raw, box, c["SMOOTH"], c["BIAS"])
        del raw
        if c["SAVE_DENSITY"]:
            np.save(rho_path, rho)

    # 3. ECOSMOG
    if have_grav:
        log("Step 3: ECOSMOG output exists, skipped.")
    else:
        os.makedirs(gdir, exist_ok=True)
        os.makedirs(edir, exist_ok=True)
        if not all(os.path.isfile(f"{gpre}.{j}") for j in range(c["N_GADGET"])):
            log(f"Step 3: writing {c['N_GADGET']} fake Gadget files.")
            density.write_fake_gadget(rho, gpre, c["N_GADGET"], box, c["REDSHIFT"], c["OM"], c["OL"], c["H0"])
        nml = os.path.join(edir, "ecosmog.nml")
        ecosmog.write_namelist(nml, 1.0 / (1.0 + c["REDSHIFT"]), level, grid_to_ngridtot(G), grid_to_nparttot(G),
                               gpre, c["SCHEME"], c["FV_MA_COARSE"], c["FV_OMEGA"])
        log(f"Step 3: running ECOSMOG on {c['NCPU']} tasks ({c['SCHEME']} scheme).")
        te = time.time()
        ecosmog.run(c["ECOSMOG_EXE"], nml, edir, c["NCPU"], c["MPI_LAUNCH"], c["ECOSMOG_MODULES"], c["MODULES_INIT"])
        info["ecosmog_seconds"] = round(time.time() - te, 1)
        log(f"Step 3: ECOSMOG done in {info['ecosmog_seconds']} s.")
        if not c["KEEP_GADGET"]:
            shutil.rmtree(gdir, ignore_errors=True)

    # 4. displacement
    dl_path = os.path.join(out, "delta_L.npy")
    psix_path = os.path.join(out, "psi_x.npy")
    if os.path.isfile(dl_path) and (not c["MASS_ERROR"] or os.path.isfile(os.path.join(out, "mass_error.json"))):
        log("Steps 4-6: delta_L.npy exists; nothing left to do.")
        return
    log("Step 4: reading the displacement.")
    if c["SCHEME"] == "fv":
        psi = gravio.vertex_displacement(gravio.read_grav_sf(grav, c["NCPU"], level), box)
        offset = 0.0
    else:
        _, psi, _, _ = gravio.read_grav_files(grav, c["NCPU"], level, box, columns=(3, 4, 5))
        psi = np.ascontiguousarray(psi, np.float32)
        offset = 0.5
    if c["SAVE_PSI_X"]:
        np.save(psix_path, psi)
        gravio.write_grid_sidecar(psix_path, offset, c["SCHEME"] == "fv")

    # 5. delta_L by mass deposit
    log("Step 5: delta_L by mass deposit.")
    acc = np.float32 if c["DEPOSIT_ACCUMULATOR"] == "float32" else np.float64
    dl, psi_q, dinfo = delta_L_deposit(psi, offset, box, acc=acc, return_psi_q=c["SAVE_PSI_Q"], log=log)
    info["deposit"] = dinfo
    np.save(dl_path, dl)
    if c["SAVE_PSI_Q"]:
        np.save(os.path.join(out, "psi_q.npy"), psi_q)
    del psi_q
    k, p, nm = diagnostics.power_spectrum(dl, box)
    _save_pk(os.path.join(out, "pk_delta_L.txt"), k, p, nm, "P(k) of the reconstructed linear density delta_L(q)")
    del dl

    # 6. mass-conservation error
    del rho
    if c["MASS_ERROR"]:
        log("Step 6: per-cell mass-conservation error of the map.")
        # m = the density ECOSMOG itself assigned and solved for (grav_ block 12), whatever its assignment scheme
        _, _, _, rho_e = gravio.read_grav_files(grav, c["NCPU"], level, box, columns=(6,))
        eps, nfold = diagnostics.mass_error(psi, offset, rho_e, box)
        del rho_e
        st = dict(scheme=c["SCHEME"], lattice="density cells" if offset == 0 else "dual cells (centred on vertices)",
                  rms=float(eps.std()), mean=float(eps.mean()), max_abs=float(np.abs(eps).max()),
                  p99_abs=float(np.percentile(np.abs(eps), 99)), folded_cells=nfold)
        del eps
        json.dump(st, open(os.path.join(out, "mass_error.json"), "w"), indent=1)
        log(f"Step 6: eps rms {st['rms']:.3g}, max |eps| {st['max_abs']:.3g}")
    del psi
    if not c["KEEP_GRAV"]:
        for f in glob.glob(grav + "grav_00001.out*"):
            os.remove(f)
    info["wall_seconds"] = round(time.time() - t0, 1)
    json.dump(info, open(os.path.join(out, "run_info.json"), "w"), indent=1, default=str)
    log(f"Pipeline finished in {info['wall_seconds']} s.")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print("usage: python -m reconl <config.py>", file=sys.stderr)
        return 2
    run(load_config(argv[0]))
    return 0
