"""ECOSMOG namelist writer and runner."""
import glob
import os
import shlex
import subprocess
import textwrap


def write_namelist(path, aexp, level, ngrid_tot, npart_tot, gadget_prefix, scheme="fv", fv_ma_coarse=1, fv_omega=0.5):
    """
    ECOSMOG namelist for one Monge-Ampere solve on a uniform level-`level` grid (levelmin = levelmax, no refinement).
    scheme "fd": the finite-difference scheme (fv_ma off). "fv": the finite-volume, mass-conserving scheme, with
    fv_ma_coarse (coarse multigrid levels: 0, 1 = default, 2) and the Gauss-Seidel under-relaxation fv_omega
    (0.5 = default; 1 = plain Gauss-Seidel, faster but can diverge on unsmoothed fields).
    ngrid_tot / npart_tot are whole-run totals (ECOSMOG divides them by the number of tasks).
    """
    scheme = scheme.lower()
    if scheme not in ("fd", "fv"):
        raise ValueError(f"SCHEME = {scheme!r}: use 'fd' or 'fv'.")
    extradof = ("&EXTRADOF_PARAMS\nfv_ma=.true.\n"
                f"fv_ma_coarse={int(fv_ma_coarse)}\nfv_omega={float(fv_omega)!r}d0\n/\n\n") if scheme == "fv" else ""
    nml = textwrap.dedent(f"""\
        &RUN_PARAMS
        cosmo=.true.
        pic=.true.
        verbose=.true.
        poisson=.true.
        extradof=.true.
        nrestart=0
        nremap=10
        nsubcycle=1,2,2,2,2,2,2,2,2,2
        ncontrol=1
        /

        &OUTPUT_PARAMS
        noutput=1
        aout={aexp}d0
        /

        &INIT_PARAMS
        filetype='gadget'
        initfile(1)="{gadget_prefix}"
        /

        &AMR_PARAMS
        levelmin={level}
        levelmax={level}
        ngridtot={ngrid_tot}
        nparttot={npart_tot}
        nexpand=1
        /

        @EXTRADOF@&REFINE_PARAMS
        m_refine=-0.1,-0.1,-0.1,-0.1,-0.1,-0.1,-0.1,-0.1,-0.1
        /
    """).replace("@EXTRADOF@", extradof)
    with open(path, "w") as f:
        f.write(nml)


def _module_env(modules, modules_init):
    """Environment after `module purge; module load <modules>` in a clean bash (keeps a conda/Python environment's
    MPI libraries away from ECOSMOG's)."""
    cmd = (f"source {shlex.quote(modules_init)} && " if modules_init else "") + \
          "module purge && module load " + " ".join(modules) + " && env -0"
    out = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, check=True).stdout
    env = dict(e.split("=", 1) for e in out.split("\0") if "=" in e)
    for k in [k for k in env if k.startswith("CONDA_") or k == "LD_PRELOAD"]:
        del env[k]
    return env


def run(exe, nml, workdir, ntasks, mpi_launch="mpirun -np {ntasks}", modules=None, modules_init=None):
    """Run ECOSMOG in `workdir` (output in workdir/output_00001, log in workdir/logfile.txt) and check that it wrote
    one grav_ file per task (ECOSMOG's clean_stop exits with status 0 even when it aborts). Removes the amr_ and part_
    outputs, which Reconl does not use."""
    out = os.path.join(workdir, "output_00001")
    for f in glob.glob(os.path.join(out, "grav_00001.out*")):
        os.remove(f)                                                   # stale output of an interrupted attempt
    env = _module_env(modules, modules_init) if modules else None
    cmd = mpi_launch.format(ntasks=ntasks) + f" {shlex.quote(exe)} {shlex.quote(nml)}"
    with open(os.path.join(workdir, "logfile.txt"), "w") as lf:
        subprocess.run(["bash", "-c", cmd], cwd=workdir, stdout=lf, stderr=subprocess.STDOUT, env=env, check=True)
    n = len(glob.glob(os.path.join(out, "grav_00001.out*")))
    if n != ntasks:
        raise RuntimeError(f"ECOSMOG wrote {n} of {ntasks} grav_ files in {out}; see {workdir}/logfile.txt")
    for pat in ("amr_00001*", "part_00001*"):
        for f in glob.glob(os.path.join(out, pat)):
            os.remove(f)
    return out
