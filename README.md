# Reconl

Nonlinear reconstruction of the Lagrangian displacement field Ψ and the linear density field
δ<sub>L</sub>(**q**) = −∇<sub>q</sub>·Ψ(**q**) of a periodic simulation box, by solving the Monge–Ampère equation of
mass transport with a modified version of the ECOSMOG code.

This is the **light release**: real space and periodic boxes only. The redshift-space (iterative RSD removal) and
survey-geometry modes of the full pipeline will follow in a later release.

## What it does

1. Paints the input — a Gadget-1 snapshot of dark-matter particles, or a halo/galaxy catalogue (HDF5, NumPy or
   ASCII) — onto a G³ grid (CIC or TSC).
2. Optionally smooths the density with a Gaussian of length `SMOOTH` and divides the bias `BIAS` out of the
   overdensity.
3. Hands the density to ECOSMOG (as one fake Gadget particle per cell, with mass equal to the cell density), which
   solves the Monge–Ampère equation for the displacement potential with one of two schemes:
   * `SCHEME = "fv"` — **finite-volume, mass-conserving** scheme. Ψ is defined at the cell vertices and the
     trilinear map of every cell holds exactly that cell's mass (to the solver tolerance). The Gauss–Seidel update is
     under-relaxed with `FV_OMEGA` (default 0.5), which keeps it stable on unsmoothed fields.
   * `SCHEME = "fd"` — the finite-difference scheme; Ψ at the cell centres.
4. Computes δ<sub>L</sub>(**q**) and Ψ(**q**) on the regular Lagrangian grid with a mass deposit method: 
   every lattice cell is cut into sub-cells, each sub-cell is moved to its Lagrangian position with its
   signed Lagrangian volume and displacement, and both are deposited on the q grid (no map inversion and no
   triangulation, so it cannot fail where the map folds). Thread-parallel (numba).
5. Writes P(k) of δ<sub>L</sub> and of the input, and the per-cell mass-conservation error of the reconstructed map.

Grids up to G = 2048 have been tested (64-bit particle counts in the ECOSMOG input and reader, memory-conscious Python).
G = 4096 should be supported too but the cost has not been measured.

## Requirements

* An MPI Fortran 90 compiler for ECOSMOG. Tested with Intel oneAPI 2024.2 and Intel MPI.
* Python ≥ 3.9 with numpy, scipy, numba (≥ 0.57) and h5py (for HDF5 catalogues); pytest for the tests.
* A little-endian machine (x86-64, or 64-bit ARM under Linux). The fake Gadget files handed to ECOSMOG have
  little-endian headers, record markers and IDs, while ECOSMOG reads them in the machine's native byte order.

## Building ECOSMOG

```bash
cd ecosmog/bin
make                # produces ramses3d (serial: the Makefile has no module dependencies, so make -j fails)
```

`ecosmog/bin/Makefile` uses `mpif90` and Intel flags (`-fpe0 -ftrapuv`). For gfortran replace `FFLAGS` with, e.g.,
`-O3 -g -fbacktrace -ffree-line-length-none -cpp $(DEFINES) -DOLDINTERP -DTSC`.

## Running

```bash
cp config_template.py myrun.py      # set TRACER_FIELD, INPUT_PATH, G, ECOSMOG_EXE, NCPU, OUTPUT_DIR, ...
python -m reconl myrun.py
```

Run it inside a batch job: ECOSMOG is launched with `MPI_LAUNCH` (default `mpirun -np {ntasks}`), and the Python
steps use all cores of the node (numba threads: `NUMBA_NUM_THREADS`). Every step skips its work if its output already
exists, so an interrupted run can be restarted with the same command.

`TRACER_FIELD` must be set: `"dm"` (defaults: Gadget input, `BIAS = 1`) or `"halo"` (defaults: HDF5 input; `BIAS`
required).

### Outputs (in `OUTPUT_DIR`)

| file | content |
|---|---|
| `delta_L.npy` | δ<sub>L</sub>(**q**), G³ float32, cell centres at (i + ½) L/G |
| `psi_q.npy` | Ψ(**q**), (G, G, G, 3), Mpc/h (if `SAVE_PSI_Q`) |
| `psi_x.npy` (+ `.grid.json`) | Ψ on the Eulerian lattice: vertices (FV) or cell centres (FD) |
| `density_input.npy` | the density ECOSMOG solved for, ρ/ρ̄ (after smoothing and bias division) |
| `pk_delta_L.txt`, `pk_input.txt` | power spectra |
| `mass_error.json` | statistics of ε = V/h³ − m per lattice cell (m: the density ECOSMOG solves for, read from its own `grav_` output, so it follows ECOSMOG's assignment scheme: CIC by default, TSC with `-DTSC`), and the number of folded cells |
| `run_info.json` | configuration, particle count, timings, deposit statistics |

### Cost (measured on 128-core nodes)

| G | ECOSMOG | δ<sub>L</sub> deposit (128 threads) | deposit memory |
|---|---|---|---|
| 1024 | ~1 h (DM, unsmoothed, 256 tasks) | 4–25 min | ~60–85 GB |
| 2048 | several h | ~0.5–3 h (estimate) | ~0.5 TB (estimate) |

## Example and tests

`examples/zeldovich/` generates particles displaced by the Zel'dovich approximation from a known linear field,
(256³ particles, L = 1000 Mpc/h, G = 256) runs both schemes and compares δ<sub>L</sub> with the true field (G(k), r(k)); see `run_example.slurm`.

```bash
NUMBA_NUM_THREADS=4 python -m pytest tests        # unit tests, no ECOSMOG needed (~10 s)
```

## Credits and licence

The Python code is released under the MIT licence (`LICENSE`). ECOSMOG is based on RAMSES (R. Teyssier, A&A 385, 337,
2002); the files under `ecosmog/` keep their original notices and licence (CeCILL, see `ecosmog/README`). If you use
this code, please cite RAMSES, ECOSMOG and the Reconl paper (reference to be added).
