"""Readers of ECOSMOG's grav_ output (from the full Reconl pipeline, recon/correction.py): the displacement of the
finite-difference scheme at the cell centres, and the potential theta of the finite-volume scheme, from which the
displacement at the cell vertices follows."""
import os
import struct
import time

import numpy as np

def _read_indices(pmax0, N, ncache):
    """Return byte range for a given data block in RAMSES output."""
    pmin = pmax0 + 8 * N - 4 + (N - 1) * 8 * ncache
    pmax = pmin + ncache * 8
    return pmin, pmax


_COLUMN_BLOCKS = (1, 2, 3, 9, 10, 11, 12)
# data column j <-> grav_ block N: j = 0, 1, 2 the Eulerian cell coordinates, 3, 4, 5 the displacement (FD scheme),
# 6 the density.


def read_grav_files(path, max_num, level, box_length, columns=None):
    """
    Read ECOSMOG grav_ output (one uniform level) into a (G, G, G, len(columns)) float32 array, cell (i, j, k) at
    ((i, j, k) + 1/2) L / G. columns: subset of 0..6 (0-2 Eulerian coordinates, 3-5 displacement, both returned in
    Mpc/h; 6 density, unscaled); None = all. Files are read by GRAV_READ_THREADS threads (default 16); every cell
    must be filled exactly once, otherwise an error is raised.
    Returns (xdata, disp, cell_size, rho): views into one array, None for columns not requested.
    """
    t1         = time.time()
    twotondim  = 8
    num_grid   = 2 ** level
    dX         = 1.0 / num_grid
    cell_size  = box_length / num_grid
    fileroot   = 'grav_' + path[-6:-1] + '.out'

    if columns is None:
        columns = tuple(range(7))
    columns = tuple(sorted({int(c) for c in columns}))
    if not columns or columns[0] < 0 or columns[-1] > 6:
        raise ValueError(f"read_grav_files: columns must be a non-empty subset "
                         f"of 0..6, got {columns}")
    dest = {c: k for k, c in enumerate(columns)}   # data column -> output slot

    data = np.empty((num_grid, num_grid, num_grid, len(columns)), np.float32)
    # Every cell must be written exactly by the files below; track coverage so that a partial or
    # unexpected grav_ layout fails loudly instead of leaving np.empty garbage (1 byte per cell).
    filled = np.zeros(num_grid ** 3, dtype=bool)

    def _read_one(i):
        infile = fileroot + str(i).zfill(5)
        with open(os.path.join(path, infile), 'rb') as f:
            content = f.read()

        print(f'Reading "{os.path.join(path, infile)}"', flush=True)
        pmin, pmax = 0, 48

        # Header
        info = struct.unpack('i' * 12, content[pmin:pmax])
        ncpu, ndim, nlevelmax, nboundary = info[1], info[4], info[7], info[10]
        if nlevelmax != level and i == 1:
            print(f"read_grav_files: WARNING nlevelmax = {nlevelmax} != requested level {level}; only the first "
                  f"level record after the header is read (assumed to be level {level}); coverage is checked below.")

        # Levels
        for ilevel in range(level, level + 1):
            for ibound in range(1, nboundary + ncpu + 1):
                pmin0 = pmax
                pmax0 = pmin0 + 4 * 3 * 2
                info  = struct.unpack('i' * 6, content[pmin0:pmax0])
                ncache = info[4]

                if ncache == 0:
                    pmax = pmax0
                    continue

                for ind in range(1, twotondim + 1):
                    index = {}
                    for N in (1, 2, 3):
                        pmin, pmax = _read_indices(pmax0, N, ncache)
                        index[N] = (np.frombuffer(content, dtype=np.float64,
                                                  count=ncache, offset=pmin)
                                    / dX).astype(np.int_)

                    filled[(index[1] * num_grid + index[2]) * num_grid + index[3]] = True
                    for j, N in enumerate(_COLUMN_BLOCKS):
                        if j not in dest:
                            continue
                        pmin, pmax = _read_indices(pmax0, N, ncache)
                        data[index[1], index[2], index[3], dest[j]] = \
                            np.frombuffer(content, dtype=np.float64,
                                          count=ncache, offset=pmin)

                    # Advance past the LAST block regardless of whether it was requested.
                    _, pmax = _read_indices(pmax0, _COLUMN_BLOCKS[-1], ncache)
                    pmax0 = pmax + 4
                pmax = pmax0
        del content

    n_threads = max(1, min(max_num, int(os.environ.get("GRAV_READ_THREADS", "16"))))
    if n_threads == 1:
        for i in range(1, max_num + 1):
            _read_one(i)
    else:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=n_threads) as pool:
            for _ in pool.map(_read_one, range(1, max_num + 1)):   # re-raises any worker exception
                pass

    n_missing = int(num_grid ** 3 - np.count_nonzero(filled))
    del filled
    if n_missing:
        raise RuntimeError(f"read_grav_files: {n_missing} of {num_grid ** 3} cells were not filled from "
                           f"{max_num} grav_ files in {path} (incomplete output or unexpected AMR layout)")
    print(f"Reading done: {time.time() - t1:.1f} s (all {num_grid ** 3} cells filled)")

    scale = [dest[c] for c in columns if c <= 5]
    if scale:
        data[:, :, :, scale[0]:scale[-1] + 1] *= np.float32(box_length)

    def _view(cols):
        """View of the requested consecutive columns, or None if not stored."""
        if not all(c in dest for c in cols):
            return None
        lo, hi = dest[cols[0]], dest[cols[-1]]
        out = data[:, :, :, lo:hi + 1]
        return out[:, :, :, 0] if len(cols) == 1 else out

    xdata = _view((0, 1, 2))   # Eulerian coordinates in Mpc/h (view, or None)
    disp  = _view((3, 4, 5))   # Displacement field in Mpc/h (view, or None)
    rho   = _view((6,))        # Raw density, unscaled (view, or None)
    return xdata, disp, cell_size, rho


GRAV_SF_BLOCK = 8   # grav_ block 8 = sf (theta, Theta = |x|^2/2 + theta), see ECOSMOG poisson/output_poisson.f90


def read_grav_sf(path, max_num, level):
    """
    Read ECOSMOG's extra-dof field sf = theta (grav_ block 8) into a (G, G, G) float64 array, in code units
    (box = 1), cell (i, j, k) centred at (i + 1/2, j + 1/2, k + 1/2)/G.
    float64 because the vertex gradient takes differences of neighbouring values. Same file layout and coverage
    check as read_grav_files.
    """
    t1 = time.time()
    twotondim = 8
    num_grid = 2 ** level
    dX = 1.0 / num_grid
    fileroot = 'grav_' + path[-6:-1] + '.out'
    sf = np.empty((num_grid, num_grid, num_grid), np.float64)
    filled = np.zeros(num_grid ** 3, dtype=bool)

    def _read_one(i):
        with open(os.path.join(path, fileroot + str(i).zfill(5)), 'rb') as f:
            content = f.read()
        pmax = 48
        info = struct.unpack('i' * 12, content[0:pmax])
        ncpu, nboundary = info[1], info[10]
        for ibound in range(1, nboundary + ncpu + 1):
            pmin0, pmax0 = pmax, pmax + 4 * 3 * 2
            ncache = struct.unpack('i' * 6, content[pmin0:pmax0])[4]
            if ncache == 0:
                pmax = pmax0
                continue
            for ind in range(1, twotondim + 1):
                index = {}
                for N in (1, 2, 3):
                    pmin, _ = _read_indices(pmax0, N, ncache)
                    index[N] = (np.frombuffer(content, dtype=np.float64, count=ncache, offset=pmin) / dX).astype(np.int_)
                filled[(index[1] * num_grid + index[2]) * num_grid + index[3]] = True
                pmin, _ = _read_indices(pmax0, GRAV_SF_BLOCK, ncache)
                sf[index[1], index[2], index[3]] = np.frombuffer(content, dtype=np.float64, count=ncache, offset=pmin)
                _, pmax = _read_indices(pmax0, _COLUMN_BLOCKS[-1], ncache)
                pmax0 = pmax + 4
            pmax = pmax0
        del content

    n_threads = max(1, min(max_num, int(os.environ.get("GRAV_READ_THREADS", "16"))))
    if n_threads == 1:
        for i in range(1, max_num + 1):
            _read_one(i)
    else:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=n_threads) as pool:
            for _ in pool.map(_read_one, range(1, max_num + 1)):
                pass
    n_missing = int(num_grid ** 3 - np.count_nonzero(filled))
    if n_missing:
        raise RuntimeError(f"read_grav_sf: {n_missing} of {num_grid ** 3} cells not filled from {max_num} grav_ files in {path}")
    print(f"read_grav_sf done: {time.time() - t1:.1f} s")
    return sf


def vertex_displacement(sf, box_length, dtype=np.float32):
    """
    Displacement at the cell VERTICES from the cell-centred theta = sf (finite-volume MA scheme,
    with phi = -theta, Psi = grad phi = -grad theta):
        Psi^a_v = -(1/4h) sum_{s in {0,1}^3, s_a = 0} [theta_{v-s} - theta_{v-s-e_a}],
    i.e. the a-difference across each of the four cell faces through v normal to a, averaged. Vertex (i, j, k)
    sits at (i, j, k) h (index = position / h); periodic.
    sf in code units (box = 1, h = 1/G); returns (G, G, G, 3) in Mpc/h (dtype float32 by default).
    """
    G = sf.shape[0]
    out = np.empty(sf.shape + (3,), dtype)
    for a in range(3):
        d = sf - np.roll(sf, 1, axis=a)              # theta_{i} - theta_{i-1} along a, at index i (vertex i)
        for b in range(3):
            if b != a:
                d += np.roll(d, 1, axis=b)           # sum over the two cells j, j-1 along b
        out[..., a] = (-(G * box_length) / 4.0) * d  # -(1/4h) * sum, scaled to Mpc/h (h = 1/G, x box_length)
        del d
    return out


def write_grid_sidecar(npy_path, grid_offset, fv_ma):
    """Record how a saved Psi grid is sampled: grid_offset 0.5 = cell centres, 0.0 = vertices (FV scheme)."""
    import json
    with open(npy_path + ".grid.json", "w") as fh:
        json.dump({"grid_offset": grid_offset, "fv_ma": bool(fv_ma),
                   "note": "index = position / cell_size - grid_offset (periodic)"}, fh, indent=1)
