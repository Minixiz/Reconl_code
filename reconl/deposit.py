"""
Inversion-free reconstruction of the linear density field, delta_L(q) = -div_q Psi(q), on a regular Lagrangian grid


Psi is given on a regular Eulerian lattice (cell vertices, grid_offset 0, for the finite-volume MA scheme; cell centres,
grid_offset 0.5, for the finite-difference scheme). Each lattice cell maps to Lagrangian space by the trilinear
interpolation of its 8 corners q_s = x_s - Psi_s (for FV exactly the scheme's own map). The cell is cut into n^3
sub-cells, n = ceil(2 l / h) from the longest edge l of its image (1 <= n <= 48); each sub-cell centre is mapped,
carries the trilinearly interpolated Psi and the weight det J / (n^3 h^3) (its signed Lagrangian volume), and is
deposited with CIC weights onto the regular q grid:  M(q) = sum w W,  J(q) = sum w Psi W,  Psi(q) = J / M.
delta_L follows by spectral differentiation, with the CIC window divided out (J / M is the CIC-smoothed Psi(q)).
No equation is solved and no triangulation is built, so it cannot fail where the map folds (signed weights give net
single coverage), and it needs no external code and no large temporary files.

Parallelisation (numba threads): the q grid is cut into slabs along x, each written only by the thread that owns it
(dynamic scheduling); a pre-pass stores each cell's image x-range (int16 offsets) so that slabs skip planes and cells
that cannot reach them; cells straddling slabs are sub-sampled by each thread concerned, which deposits only its own
part -> identical sums to the serial algorithm up to summation order. Validated: equal to the serial algorithm
to 2e-11 rms; equal to the map inversion for a simulated dark-matter field at all k, and to a DTFE estimate wherever
that is reliable.
Cost at G = 1024 on 128 threads: 3-25 min, peak ~60 GB (float64 accumulators) / ~40 GB (float32).
"""
import os
import time

import numpy as np

_K = None


def kernel():
    global _K
    if _K is None:
        import numba
        from numba import njit, prange

        @njit(parallel=True, cache=False)
        def bounds(psi, off, h, G, dlo, dhi):
            """x-range of each lattice cell's CIC-stencilled image, as offsets from its own plane index:
            stencil x indices = i + dlo .. i + dhi (unwrapped)."""
            for i in prange(G):
                for j in range(G):
                    for k in range(G):
                        tmin = 1e30; tmax = -1e30
                        for s0 in range(2):
                            for s1 in range(2):
                                for s2 in range(2):
                                    t0 = (i + s0 + off) - psi[(i + s0) % G, (j + s1) % G, (k + s2) % G, 0] / h - 0.5
                                    if t0 < tmin:
                                        tmin = t0
                                    if t0 > tmax:
                                        tmax = t0
                        dlo[i, j, k] = int(np.floor(tmin)) - i
                        dhi[i, j, k] = int(np.floor(tmax)) + 1 - i

        @njit(parallel=True, cache=False)
        def dep(psi, off, h, G, fac, nmax, dlo, dhi, plo, phi, nslab, M, Jf, stats):
            # stats[s, :] per slab: subpoints, cells at nmax, negative-det subpoints (summed later)
            wslab = (G + nslab - 1) // nslab
            for s in prange(nslab):
                a = s * wslab; b = min(G, a + wslab)
                if a >= b:
                    continue
                qs = np.empty((8, 3)); ps = np.empty((8, 3))
                q = np.empty(3); p = np.empty(3); g = np.empty((3, 3))
                # Eulerian planes, each visited once, at the unwrapped position nearest the slab
                for di in range(G):
                    pos = a + (b - a) // 2 - G // 2 + di           # unwrapped plane position, window centred on slab
                    i = pos % G
                    if pos + phi[i] < a or pos + plo[i] >= b:      # no cell of this plane reaches [a, b)
                        continue
                    for j in range(G):
                        for k in range(G):
                            if pos + dhi[i, j, k] < a or pos + dlo[i, j, k] >= b:
                                continue
                            for s0 in range(2):
                                for s1 in range(2):
                                    for s2 in range(2):
                                        idx = 4 * s0 + 2 * s1 + s2
                                        ii = (i + s0) % G; jj = (j + s1) % G; kk = (k + s2) % G
                                        for c in range(3):
                                            ps[idx, c] = psi[ii, jj, kk, c]
                                        qs[idx, 0] = (pos + s0 + off) * h - ps[idx, 0]
                                        qs[idx, 1] = (j + s1 + off) * h - ps[idx, 1]
                                        qs[idx, 2] = (k + s2 + off) * h - ps[idx, 2]
                            lo0 = (pos + dlo[i, j, k]) % G
                            counted = lo0 >= a and lo0 < b
                            emax = 0.0
                            for idx in range(8):
                                for bit in (4, 2, 1):
                                    if idx & bit == 0:
                                        e2 = 0.0
                                        for c in range(3):
                                            d = qs[idx | bit, c] - qs[idx, c]
                                            e2 += d * d
                                        if e2 > emax:
                                            emax = e2
                            n = int(np.ceil(fac * np.sqrt(emax) / h))
                            if n < 1:
                                n = 1
                            if n > nmax:
                                n = nmax
                                if counted:
                                    stats[s, 1] += 1
                            if counted:                     # each cell once: by the slab owning its lowest stencil plane
                                stats[s, 0] += n * n * n
                            inv = 1.0 / n
                            for u in range(n):
                                x0 = (u + 0.5) * inv
                                for v in range(n):
                                    x1 = (v + 0.5) * inv
                                    for w in range(n):
                                        x2 = (w + 0.5) * inv
                                        for c in range(3):
                                            q[c] = 0.0; p[c] = 0.0
                                            g[c, 0] = 0.0; g[c, 1] = 0.0; g[c, 2] = 0.0
                                        for s0 in range(2):
                                            w0 = x0 if s0 else 1.0 - x0; d0 = 1.0 if s0 else -1.0
                                            for s1 in range(2):
                                                w1 = x1 if s1 else 1.0 - x1; d1 = 1.0 if s1 else -1.0
                                                for s2 in range(2):
                                                    w2 = x2 if s2 else 1.0 - x2; d2 = 1.0 if s2 else -1.0
                                                    idx = 4 * s0 + 2 * s1 + s2
                                                    N = w0 * w1 * w2
                                                    for c in range(3):
                                                        q[c] += N * qs[idx, c]; p[c] += N * ps[idx, c]
                                                        g[c, 0] += d0 * w1 * w2 * qs[idx, c]
                                                        g[c, 1] += w0 * d1 * w2 * qs[idx, c]
                                                        g[c, 2] += w0 * w1 * d2 * qs[idx, c]
                                        det = (g[0, 0] * (g[1, 1] * g[2, 2] - g[1, 2] * g[2, 1])
                                               - g[0, 1] * (g[1, 0] * g[2, 2] - g[1, 2] * g[2, 0])
                                               + g[0, 2] * (g[1, 0] * g[2, 1] - g[1, 1] * g[2, 0]))
                                        wt = det * inv * inv * inv / (h * h * h)
                                        t0 = q[0] / h - 0.5; t1 = q[1] / h - 0.5; t2 = q[2] / h - 0.5
                                        a0 = int(np.floor(t0)); a1 = int(np.floor(t1)); a2 = int(np.floor(t2))
                                        f0 = t0 - a0; f1 = t1 - a1; f2 = t2 - a2
                                        own = False
                                        for e0 in range(2):
                                            i0 = (a0 + e0) % G
                                            if i0 < a or i0 >= b:          # only this slab's x planes
                                                continue
                                            own = True
                                            c0 = f0 if e0 else 1.0 - f0
                                            for e1 in range(2):
                                                c1 = f1 if e1 else 1.0 - f1; i1 = (a1 + e1) % G
                                                for e2 in range(2):
                                                    ww = wt * c0 * c1 * (f2 if e2 else 1.0 - f2); i2 = (a2 + e2) % G
                                                    M[i0, i1, i2] += ww
                                                    Jf[i0, i1, i2, 0] += ww * p[0]
                                                    Jf[i0, i1, i2, 1] += ww * p[1]
                                                    Jf[i0, i1, i2, 2] += ww * p[2]
                                        # negative-det count: once per subpoint, by the slab owning its lower CIC plane
                                        if own and det < 0.0 and (a0 % G) >= a and (a0 % G) < b:
                                            stats[s, 2] += 1
        _K = (bounds, dep)
    return _K


def delta_L_deposit(psi, grid_offset, box_length, workers=None, acc=np.float64, nslab=None, fac=2.0, nmax=48,
                    return_psi_q=True, log=print):
    """
    psi         : (G, G, G, 3) float32 displacement at the lattice points x = (i + grid_offset) h, Mpc/h (Psi = x - q).
    grid_offset : 0.0 (cell vertices, FV) or 0.5 (cell centres, FD).
    Returns (delta_L float32 (G,G,G), psi_q float32 (G,G,G,3) or None, info dict). psi_q is J/M, the CIC-smoothed Psi on
    the regular q grid (cell centres), used for the Lagrangian survey window W_q and the Step 5e histograms.
    """
    import numba
    import scipy.fft as sfft
    G = psi.shape[0]
    h = box_length / G
    workers = workers or int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))
    nth = numba.get_num_threads()
    nslab = nslab or min(G, 8 * nth)
    bounds, dep = kernel()
    t = time.time()
    dlo = np.empty((G, G, G), np.int16); dhi = np.empty((G, G, G), np.int16)
    bounds(psi, float(grid_offset), h, G, dlo, dhi)
    plo = dlo.reshape(G, -1).min(axis=1).astype(np.int64); phi = dhi.reshape(G, -1).max(axis=1).astype(np.int64)
    M = np.zeros((G, G, G)); Jf = np.zeros((G, G, G, 3), acc); stats = np.zeros((nslab, 3), np.int64)
    numba.set_parallel_chunksize(1)
    try:
        dep(psi, float(grid_offset), h, G, float(fac), int(nmax), dlo, dhi, plo, phi, nslab, M, Jf, stats)
    finally:
        numba.set_parallel_chunksize(0)
    del dlo, dhi
    st = stats.sum(axis=0)
    info = dict(threads=nth, nslab=nslab, deposit_seconds=round(time.time() - t, 1), subpoints_per_cell=float(st[0]) / G ** 3,
                cells_at_nmax=int(st[1]), negative_det_subpoints=int(st[2]), M_min=float(M.min()), M_max=float(M.max()),
                q_cells_M_below_0p1=int(np.sum(M < 0.1)))
    log(f"deposit delta_L: {info}")
    bad = M < 0.1
    M[bad] = 1.0
    k1 = 2 * np.pi * sfft.fftfreq(G, d=h); kr = 2 * np.pi * sfft.rfftfreq(G, d=h)
    ks = (k1[:, None, None], k1[None, :, None], kr[None, None, :])
    W = np.ones((G, G, G // 2 + 1))
    for kk in ks:
        W *= np.sinc(kk * h / (2 * np.pi)) ** 2
    psi_q = np.empty((G, G, G, 3), np.float32) if return_psi_q else None
    acck = None
    for a, kk in enumerate(ks):                          # one component at a time: J_a / M in place, rfft, accumulate
        comp = Jf[..., a]
        comp /= M
        comp[bad] = 0.0
        if return_psi_q:
            psi_q[..., a] = comp
        fk = sfft.rfftn(comp, workers=workers)
        fk *= (1j * kk) / W
        if acck is None:
            acck = fk
        else:
            acck += fk
        del fk
    del Jf, M, W
    delta = sfft.irfftn(-acck, s=(G, G, G), workers=workers).astype(np.float32)
    return delta, psi_q, info
