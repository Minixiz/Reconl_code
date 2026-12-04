"""Power spectra, propagator against a known initial field, and the per-cell mass-conservation error of the map."""
import numpy as np


def _workers():
    import os
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def _kmag(G, box):
    import scipy.fft as sfft
    k1 = 2 * np.pi * sfft.fftfreq(G, d=box / G)
    kr = 2 * np.pi * sfft.rfftfreq(G, d=box / G)
    return k1, kr


def _shells(G, box, dk):
    """Bin index of every rfft mode (or -1) and the half-space weights."""
    k1, kr = _kmag(G, box)
    k = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2)
    w = np.full(kr.size, 2.0); w[0] = 1.0
    if G % 2 == 0:
        w[-1] = 1.0
    w = np.broadcast_to(w, k.shape)
    kny = np.pi * G / box
    edges = np.arange(0.0, kny + dk, dk)
    ib = np.digitize(k, edges) - 1
    ib[(k == 0) | (k > kny)] = -1
    return k, w, ib, len(edges) - 1


def _shell_mean(x, k, w, ib, nb):
    ok = ib >= 0
    nm = np.bincount(ib[ok], weights=w[ok], minlength=nb)
    km = np.bincount(ib[ok], weights=(k * w)[ok], minlength=nb)
    xm = np.bincount(ib[ok], weights=(x * w)[ok], minlength=nb)
    with np.errstate(invalid="ignore", divide="ignore"):
        return km / nm, nm, xm / nm


def power_spectrum(delta, box, dk=None, window=None):
    """Shell-averaged P(k) [(Mpc/h)^3] of an overdensity grid. window: None, or 'cic'/'tsc' to divide out that
    mass-assignment window. Returns (k, P, n_modes)."""
    import scipy.fft as sfft
    G = delta.shape[0]
    dk = dk or 2 * np.pi / box
    fk = sfft.rfftn(np.asarray(delta, np.float64), workers=_workers())
    if window:
        p = {"cic": 2, "tsc": 3}[window]
        k1, kr = _kmag(G, box)
        for kk in (k1[:, None, None], k1[None, :, None], kr[None, None, :]):
            fk /= np.sinc(kk * box / G / (2 * np.pi)) ** p
    k, w, ib, nb = _shells(G, box, dk)
    km, nm, pm = _shell_mean(np.abs(fk) ** 2 * (box ** 3 / G ** 6), k, w, ib, nb)
    ok = nm > 0
    return km[ok], pm[ok], nm[ok]


def propagator(delta_rec, delta_true, box, dk=None):
    """G(k) = P_rt / P_tt and r(k) = P_rt / sqrt(P_rr P_tt) of a reconstructed field against the true one (same
    grid). Returns dict(k, G, r, P_rec, P_true, n_modes)."""
    import scipy.fft as sfft
    G = delta_rec.shape[0]
    dk = dk or 2 * np.pi / box
    a = sfft.rfftn(np.asarray(delta_rec, np.float64), workers=_workers())
    b = sfft.rfftn(np.asarray(delta_true, np.float64), workers=_workers())
    k, w, ib, nb = _shells(G, box, dk)
    norm = box ** 3 / G ** 6
    km, nm, prr = _shell_mean(np.abs(a) ** 2 * norm, k, w, ib, nb)
    _, _, ptt = _shell_mean(np.abs(b) ** 2 * norm, k, w, ib, nb)
    _, _, prt = _shell_mean((a * b.conj()).real * norm, k, w, ib, nb)
    ok = nm > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        return dict(k=km[ok], G=(prt / ptt)[ok], r=(prt / np.sqrt(prr * ptt))[ok], P_rec=prr[ok], P_true=ptt[ok],
                    n_modes=nm[ok])


_V = None


def _volume_kernel():
    global _V
    if _V is None:
        from numba import njit, prange

        @njit(parallel=True, cache=False)
        def vol(psi, off, h, G, out):
            g = 0.5 / np.sqrt(3.0)
            gp = (0.5 - g, 0.5 + g)
            for i in prange(G):
                qs = np.empty((8, 3)); J = np.empty((3, 3))
                for j in range(G):
                    for k in range(G):
                        for s0 in range(2):
                            for s1 in range(2):
                                for s2 in range(2):
                                    idx = 4 * s0 + 2 * s1 + s2
                                    ii = (i + s0) % G; jj = (j + s1) % G; kk = (k + s2) % G
                                    qs[idx, 0] = (i + s0 + off) * h - psi[ii, jj, kk, 0]
                                    qs[idx, 1] = (j + s1 + off) * h - psi[ii, jj, kk, 1]
                                    qs[idx, 2] = (k + s2 + off) * h - psi[ii, jj, kk, 2]
                        v = 0.0
                        for a0 in range(2):
                            x0 = gp[a0]
                            for a1 in range(2):
                                x1 = gp[a1]
                                for a2 in range(2):
                                    x2 = gp[a2]
                                    for a in range(3):
                                        J[a, 0] = 0.0; J[a, 1] = 0.0; J[a, 2] = 0.0
                                    for s0 in range(2):
                                        w0 = x0 if s0 else 1.0 - x0; d0 = 1.0 if s0 else -1.0
                                        for s1 in range(2):
                                            w1 = x1 if s1 else 1.0 - x1; d1 = 1.0 if s1 else -1.0
                                            for s2 in range(2):
                                                w2 = x2 if s2 else 1.0 - x2; d2 = 1.0 if s2 else -1.0
                                                idx = 4 * s0 + 2 * s1 + s2
                                                for a in range(3):
                                                    J[a, 0] += d0 * w1 * w2 * qs[idx, a]
                                                    J[a, 1] += w0 * d1 * w2 * qs[idx, a]
                                                    J[a, 2] += w0 * w1 * d2 * qs[idx, a]
                                    v += (J[0, 0] * (J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1])
                                          - J[0, 1] * (J[1, 0] * J[2, 2] - J[1, 2] * J[2, 0])
                                          + J[0, 2] * (J[1, 0] * J[2, 1] - J[1, 1] * J[2, 0])) / 8.0
                        out[i, j, k] = v / (h * h * h)
        _V = vol
    return _V


def mass_error(psi, grid_offset, rho_ecosmog, box):
    """
    Per-cell mass-conservation error of the reconstructed map, eps = V / h^3 - m, with V the exact (2-point Gauss)
    volume of the trilinear Lagrangian image of a lattice cell and m the mass it holds in the density ECOSMOG solved
    for. rho_ecosmog is that density as ECOSMOG itself assigned it (grav_ block 12), so m follows whichever scheme
    ECOSMOG was compiled with (CIC by default, TSC with -DTSC); it is renormalised here to unit mean.
    grid_offset 0 (FV, Psi at the vertices): lattice cell = density cell, m = rho; the FV scheme conserves it to the
    solver tolerance. grid_offset 0.5 (FD, Psi at the cell centres): lattice cell = dual cell around a vertex,
    m = mean of the 8 density cells it overlaps. Returns (eps (G, G, G) float32, number of lattice cells whose image
    has negative volume, i.e. folded cells).
    """
    G = psi.shape[0]
    h = box / G
    V = np.empty((G, G, G))
    _volume_kernel()(np.ascontiguousarray(psi, np.float32), float(grid_offset), h, G, V)
    m = np.asarray(rho_ecosmog, np.float64)
    m = m / m.mean()
    if grid_offset == 0.5:
        for a in range(3):
            m = 0.5 * (m + np.roll(m, -1, axis=a))
    return (V - m).astype(np.float32), int(np.sum(V < 0))
