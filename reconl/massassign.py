"""
Periodic CIC / TSC mass assignment onto a G^3 grid, accumulated chunk by chunk (numba), normalised to unit mean
(rho = 1 + delta). Cell (i, j, k) is centred at ((i, j, k) + 1/2) L / G. Same kernels and conventions as the full
Reconl pipeline (recon/massassign.py): CIC weights 1 - f, f with f the offset from the lower cell centre; TSC
0.5 (0.5 - t)^2, 0.75 - t^2, 0.5 (0.5 + t)^2 with t the offset from the own cell centre.
"""
import numpy as np

_K = {}


def _kernels():
    if not _K:
        from numba import njit

        @njit(cache=False)
        def cic(p, w, G, h, rho):
            for n in range(p.shape[0]):
                t0 = p[n, 0] / h - 0.5; t1 = p[n, 1] / h - 0.5; t2 = p[n, 2] / h - 0.5
                i0 = int(np.floor(t0)); j0 = int(np.floor(t1)); k0 = int(np.floor(t2))
                f0 = t0 - i0; f1 = t1 - j0; f2 = t2 - k0
                wn = w[n] if w.shape[0] > 0 else 1.0
                for di in range(2):
                    wi = (f0 if di else 1.0 - f0) * wn
                    ii = (i0 + di) % G
                    for dj in range(2):
                        wj = wi * (f1 if dj else 1.0 - f1)
                        jj = (j0 + dj) % G
                        for dk in range(2):
                            rho[ii, jj, (k0 + dk) % G] += wj * (f2 if dk else 1.0 - f2)

        @njit(cache=False)
        def tsc(p, w, G, h, rho):
            wx = np.empty((3, 3))
            ix = np.empty((3, 3), np.int64)
            for n in range(p.shape[0]):
                for a in range(3):
                    t = p[n, a] / h
                    c = int(np.floor(t))
                    f = t - c - 0.5
                    wx[a, 0] = 0.5 * (0.5 - f) ** 2; wx[a, 1] = 0.75 - f * f; wx[a, 2] = 0.5 * (0.5 + f) ** 2
                    ix[a, 0] = (c - 1) % G; ix[a, 1] = c % G; ix[a, 2] = (c + 1) % G
                wn = w[n] if w.shape[0] > 0 else 1.0
                for di in range(3):
                    wi = wx[0, di] * wn
                    for dj in range(3):
                        wj = wi * wx[1, dj]
                        for dk in range(3):
                            rho[ix[0, di], ix[1, dj], ix[2, dk]] += wj * wx[2, dk]

        _K["cic"], _K["tsc"] = cic, tsc
    return _K


def paint(chunks, box, G, scheme="tsc"):
    """Assign all chunks (iterable of (pos, weights or None)) to a G^3 grid; returns (rho float32 unit mean, N, W)
    with N the number of particles and W the total weight."""
    scheme = scheme.strip().lower()
    if scheme not in ("cic", "tsc"):
        raise ValueError(f"MASS_ASSIGNMENT = {scheme!r}: use 'cic' or 'tsc'.")
    kern = _kernels()[scheme]
    rho = np.zeros((G, G, G), np.float64)
    h = box / G
    n_tot, w_tot = 0, 0.0
    empty = np.empty(0)
    for pos, w in chunks:
        pos = np.ascontiguousarray(pos, np.float64)
        if w is not None:
            w = np.ascontiguousarray(w, np.float64)
            if w.shape[0] != pos.shape[0] or not np.all(np.isfinite(w)) or np.any(w < 0):
                raise ValueError("particle weights must be finite and non-negative, one per particle")
            w_tot += float(w.sum())
        else:
            w_tot += pos.shape[0]
        kern(pos, empty if w is None else w, G, h, rho)
        n_tot += pos.shape[0]
    if n_tot == 0 or w_tot <= 0:
        raise ValueError("no particles (or zero total weight) in the input")
    rho *= G ** 3 / w_tot
    return rho.astype(np.float32), n_tot, w_tot
