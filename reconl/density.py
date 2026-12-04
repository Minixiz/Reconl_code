"""Gaussian smoothing, bias division and the fake-Gadget writer that hands the density grid to ECOSMOG."""
import os

import numpy as np

GAUSSIAN_TRUNCATE = 4.0


def _workers():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def _gaussian_kernel_ft(n, sigma, truncate=GAUSSIAN_TRUNCATE, real_half=False, dtype=np.float32):
    """DFT of scipy.ndimage.gaussian_filter's sampled, truncated, unit-sum 1-d kernel, wrapped onto n points."""
    k = np.zeros(n, np.float64)
    if sigma <= 0:
        k[0] = 1.0
    else:
        r = int(truncate * float(sigma) + 0.5)
        x = np.arange(-r, r + 1)
        phi = np.exp(-0.5 * (x / float(sigma)) ** 2)
        phi /= phi.sum()
        np.add.at(k, x % n, phi)
    ft = np.fft.rfft(k) if real_half else np.fft.fft(k)
    return ft.real.astype(dtype)


def periodic_gaussian_filter(field, sigma, truncate=GAUSSIAN_TRUNCATE, workers=None):
    """Equal (to float32 round-off) to scipy.ndimage.gaussian_filter(field, sigma, mode='wrap', truncate=truncate),
    done as a multithreaded FFT. sigma in cells. Returns float32."""
    from scipy import fft as sfft
    workers = workers or _workers()
    sig = np.broadcast_to(np.asarray(sigma, np.float64), (3,))
    if np.all(sig <= 0):
        return np.asarray(field, np.float32).copy()
    n0, n1, n2 = field.shape
    k0 = _gaussian_kernel_ft(n0, sig[0], truncate)
    k12 = _gaussian_kernel_ft(n1, sig[1], truncate)[:, None] * _gaussian_kernel_ft(n2, sig[2], truncate, True)[None, :]
    fk = sfft.rfftn(np.asarray(field, np.float32), workers=workers)
    for i in range(n0):
        fk[i] *= k0[i] * k12
    out = sfft.irfftn(fk, s=field.shape, workers=workers, overwrite_x=True)
    return out.astype(np.float32, copy=False)


def smooth_and_debias(rho, box, smooth, bias):
    """Gaussian smoothing of length `smooth` (Mpc/h; 0 = none), then rho -> 1 + (rho - 1)/bias (the order and formula
    of the full Reconl pipeline). rho comes in with unit mean (massassign.paint) and the unit-sum kernel keeps it, so
    the result has unit mean too: no renormalisation is needed in a periodic box."""
    G = rho.shape[0]
    if smooth and smooth > 0:
        rho = periodic_gaussian_filter(rho, smooth / (box / G))
    if bias is not None and bias != 1.0:
        rho = 1.0 + (rho - 1.0) / np.float32(bias)
    return np.asarray(rho, np.float32)


def _split_int64(n):
    """(low, high) INTEGER*4 words of a particle count (Gadget-2 NallHW convention, read back by ECOSMOG)."""
    low, high = n & 0xFFFFFFFF, n >> 32
    return (low - 2 ** 32 if low >= 2 ** 31 else low), high


def gadget_header(npart_file, npart_total, nfile, z, box_kpc, om, ol, h0):
    low, high = _split_int64(npart_total)
    hdr = bytearray()
    hdr += np.array([0, npart_file, 0, 0, 0, 0], "<i4").tobytes()
    hdr += np.zeros(6, "<f8").tobytes()
    hdr += np.array([1.0 / (1.0 + z), z], "<f8").tobytes()
    hdr += np.array([0, 0], "<i4").tobytes()
    hdr += np.array([0, low, 0, 0, 0, 0], "<i4").tobytes()
    hdr += np.array([0, nfile], "<i4").tobytes()
    hdr += np.array([box_kpc, om, ol, h0], "<f8").tobytes()
    hdr += np.array([0, 0], "<i4").tobytes()
    hdr += np.array([0, high, 0, 0, 0, 0], "<i4").tobytes()
    hdr += np.array([0, 0, 0], "<i4").tobytes()
    hdr += np.zeros(1, "<f4").tobytes()
    hdr += b"a" * 48
    assert len(hdr) == 256
    return bytes(hdr)


def write_fake_gadget(rho, path_out, nfile, box, z, om, ol, h0, chunk=1 << 24):
    """
    Write the density grid as nfile fake Gadget-1 files <path_out>.<j>: one particle per cell at the cell centre
    (kpc/h), zero velocity, per-file IDs 0..n-1, and mass = the cell's rho (the per-particle mass block ECOSMOG reads).
    Byte-identical to the full Reconl pipeline's writer (recon/density.py), but vectorised. The last file takes the
    remainder of G^3 / nfile.
    Assumes a little-endian machine: the header, record markers and IDs are written little-endian, the positions,
    velocities and masses in native order, and ECOSMOG reads all of it in native order.
    """
    G = rho.shape[0]
    npart = G ** 3
    flat = np.ascontiguousarray(rho, np.float32).reshape(-1)
    B = box * 1000.0
    base = npart // nfile
    marker = lambda n: np.array([n], "<i4").tobytes()
    for j in range(nfile):
        i0 = j * base
        n = base + (npart - base * nfile if j == nfile - 1 else 0)
        tmp = f"{path_out}.{j}.tmp"
        with open(tmp, "wb") as f:
            f.write(marker(256)); f.write(gadget_header(n, npart, nfile, z, B, om, ol, h0)); f.write(marker(256))
            f.write(marker(12 * n))
            for s in range(i0, i0 + n, chunk):
                ii = np.arange(s, min(s + chunk, i0 + n), dtype=np.int64)
                xyz = np.empty((ii.size, 3), np.float32)
                xyz[:, 0] = (ii // (G * G) + 0.5) * (B / G)
                xyz[:, 1] = ((ii % (G * G)) // G + 0.5) * (B / G)
                xyz[:, 2] = (ii % G + 0.5) * (B / G)
                f.write(xyz.tobytes())
            f.write(marker(12 * n))
            f.write(marker(12 * n))
            zero = np.zeros(3 * min(chunk, n), np.float32).tobytes()
            for s in range(0, n, chunk):
                f.write(zero[:12 * min(chunk, n - s)])
            f.write(marker(12 * n))
            f.write(marker(4 * n))
            for s in range(0, n, chunk):
                f.write(np.arange(s, min(s + chunk, n), dtype="<i4").tobytes())
            f.write(marker(4 * n))
            f.write(marker(4 * n))
            f.write(flat[i0:i0 + n].tobytes())
            f.write(marker(4 * n))
        os.replace(tmp, f"{path_out}.{j}")
