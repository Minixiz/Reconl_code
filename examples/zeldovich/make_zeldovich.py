#!/usr/bin/env python3
"""
Synthetic test data for Reconl: a Gaussian linear density field delta_lin(q) with a no-wiggle Eisenstein & Hu (1998)
LCDM power spectrum, and N^3 particles moved off a regular lattice by the Zel'dovich approximation,
x = q + Psi(q), Psi(k) = i k / k^2 delta_lin(k). In this approximation -div_q Psi = delta_lin exactly, so delta_lin is
the field Reconl's delta_L should recover (up to the difference between the Zel'dovich map and the Monge-Ampere /
optimal-transport map, which appears at second order, and shell crossing on small scales).

Writes (in --out):
  snapshot/zeldovich.<i>  Gadget-1 snapshot (positions in kpc/h, as most simulation codes write them)
  delta_lin.npy           delta_lin(q) on the N^3 lattice, cell centres at (i + 1/2) L / N
usage: make_zeldovich.py [--n 256] [--box 1000] [--sigma8 0.8] [--seed 42] [--nfiles 4] [--out data]
"""
import argparse
import os

import numpy as np

OM, OB, H, NS = 0.3137721, 0.0493, 0.6736, 0.9649


def eh_nowiggle(k):
    """Eisenstein & Hu (1998) no-wiggle transfer function, k in h/Mpc."""
    om0h2, ombh2 = OM * H ** 2, OB * H ** 2
    fb = OB / OM
    s = 44.5 * np.log(9.83 / om0h2) / np.sqrt(1 + 10 * ombh2 ** 0.75)
    alpha = 1 - 0.328 * np.log(431 * om0h2) * fb + 0.38 * np.log(22.3 * om0h2) * fb ** 2
    kh = k * H
    gamma = OM * H * (alpha + (1 - alpha) / (1 + (0.43 * kh * s) ** 4))
    q = k * (2.7255 / 2.7) ** 2 / gamma
    L0 = np.log(2 * np.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


def plin(k, sigma8):
    """Linear P(k) [(Mpc/h)^3] at z = 0, normalised to sigma8."""
    p = lambda kk: kk ** NS * eh_nowiggle(kk) ** 2
    kk = np.logspace(-4, 2, 4000)
    x = kk * 8.0
    w = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
    s2 = np.trapezoid(p(kk) * w ** 2 * kk ** 3, np.log(kk)) / (2 * np.pi ** 2)
    with np.errstate(divide="ignore"):
        return np.where(k > 0, p(k) * sigma8 ** 2 / s2, 0.0)


def write_gadget(prefix, pos_kpc, nfiles, box_kpc, mass):
    n = pos_kpc.shape[0]
    edges = np.linspace(0, n, nfiles + 1).astype(np.int64)
    for j in range(nfiles):
        a, b = edges[j], edges[j + 1]
        m = b - a
        hdr = bytearray()
        hdr += np.array([0, m, 0, 0, 0, 0], "<u4").tobytes()
        hdr += np.array([0, mass, 0, 0, 0, 0], "<f8").tobytes()
        hdr += np.array([1.0, 0.0], "<f8").tobytes()                       # a = 1, z = 0
        hdr += np.array([0, 0], "<i4").tobytes()
        hdr += np.array([0, n & 0xFFFFFFFF, 0, 0, 0, 0], "<u4").tobytes()
        hdr += np.array([0, nfiles], "<i4").tobytes()
        hdr += np.array([box_kpc, OM, 1 - OM, H], "<f8").tobytes()
        hdr += np.array([0, 0], "<i4").tobytes()
        hdr += np.array([0, n >> 32, 0, 0, 0, 0], "<u4").tobytes()
        hdr += bytes(256 - len(hdr))
        blk = lambda arr: np.array([arr.nbytes], "<i4").tobytes() + arr.tobytes() + np.array([arr.nbytes], "<i4").tobytes()
        with open(f"{prefix}.{j}", "wb") as f:
            f.write(np.array([256], "<i4").tobytes() + bytes(hdr) + np.array([256], "<i4").tobytes())
            f.write(blk(np.ascontiguousarray(pos_kpc[a:b], "<f4")))
            f.write(blk(np.zeros((m, 3), "<f4")))
            f.write(blk(np.arange(a + 1, b + 1, dtype="<u4")))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=256)
    ap.add_argument("--box", type=float, default=1000.0)
    ap.add_argument("--sigma8", type=float, default=0.8)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--nfiles", type=int, default=4)
    ap.add_argument("--out", default="data")
    a = ap.parse_args()
    N, L = a.n, a.box
    h = L / N
    os.makedirs(os.path.join(a.out, "snapshot"), exist_ok=True)
    rng = np.random.default_rng(a.seed)
    k1 = 2 * np.pi * np.fft.fftfreq(N, d=h)
    kr = 2 * np.pi * np.fft.rfftfreq(N, d=h)
    kx, ky, kz = k1[:, None, None], k1[None, :, None], kr[None, None, :]
    k2 = kx ** 2 + ky ** 2 + kz ** 2
    white = np.fft.rfftn(rng.standard_normal((N, N, N)))                  # <|W|^2> = N^3
    dk = white * np.sqrt(plin(np.sqrt(k2), a.sigma8) * N ** 3 / L ** 3)     # DFT of delta: <|dk|^2> = P N^6 / L^3
    dk[0, 0, 0] = 0.0
    if N % 2 == 0:                                                           # drop the Nyquist planes (real fields)
        dk[N // 2, :, :] = 0; dk[:, N // 2, :] = 0; dk[:, :, -1] = 0
    # the realisation is sampled at the lattice points, labelled q = (i + 1/2) h (a uniform translation of the field)
    delta = np.fft.irfftn(dk, s=(N,) * 3, axes=(0, 1, 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        inv = np.where(k2 > 0, 1.0 / k2, 0.0)
    q = (np.arange(N) + 0.5) * h
    pos = np.empty((N, N, N, 3))
    for c, kk in enumerate((kx, ky, kz)):
        psi = np.fft.irfftn(1j * kk * inv * dk, s=(N,) * 3, axes=(0, 1, 2))
        pos[..., c] = q.reshape([-1 if i == c else 1 for i in range(3)]) + psi
        print(f"Psi_{'xyz'[c]} rms {psi.std():.3f} Mpc/h (cell {h:.3f})")
    pos %= L
    np.save(os.path.join(a.out, "delta_lin.npy"), delta.astype(np.float32))
    # equal particle masses (any value; 1e10 Msun/h units would be 2.775e1 * Om * L^3 / N^3)
    write_gadget(os.path.join(a.out, "snapshot", "zeldovich"), (pos * 1000.0).reshape(-1, 3), a.nfiles, L * 1000.0,
                 27.75 * OM * L ** 3 / N ** 3)
    print(f"delta_lin rms {delta.std():.3f}; wrote {N ** 3} particles to {a.out}/snapshot/zeldovich.0..{a.nfiles - 1}")


if __name__ == "__main__":
    main()
