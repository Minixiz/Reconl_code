"""Unit tests that need no ECOSMOG run (pytest; a few seconds, NUMBA_NUM_THREADS=4 is plenty)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from reconl import catalogue, density, diagnostics, massassign  # noqa: E402
from reconl.deposit import delta_L_deposit  # noqa: E402

L = 300.0


def test_paint_normalisation_and_periodicity():
    rng = np.random.default_rng(0)
    pos = rng.uniform(0, L, (50000, 3))
    for scheme in ("cic", "tsc"):
        rho, n, w = massassign.paint([(pos, None)], L, 16, scheme)
        assert n == 50000 and abs(rho.mean() - 1) < 1e-6
        shifted, _, _ = massassign.paint([((pos + L / 16) % L, None)], L, 16, scheme)
        assert np.allclose(np.roll(rho, 1, axis=(0, 1, 2)), shifted, atol=1e-4)


def test_weights_equal_duplicates():
    rng = np.random.default_rng(1)
    pos = rng.uniform(0, L, (2000, 3))
    a, _, _ = massassign.paint([(pos, np.full(2000, 2.0))], L, 8, "cic")
    b, _, _ = massassign.paint([(np.vstack([pos, pos]), None)], L, 8, "cic")
    assert np.allclose(a, b, atol=1e-6)


def test_gaussian_filter_matches_scipy():
    from scipy.ndimage import gaussian_filter
    f = np.random.default_rng(2).standard_normal((24, 24, 24)).astype(np.float32)
    assert np.allclose(density.periodic_gaussian_filter(f, 1.7), gaussian_filter(f, 1.7, mode="wrap", truncate=4.0),
                       atol=1e-5)


def test_fake_gadget_roundtrip(tmp_path):
    rho = np.random.default_rng(3).uniform(0.1, 3, (8, 8, 8)).astype(np.float32)
    density.write_fake_gadget(rho, str(tmp_path / "g"), 3, L, 0.5, 0.3, 0.7, 0.7)
    box, z, n, unit = catalogue.gadget_info(str(tmp_path / "g"))
    assert (abs(box - L) < 1e-9, abs(z - 0.5) < 1e-12, n, unit) == (True, True, 512, 1e-3)
    ch = list(catalogue.iter_gadget(str(tmp_path / "g")))
    assert np.array_equal(np.concatenate([c[1] for c in ch]).astype(np.float32), rho.ravel())
    back, _, _ = massassign.paint(ch, L, 8, "cic")
    assert np.allclose(back, rho / rho.mean(), atol=1e-6)


def _sine_psi(G, off, amp, m=2):
    """Psi_x(x) = amp sin(k x) sampled on the lattice x = (i + off) h (Eulerian), other components zero."""
    h = L / G
    k = 2 * np.pi * m / L
    x = (np.arange(G) + off) * h
    psi = np.zeros((G, G, G, 3), np.float32)
    psi[..., 0] = (amp * np.sin(k * x))[:, None, None]
    return psi, k


@pytest.mark.parametrize("off", [0.0, 0.5])
def test_deposit_translation(off):
    psi = np.zeros((16, 16, 16, 3), np.float32) + np.float32([3.0, -1.0, 7.5])
    dl, pq, info = delta_L_deposit(psi, off, L, log=lambda *a: None)
    assert np.abs(dl).max() < 1e-5 and np.allclose(pq, [3.0, -1.0, 7.5], atol=1e-5)
    assert info["negative_det_subpoints"] == 0


@pytest.mark.parametrize("off", [0.0, 0.5])
def test_deposit_plane_wave(off):
    """1-d map x = q + Psi with Psi = amp sin(k x): exact delta_L(q) = -dPsi/dq by inverting the map numerically.
    The deposit recovers the mode and its first harmonic to < 0.5 % and < 1.5 %; its sub-sampling (aliasing) noise
    spreads ~1 % of the mode over other wavenumbers."""
    G, amp, m = 64, 2.0, 2
    psi, k = _sine_psi(G, off, amp, m)
    dl, pq, _ = delta_L_deposit(psi, off, L, log=lambda *a: None)
    h = L / G
    q = (np.arange(G) + 0.5) * h
    x = q.copy()
    for _ in range(50):
        x -= (x - amp * np.sin(k * x) - q) / (1 - amp * k * np.cos(k * x))
    exact = -(amp * k * np.cos(k * x)) / (1 - amp * k * np.cos(k * x))
    fe, fd = np.fft.rfft(exact), np.fft.rfft(dl[:, 0, 0].astype(np.float64))
    assert abs(fd[m] / fe[m] - 1) < 5e-3
    assert abs(abs(fd[2 * m] / fe[2 * m]) - 1) < 1.5e-2
    assert np.delete(np.abs(fd - fe), [0, m, 2 * m, 3 * m]).max() < 2e-2 * abs(fe[m])
    assert np.allclose(dl[:, 1:, :], dl[:, :1, :], atol=1e-6)               # no spurious y, z structure


def test_mass_error_translation_and_wave():
    G = 32
    rho = np.ones((G, G, G), np.float32)
    psi = np.zeros((G, G, G, 3), np.float32) + np.float32([1.0, 2.0, -3.0])
    eps, nf = diagnostics.mass_error(psi, 0.0, rho, L)
    assert np.abs(eps).max() < 1e-5 and nf == 0
    psi, k = _sine_psi(G, 0.0, 1.0)                     # FV lattice: V / h^3 = 1 - (Psi(i+1) - Psi(i)) / h exactly
    eps, _ = diagnostics.mass_error(psi, 0.0, rho, L)
    h = L / G
    v = 1 - (np.roll(psi[:, 0, 0, 0], -1) - psi[:, 0, 0, 0]) / h
    assert np.allclose(eps[:, 0, 0], v - 1, atol=1e-5)


def test_propagator_identity():
    d = np.random.default_rng(4).standard_normal((16, 16, 16))
    p = diagnostics.propagator(2 * d, d, L)
    assert np.allclose(p["G"], 2) and np.allclose(p["r"], 1)


def test_mass_error_normalises_density():
    """ECOSMOG's density (grav_ block 12) comes in its own units; mass_error renormalises it to unit mean."""
    rho = np.random.default_rng(5).uniform(0.5, 1.5, (8, 8, 8))
    psi = np.zeros((8, 8, 8, 3), np.float32)
    e1, _ = diagnostics.mass_error(psi, 0.0, rho, L)
    e2, _ = diagnostics.mass_error(psi, 0.0, 7.3 * rho, L)
    assert np.allclose(e1, e2, atol=1e-6) and np.allclose(e1, 1 - rho / rho.mean(), atol=1e-5)
