"""
Input readers. Each yields chunks (pos, weights): pos (n, 3) float64 in Mpc/h wrapped into [0, box), weights (n,) or
None (equal weights). Chunked, so a 2048^3-particle snapshot never has to be held in memory at once.

Formats
  gadget : Gadget-1 (SnapFormat = 1) binary snapshot, single file <path> or multi-file <path>.0, <path>.1, ...
           Particle masses from the header (mass[type] > 0) or from the mass block (mass[type] = 0).
  hdf5   : datasets of the three coordinates (names configurable, default X, Y, Z), optional weight dataset.
  npy    : (N, 3) array, optionally (N, 4) with the weight in the last column.
  ascii  : rows "x y z [w]" (small catalogues only).
"""
import glob
import os
import struct

import numpy as np

CHUNK = 1 << 24          # particles per chunk for hdf5 / npy


# ---------------------------------------------------------------------------------------------------- Gadget-1
def gadget_files(path):
    """Files of a (possibly multi-file) Gadget snapshot, in file-number order."""
    if os.path.isfile(path):
        return [path]
    fs = [f for f in glob.glob(path + ".*") if f.rsplit(".", 1)[1].isdigit()]
    if not fs:
        raise FileNotFoundError(f"No Gadget snapshot at {path} (neither the file nor {path}.0, {path}.1, ...)")
    return sorted(fs, key=lambda f: int(f.rsplit(".", 1)[1]))


def read_gadget_header(fname):
    """Header of one Gadget-1 file as a dict (npart, mass, time, redshift, npart_total, num_files, box, om, ol, h)."""
    with open(fname, "rb") as f:
        if struct.unpack("i", f.read(4))[0] != 256:
            raise IOError(f"{fname}: not a Gadget-1 (SnapFormat 1) file")
        h = f.read(256)
    npart = np.array(struct.unpack("6I", h[0:24]), np.int64)
    mass = np.array(struct.unpack("6d", h[24:72]))
    a, z = struct.unpack("2d", h[72:88])
    nall = np.array(struct.unpack("6I", h[96:120]), np.int64)
    nfiles = struct.unpack("i", h[124:128])[0]
    box, om, ol, hub = struct.unpack("4d", h[128:160])
    hw = np.array(struct.unpack("6I", h[168:192]), np.int64)          # NallHW: high words of the totals
    return dict(npart=npart, mass=mass, time=a, redshift=z, npart_total=nall + (hw << 32), num_files=nfiles,
                box=box, om=om, ol=ol, h=hub)


def _skip_block(f):
    nb = struct.unpack("i", f.read(4))[0]
    f.seek(nb, 1)
    if struct.unpack("i", f.read(4))[0] != nb:
        raise IOError("Gadget block markers disagree")


def _read_block(f, dtype):
    nb = struct.unpack("i", f.read(4))[0]
    a = np.fromfile(f, dtype, nb // np.dtype(dtype).itemsize)
    if struct.unpack("i", f.read(4))[0] != nb:
        raise IOError("Gadget block markers disagree")
    return a


def gadget_length_unit(header, length_unit=None):
    """Mpc/h per Gadget length unit: length_unit if given, else 1e-3 (kpc/h) when the box exceeds 1e4 units, else 1."""
    if length_unit is not None:
        return float(length_unit)
    return 1e-3 if header["box"] > 1e4 else 1.0


def iter_gadget(path, types=(1,), length_unit=None):
    """Yield (pos [Mpc/h], weights or None) per file of a Gadget-1 snapshot, for the selected particle types."""
    files = gadget_files(path)
    h0 = read_gadget_header(files[0])
    unit = gadget_length_unit(h0, length_unit)
    box = h0["box"] * unit
    sel = [t for t in types if h0["npart_total"][t] > 0]
    hm = [h0["mass"][t] for t in sel]
    uniform = bool(sel) and all(m > 0 for m in hm) and len(set(hm)) == 1   # equal header masses: no weights needed
    for fname in files:
        h = read_gadget_header(fname)
        npart, mass = h["npart"], h["mass"]
        off = np.concatenate([[0], np.cumsum(npart)])
        with open(fname, "rb") as f:
            f.seek(4 + 256 + 4)
            pos = _read_block(f, np.float32).reshape(-1, 3)
            _skip_block(f)                                             # velocities
            _skip_block(f)                                             # IDs (4 or 8 bytes)
            var = [t for t in range(6) if npart[t] > 0 and mass[t] == 0]
            mblock = _read_block(f, np.float32) if var else None
        moff = np.concatenate([[0], np.cumsum([npart[t] if t in var else 0 for t in range(6)])])
        ps, ws = [], []
        for t in types:
            if npart[t] == 0:
                continue
            ps.append(pos[off[t]:off[t + 1]])
            ws.append(mblock[moff[t]:moff[t + 1]].astype(np.float64) if t in var
                      else np.full(npart[t], mass[t]))
        if not ps:
            continue
        p = np.concatenate(ps).astype(np.float64) * unit
        w = np.concatenate(ws)
        p %= box
        p[p >= box] = 0.0
        yield p, (None if uniform else w)


def gadget_info(path, types=(1,), length_unit=None):
    """(box [Mpc/h], redshift, total number of selected particles, length unit) of a Gadget snapshot."""
    h = read_gadget_header(gadget_files(path)[0])
    unit = gadget_length_unit(h, length_unit)
    return h["box"] * unit, h["redshift"], int(sum(h["npart_total"][t] for t in types)), unit


# ---------------------------------------------------------------------------------------------------- catalogues
def _wrap(p, box):
    p = np.asarray(p, np.float64) % box
    p[p >= box] = 0.0
    return p


def iter_hdf5(path, box, columns=("X", "Y", "Z"), weight=None):
    import h5py
    with h5py.File(path, "r") as f:
        n = f[columns[0]].shape[0]
        for i in range(0, n, CHUNK):
            p = np.stack([f[c][i:i + CHUNK] for c in columns], axis=-1)
            w = np.asarray(f[weight][i:i + CHUNK], np.float64) if weight else None
            yield _wrap(p, box), w


def iter_npy(path, box):
    a = np.load(path, mmap_mode="r")
    if a.ndim != 2 or a.shape[1] not in (3, 4):
        raise ValueError(f"{path}: expected an (N, 3) or (N, 4) array, got {a.shape}")
    for i in range(0, a.shape[0], CHUNK):
        c = np.asarray(a[i:i + CHUNK], np.float64)
        yield _wrap(c[:, :3], box), (c[:, 3].copy() if a.shape[1] == 4 else None)


def iter_ascii(path, box):
    a = np.atleast_2d(np.loadtxt(path))
    yield _wrap(a[:, :3], box), (a[:, 3] if a.shape[1] >= 4 else None)
