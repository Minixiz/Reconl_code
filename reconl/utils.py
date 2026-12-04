"""Logging and ECOSMOG grid-allocation helpers."""
import math
import os
import time

_PAGE = os.sysconf("SC_PAGE_SIZE")


def _rss_gib():
    try:
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * _PAGE / 2 ** 30
    except (OSError, IndexError, ValueError):
        return float("nan")


def log(msg):
    """Timestamped print with the current resident memory."""
    print(f"[Reconl {time.strftime('%m-%d %H:%M:%S')} {_rss_gib():7.1f} GiB] {msg}", flush=True)


def grid_to_level(G):
    """AMR level of a G^3 grid (G must be a power of 2)."""
    level = int(round(math.log2(G)))
    if 2 ** level != G:
        raise ValueError(f"G = {G} is not a power of 2.")
    return level


def grid_to_ngridtot(G):
    """Whole-run oct allocation for ECOSMOG's &AMR_PARAMS ngridtot (ECOSMOG divides it by the number of tasks).
    G <= 1024: the long-validated 2 * 10^(level-1); G > 1024: scaled as G^3 from G = 1024 with a 0.6 margin
    (the 10^level rule over-allocates and runs out of memory at G = 2048)."""
    level = grid_to_level(G)
    if G <= 1024:
        return int(2 * 10 ** (level - 1))
    return int(2e9 * (G / 1024) ** 3 * 0.6)


def grid_to_nparttot(G):
    """Whole-run particle allocation (nparttot). One fake particle per cell, so at least 1.1 G^3."""
    level = grid_to_level(G)
    if G <= 1024:
        n = int(1.5 * 10 ** (level - 1))
        return n if n >= 1.1 * G ** 3 else int(1.5 * G ** 3)
    return int(1.5e9 * (G / 1024) ** 3)
