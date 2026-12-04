#!/usr/bin/env python3
"""Compare Reconl's delta_L with the true linear field of the Zel'dovich example: G(k), r(k), and the mass error.
usage: check_example.py output_fv [output_fd ...]"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from reconl.diagnostics import propagator  # noqa: E402

true = np.load(os.path.join(HERE, "data", "delta_lin.npy"))
L = json.load(open(os.path.join(sys.argv[1], "run_info.json")))["config"]["BOX"]
for out in sys.argv[1:]:
    dl = np.load(os.path.join(out, "delta_L.npy"))
    if dl.shape != true.shape:
        raise SystemExit(f"{out}: grid {dl.shape[0]} != the example's N = {true.shape[0]}")
    p = propagator(dl, true, L)
    eps = json.load(open(os.path.join(out, "mass_error.json")))
    low = (p["k"] < 0.05)
    print(f"{out}: G(k < 0.05) = {np.average(p['G'][low], weights=p['n_modes'][low]):.4f}, "
          f"mass error rms {eps['rms']:.2e}, folded cells {eps['folded_cells']}")
    print("    k [h/Mpc]   G(k)    r(k)")
    for kk in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
        if kk <= p["k"].max():
            print(f"    {kk:8.2f}  {np.interp(kk, p['k'], p['G']):6.3f}  {np.interp(kk, p['k'], p['r']):6.3f}")
