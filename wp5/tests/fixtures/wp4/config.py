"""TEST STUB of wp4/config.py - mimics the FINAL WP4 build_fitting_loads return signature:
loads = (n_vectors x 6) array [Fx, Fy, Fz, Mx, My, Mz] per fitting (limit loads),
F1_info = list of (case name, F1, F2) triples."""
import numpy as np


def build_fitting_loads(ds):
    loads = np.array([[1000.0, 1500.0, 2000.0, 1200.0, 500.0, 300.0],
                      [500.0, 400.0, 300.0, 600.0, 0.0, 0.0]])
    return None, loads, ["LC1", "LC2"], None, [("LC1", 800.0, 0.0), ("LC2", 0.0, 0.0)]
