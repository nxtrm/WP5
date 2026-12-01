"""TEST STUB of wp4/config.py - only mimics the build_fitting_loads return signature."""
import numpy as np


def build_fitting_loads(ds):
    loads = np.array([[1000.0, 1500.0, 2000.0, 0, 0, 0],
                      [500.0, 400.0, 300.0, 0, 0, 0]])
    return None, loads, ["LC1", "LC2"], None, [("LC1", 800.0)]
