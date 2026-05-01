"""
pyfred — Python post-processing (and future pre-processing) library for the FRED
fuel-performance code.

Public API
----------
extract_data(case_dir)
    Read all outfrd* output files from a FRED run directory and return a
    dictionary of NumPy arrays.

plot_centerline_fuel_temperature(data, ...)
    Plot the innermost-fuel (annulus inner surface) temperature vs time for
    selected axial nodes.

plot_gap_conductance(data, ...)
    Plot the total gap conductance for each axial node vs time.

plot_axial_swell(data, ...)
    Plot the total axial elongation of the fuel column vs time.
"""

# ---------------------------------------------------------------------------
# Dependency check — runs at import time so errors are caught early.
# ---------------------------------------------------------------------------
def _check_dependencies():
    missing = []
    try:
        import numpy  # noqa: F401
    except ImportError:
        missing.append("numpy")
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        missing.append("matplotlib")
    if missing:
        pkg_list = " ".join(missing)
        raise ImportError(
            f"pyfred requires the following packages which are not installed: "
            f"{', '.join(missing)}.\n"
            f"Install them with:  pip install {pkg_list}"
        )


_check_dependencies()

# ---------------------------------------------------------------------------
# Public re-exports
# ---------------------------------------------------------------------------
from pyfred.reader import extract_data
from pyfred.plots import (
    plot_centerline_fuel_temperature,
    plot_gap_conductance,
    plot_axial_swell,
)

__all__ = [
    "extract_data",
    "plot_centerline_fuel_temperature",
    "plot_gap_conductance",
    "plot_axial_swell",
]
