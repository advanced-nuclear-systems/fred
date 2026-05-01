"""
pyfred.plots
============
High-level plotting functions for FRED post-processing.

All functions accept the dictionary returned by :func:`pyfred.reader.extract_data`
as their first argument.  Optional keyword arguments let you customise the plot
and choose which axial nodes to display.

Saving
------
When *output_stub* is given, each function saves both a PNG (300 dpi) and a PDF
alongside each other and prints the file paths.  Pass ``output_stub=None`` (the
default) to skip saving and instead call ``plt.show()`` interactively.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as mcm
from typing import Sequence


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _time_axis(data: dict, time_unit: str):
    """Return (time_array, x-label string) for the requested unit."""
    if time_unit == "d":
        if "time_d" in data:
            return data["time_d"], "Time (days)"
        return data["time_s"] / 86400.0, "Time (days)"
    elif time_unit == "s":
        return data["time_s"], "Time (s)"
    else:
        raise ValueError(f"time_unit must be 's' or 'd', got {time_unit!r}")


def _ax_colors(n: int):
    """Return n evenly-spaced colours from the 'viridis' colormap."""
    cmap = mcm.get_cmap("viridis", n)
    return [cmap(i) for i in range(n)]


def _z_mm(data: dict) -> np.ndarray | None:
    """Axial node centres in mm, or None if not available."""
    if "z" in data:
        return data["z"] * 1000.0
    return None



def _resolve_ax_indices(data: dict, key: str, ax_indices) -> list[int]:
    """
    Return a validated list of axial indices to plot.

    ``ax_indices=None``  → all available axial nodes.
    ``ax_indices=[...]`` → use exactly those 0-based indices.
    """
    arr = data[key]
    nz = arr.shape[1]
    if ax_indices is None:
        return list(range(nz))
    out = []
    for idx in ax_indices:
        if 0 <= idx < nz:
            out.append(idx)
        else:
            raise IndexError(
                f"ax_indices contains {idx} but '{key}' has only {nz} axial nodes "
                f"(valid range 0–{nz - 1})."
            )
    return out


# ---------------------------------------------------------------------------
# Public plot functions
# ---------------------------------------------------------------------------

def plot_centerline_fuel_temperature(
    data: dict,
    ax_indices: Sequence[int] | None = None,
    time_unit: str = "d",
    title: str | None = None,
) -> plt.Figure:
    """
    Plot the fuel inner-surface (annulus inner / centreline) temperature versus
    time for each axial node.

    For an annular pellet this is the temperature at the inner void surface —
    the hottest accessible point in the fuel.  For a solid pellet it is the
    true centreline temperature.  The data come from the ``tfin`` field in the
    FRED output (temperature at the innermost fuel radial node).

    Parameters
    ----------
    data : dict
        Dictionary returned by :func:`pyfred.reader.extract_data`.
    ax_indices : sequence of int, optional
        0-based axial node indices to plot.  Defaults to all nodes.
    time_unit : {'d', 's'}
        'Unit for the x-axis: 'd' = days (default), 's' = seconds.
    title : str, optional
        Figure title.  Auto-generated if *None*.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if "tfin" not in data:
        raise KeyError("'tfin' not found in data — was extract_data() called?")

    t, xlabel = _time_axis(data, time_unit)
    tfin = data["tfin"]          # (nt, nz)
    indices = _resolve_ax_indices(data, "tfin", ax_indices)
    z_mm = _z_mm(data)
    colors = _ax_colors(len(indices))

    fig, ax = plt.subplots(figsize=(10, 6))

    for color, iz in zip(colors, indices):
        label = f"z = {z_mm[iz]:.0f} mm" if z_mm is not None else f"node {iz}"
        ax.plot(t, tfin[:, iz], color=color, linewidth=1.5, label=label)

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Fuel inner surface temperature (°C)")
    ax.set_title(title or "Fuel inner surface (centreline) temperature vs time")
    ax.grid(True, linestyle="--", alpha=0.5)

    # Legend outside the plot if there are many nodes.
    if len(indices) <= 6:
        ax.legend(loc="best", fontsize=9)
    else:
        ax.legend(
            loc="upper left", bbox_to_anchor=(1.01, 1.0),
            fontsize=8, borderaxespad=0,
        )
        fig.subplots_adjust(right=0.78)

    fig.tight_layout()
    return fig


def plot_gap_conductance(
    data: dict,
    ax_indices: Sequence[int] | None = None,
    time_unit: str = "d",
    log_scale: bool = False,
    title: str | None = None,
) -> plt.Figure:
    """
    Plot the total gap conductance (``hgap``) versus time for each axial node.

    The gap conductance is the sum of gas conduction, radiation, and contact
    contributions.  Large jumps indicate gap closure (mechanical contact).

    Parameters
    ----------
    data : dict
        Dictionary returned by :func:`pyfred.reader.extract_data`.
    ax_indices : sequence of int, optional
        0-based axial node indices to plot.  Defaults to all nodes.
    time_unit : {'d', 's'}
        Unit for the x-axis.
    log_scale : bool
        If *True*, use a logarithmic y-axis.
    title : str, optional
        Figure title.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if "hgap" not in data:
        raise KeyError("'hgap' not found in data — was extract_data() called?")

    t, xlabel = _time_axis(data, time_unit)
    hgap = data["hgap"]          # (nt, nz)
    indices = _resolve_ax_indices(data, "hgap", ax_indices)
    z_mm = _z_mm(data)
    colors = _ax_colors(len(indices))

    fig, ax = plt.subplots(figsize=(10, 6))

    for color, iz in zip(colors, indices):
        label = f"z = {z_mm[iz]:.0f} mm" if z_mm is not None else f"node {iz}"
        ax.plot(t, hgap[:, iz], color=color, linewidth=1.5, label=label)

    if log_scale:
        ax.set_yscale("log")

    ax.set_xlabel(xlabel)
    ax.set_ylabel("Gap conductance hgap (W m⁻² K⁻¹)")
    ax.set_title(title or "Gap conductance vs time")
    ax.grid(True, linestyle="--", alpha=0.5)

    if len(indices) <= 6:
        ax.legend(loc="best", fontsize=9)
    else:
        ax.legend(
            loc="upper left", bbox_to_anchor=(1.01, 1.0),
            fontsize=8, borderaxespad=0,
        )
        fig.subplots_adjust(right=0.78)

    fig.tight_layout()
    return fig


def plot_axial_swell(
    data: dict,
    time_unit: str = "d",
    relative: bool = False,
    title: str | None = None,
) -> plt.Figure:
    """
    Plot the total axial elongation of the fuel column versus time.

    The elongation is computed as::

        ΔL(t) = Σⱼ dzf(t, j) - Σⱼ dzf(t=0, j)

    where ``dzf`` is the current height of each axial fuel node.

    Parameters
    ----------
    data : dict
        Dictionary returned by :func:`pyfred.reader.extract_data`.
    time_unit : {'d', 's'}
        Unit for the x-axis.
    relative : bool
        If *True*, plot relative elongation ΔL / L₀ x 100 in %.
        If *False* (default), plot absolute elongation in mm.
    title : str, optional
        Figure title.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if "dzf" not in data:
        raise KeyError("'dzf' not found in data — was extract_data() called?")

    t, xlabel = _time_axis(data, time_unit)
    dzf = data["dzf"]            # (nt, nz)

    # Total fuel column length at each timestep [m].
    total_length = np.nansum(dzf, axis=1)   # (nt,)
    L_init = total_length[0]

    if relative:
        elongation = (total_length - L_init) / L_init * 100.0
        ylabel = "Axial fuel elongation ΔL/L₀ (%)"
        auto_title = "Relative axial fuel swelling vs time"
    else:
        elongation = (total_length - L_init) * 1000.0   # → mm
        ylabel = "Axial fuel elongation ΔL (mm)"
        auto_title = "Absolute axial fuel elongation vs time"

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(t, elongation, color="#1f77b4", linewidth=2)
    ax.axhline(0, color="k", linewidth=0.8, linestyle=":")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title or auto_title)
    ax.grid(True, linestyle="--", alpha=0.5)

    # Annotate the final value.
    ax.annotate(
        f"Final: {elongation[-1]:.4g}",
        xy=(t[-1], elongation[-1]),
        xytext=(-60, 12),
        textcoords="offset points",
        fontsize=9,
        arrowprops=dict(arrowstyle="->", lw=0.8),
    )

    fig.tight_layout()
    return fig
