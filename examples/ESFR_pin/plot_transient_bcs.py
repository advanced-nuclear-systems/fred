"""
plot_transient_bcs.py
---------------------
Parse the ULOF and UTOP transient fred.inp files and plot the boundary-condition
cards that drive each transient:

  Card 200001 – clad outer temperature (T_Na) vs time, per axial node
  Card 200002 – volumetric power density vs time, per axial node

One figure is produced per case/card combination and saved under
  ULOF_transient/ref_results/
  UTOP_transient/ref_results/
"""

import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")           # headless backend (no display needed)
import matplotlib.pyplot as plt
import matplotlib.cm as cm

BASE = os.path.dirname(os.path.abspath(__file__))

CASES = {
    "ULOF_transient": {
        "inp": os.path.join(BASE, "ULOF_transient", "fred.inp"),
        "out": os.path.join(BASE, "ULOF_transient", "ref_results"),
        "label": "ULOF – 10 s pump coast-down",
    },
    "UTOP_transient": {
        "inp": os.path.join(BASE, "UTOP_transient", "fred.inp"),
        "out": os.path.join(BASE, "UTOP_transient", "ref_results"),
        "label": "UTOP – 280 pcm over-power",
    },
}

CARD_COOLANT = "200001"
CARD_POWER   = "200002"
CARD_PLENUM  = "200006"


# ---------------------------------------------------------------------------
# Parser
# ---------------------------------------------------------------------------

def parse_card(inp_path, card_no):
    """Return (times, data) where data[i] is the array of values at times[i]."""
    times = []
    data  = []
    with open(inp_path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line or line.startswith("*") or line.startswith("$"):
                continue
            tokens = line.split()
            if tokens[0] == card_no:
                t = float(tokens[1])
                vals = [float(v) for v in tokens[2:]]
                times.append(t)
                data.append(vals)
    return np.array(times), np.array(data)


# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------

def colormap_lines(n, cmap="plasma"):
    return cm.get_cmap(cmap)(np.linspace(0.05, 0.95, n))


def plot_coolant(times, data, case_label, outdir):
    nz = data.shape[1]
    colors = colormap_lines(nz)

    fig, ax = plt.subplots(figsize=(9, 5))
    for iz in range(nz):
        ax.plot(times, data[:, iz], color=colors[iz], lw=1.0,
                label=f"node {iz+1:02d}")

    # colorbar-style legend via a ScalarMappable
    sm = plt.cm.ScalarMappable(cmap="plasma",
                               norm=plt.Normalize(vmin=1, vmax=nz))
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.02)
    cbar.set_label("Axial node index (bottom → top)", fontsize=9)

    ax.set_xlabel("Time (s)", fontsize=11)
    ax.set_ylabel("Clad outer temperature / $T_{Na}$ (K)", fontsize=11)
    ax.set_title(f"{case_label}\nCard 200001 – Coolant (clad outer) temperature", fontsize=11)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    fpath = os.path.join(outdir, "coolant_temperature.png")
    fig.savefig(fpath, dpi=150)
    plt.close(fig)
    print(f"  Saved: {fpath}")
    return fpath


def plot_power(times, data, case_label, outdir):
    nz = data.shape[1]
    colors = colormap_lines(nz, cmap="viridis")

    fig, ax = plt.subplots(figsize=(9, 5))
    for iz in range(nz):
        ax.plot(times, data[:, iz] * 1e-8, color=colors[iz], lw=1.0,
                label=f"node {iz+1:02d}")

    sm = plt.cm.ScalarMappable(cmap="viridis",
                               norm=plt.Normalize(vmin=1, vmax=nz))
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.02)
    cbar.set_label("Axial node index (bottom → top)", fontsize=9)

    ax.set_xlabel("Time (s)", fontsize=11)
    ax.set_ylabel(r"Volumetric power density ($\times 10^8$ W m$^{-3}$)", fontsize=11)
    ax.set_title(f"{case_label}\nCard 200002 – Volumetric power density", fontsize=11)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    fpath = os.path.join(outdir, "power_density.png")
    fig.savefig(fpath, dpi=150)
    plt.close(fig)
    print(f"  Saved: {fpath}")
    return fpath


def plot_plenum(times, data, case_label, outdir):
    """data is shape (n_times, 1) — a single plenum temperature per time step."""
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.plot(times, data[:, 0], color="steelblue", lw=1.5)
    ax.set_xlabel("Time (s)", fontsize=11)
    ax.set_ylabel("Gas plenum temperature (K)", fontsize=11)
    ax.set_title(f"{case_label}\nCard 200006 – Gas plenum temperature", fontsize=11)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()

    os.makedirs(outdir, exist_ok=True)
    fpath = os.path.join(outdir, "gas_plenum_temperature.png")
    fig.savefig(fpath, dpi=150)
    plt.close(fig)
    print(f"  Saved: {fpath}")
    return fpath


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

for case_name, cfg in CASES.items():
    print(f"\n=== {case_name} ===")
    inp    = cfg["inp"]
    outdir = cfg["out"]
    label  = cfg["label"]

    t_cool, d_cool = parse_card(inp, CARD_COOLANT)
    t_pow,  d_pow  = parse_card(inp, CARD_POWER)
    t_plen, d_plen = parse_card(inp, CARD_PLENUM)

    plot_coolant(t_cool, d_cool, label, outdir)
    plot_plenum(t_plen, d_plen, label, outdir)
    plot_power(t_pow,   d_pow,  label, outdir)

print("\nDone.")
