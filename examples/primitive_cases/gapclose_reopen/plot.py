#!/usr/bin/env python3

import glob
import os

import matplotlib.pyplot as plt
import numpy as np


CASE_DIR = "."


def extract_values(line: str) -> list[float]:
    return [float(value) for value in line[27:].split()]


def extract_single_value(line: str) -> float:
    values = extract_values(line)
    if not values:
        raise ValueError(f"Could not parse numeric value from line: {line.rstrip()}")
    return values[0]


def parse_outfrd_data(case_dir: str):
    times = []
    z_values = []
    rfo = []
    rci = []
    gap = []
    pfc = []

    outfrd_files = sorted(glob.glob(os.path.join(case_dir, "outfrd*")))
    if not outfrd_files:
        raise FileNotFoundError(f"No outfrd files found in: {case_dir}")

    for file_path in outfrd_files:
        time_s = None
        time_d = None
        z = None
        fuel_outer_radius = None
        clad_inner_radius = None
        gap_width = None
        contact_pressure = None

        with open(file_path, "r", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("time (s)"):
                    time_s = extract_single_value(line)
                elif line.startswith("time (d)"):
                    time_d = extract_single_value(line)
                elif line.startswith("z (m)"):
                    z = extract_single_value(line)
                elif line.startswith("rfo (m)"):
                    fuel_outer_radius = extract_single_value(line)
                elif line.startswith("rci (m)"):
                    clad_inner_radius = extract_single_value(line)
                elif line.startswith("gap (m)"):
                    gap_width = extract_single_value(line)
                elif line.startswith("pfc (MPa)"):
                    contact_pressure = extract_single_value(line)

        if time_s is None:
            if time_d is None:
                raise ValueError(f"Missing time in file: {file_path}")
            time_s = time_d * 86400.0

        missing = []
        if z is None:
            missing.append("z")
        if fuel_outer_radius is None:
            missing.append("rfo")
        if clad_inner_radius is None:
            missing.append("rci")
        if gap_width is None:
            missing.append("gap")
        if contact_pressure is None:
            missing.append("pfc")
        if missing:
            raise ValueError(f"Missing {', '.join(missing)} in file: {file_path}")

        times.append(time_s)
        z_values.append(z)
        rfo.append(fuel_outer_radius)
        rci.append(clad_inner_radius)
        gap.append(gap_width)
        pfc.append(contact_pressure)

    z_unique = np.unique(np.array(z_values))
    if z_unique.size != 1:
        raise ValueError(
            f"Expected a single axial layer, found {z_unique.size}: {z_unique}"
        )

    return (
        np.array(times),
        z_unique[0],
        np.array(rfo),
        np.array(rci),
        np.array(gap),
        np.array(pfc),
    )


def plot_radii(case_dir: str, times: np.ndarray, z: float, rfo: np.ndarray, rci: np.ndarray):
    fig, ax_left = plt.subplots(figsize=(9, 6))

    rfo_line, = ax_left.plot(
        times,
        rfo,
        color="tab:red",
        linewidth=2.5,
        linestyle="--",
        label="Fuel outer radius, rfo",
    )
    ax_left.set_xlabel("Time (s)")
    ax_left.set_ylabel("Fuel outer radius (m)", color="tab:red")
    ax_left.tick_params(axis="y", labelcolor="tab:red")
    ax_left.grid(True)

    ax_right = ax_left.twinx()
    rci_line, = ax_right.plot(
        times,
        rci,
        color="tab:blue",
        linewidth=2.5,
        label="Cladding inner radius, rci",
    )
    ax_right.set_ylabel("Cladding inner radius (m)", color="tab:blue")
    ax_right.tick_params(axis="y", labelcolor="tab:blue")

    ax_left.set_zorder(ax_right.get_zorder() + 1)
    ax_left.patch.set_visible(False)

    z_mm = z * 1000.0
    ax_left.set_title(f"Fuel outer radius and clad inner radius vs time at z = {z_mm:.3f} mm")
    ax_left.legend(
        [rfo_line, rci_line],
        [rfo_line.get_label(), rci_line.get_label()],
        loc="best",
    )

    fig.tight_layout()
    output_file = os.path.join(case_dir, "plots", "rfo_rci_vs_time.png")
    fig.savefig(output_file, dpi=300)
    plt.close(fig)
    print(f"Saved plot: {output_file}")


def plot_gap(case_dir: str, times: np.ndarray, z: float, gap: np.ndarray):
    z_mm = z * 1000.0

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(times, gap, linewidth=2, label="Gap width")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Gap width (m)")
    ax.set_title(f"Gap width vs time at z = {z_mm:.3f} mm")
    ax.grid(True)
    ax.legend()

    fig.tight_layout()
    output_file = os.path.join(case_dir, "plots", "gap_vs_time.png")
    fig.savefig(output_file, dpi=300)
    plt.close(fig)
    print(f"Saved plot: {output_file}")


def plot_contact_pressure(case_dir: str, times: np.ndarray, z: float, pfc: np.ndarray):
    z_mm = z * 1000.0

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(times, pfc, linewidth=2, label="Contact pressure")
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Contact pressure (MPa)")
    ax.set_title(f"Contact pressure vs time at z = {z_mm:.3f} mm")
    ax.grid(True)
    ax.legend()

    fig.tight_layout()
    output_file = os.path.join(case_dir, "plots", "pfc_vs_time.png")
    fig.savefig(output_file, dpi=300)
    plt.close(fig)
    print(f"Saved plot: {output_file}")


def main():
    os.makedirs(f"{CASE_DIR}/plots", exist_ok=True)
    times, z, rfo, rci, gap, pfc = parse_outfrd_data(CASE_DIR)
    plot_radii(CASE_DIR, times, z, rfo, rci)
    plot_gap(CASE_DIR, times, z, gap)
    plot_contact_pressure(CASE_DIR, times, z, pfc)


if __name__ == "__main__":
    main()
    

